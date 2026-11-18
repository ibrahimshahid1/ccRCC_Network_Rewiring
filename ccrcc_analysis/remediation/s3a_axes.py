"""S3 Parts A and B: separability gate, calibration of PT with each score, pairwise score relations.
Spec: results/remediation_2026-11-05/hypoxia/SPEC_2026-11-05_S3.md.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3a_axes.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import s3_common as C  # noqa: E402
import modules as mod  # noqa: E402
from common import ART, OUT_ROOT, REPO, write_readme  # noqa: E402

OUT = C.OUT / "a_axes"
OUT.mkdir(parents=True, exist_ok=True)
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
BOOT = 2000
N_E = 2000
N_P_RELIABILITY = 200


def cohort_scores(cohort, sets, names):
    table, used = {}, {}
    for name in names:
        values, genes = C.score(cohort.expr, sets[name], cohort.floor)
        table[name] = values
        used[name] = genes
    return pd.DataFrame(table, index=cohort.expr.index), used


def composition(expr, drop):
    a, _ = C.module(expr, mod.IMMUNE, drop)
    b, _ = C.module(expr, mod.STROMAL, drop)
    return a, b


def variance_table(cohort, values, pt, name):
    """Sequential and unique R squared. Complete cases on all listed covariates."""
    pieces = {"PT": C.rcs_basis(pt, C.rcs_knots(pt))}
    if cohort.name == "TCGA":
        pieces["purity"] = cohort.cov["purity_absolute"].to_numpy(float)[:, None]
    pieces["grade"] = cohort.cov["grade_high"].to_numpy(float)[:, None]
    pieces["stage"] = cohort.cov["stage_high"].to_numpy(float)[:, None]
    if cohort.site is not None:
        counts = pd.Series(cohort.site).value_counts()
        kept = counts[counts >= 5].index[1:]
        pieces["site"] = np.column_stack([(cohort.site == s).astype(float) for s in kept])
    matrix = np.column_stack(list(pieces.values()))
    keep = np.isfinite(matrix).all(1) & np.isfinite(values)
    y = values[keep]
    total = ((y - y.mean()) ** 2).sum()

    def r2(terms):
        if not terms:
            return 0.0
        D = C.design(*[pieces[t][keep] for t in terms])
        return float(1 - (C.residual_matrix(y[:, None], D) ** 2).sum() / total)
    rows = []
    order = list(pieces)
    for i, term in enumerate(order):
        rows.append(dict(cohort=cohort.name, score=name, term=term, n=int(keep.sum()), sequential=r2(order[:i + 1]) - r2(order[:i]), unique=r2(order) - r2([t for t in order if t != term])))
    rows.append(dict(cohort=cohort.name, score=name, term="all", n=int(keep.sum()), sequential=r2(order), unique=np.nan))
    return rows


def gate_row(cohort, name, genes, pt, G, seed, purity_ok=True, label="all tumors", mask=None, reliability_sets=N_P_RELIABILITY):
    expr = cohort.expr if mask is None else cohort.expr.loc[mask]
    pt_use = pt if mask is None else pt[mask]
    G_use = G if mask is None else G[mask]
    rng = np.random.default_rng(seed)
    used = C.used_genes(expr, genes, cohort.floor)
    Zs = C.zscore(expr[used].to_numpy(float))
    values = Zs.mean(1)
    knots = C.rcs_knots(pt_use)
    D_pt = C.design(C.rcs_basis(pt_use, knots))
    res = C.residual_matrix(values[:, None], D_pt)[:, 0]
    a1 = 1 - res.var() / values.var()
    # A2: mean SD within PT deciles over overall SD; also ventiles.
    deciles = pd.qcut(pt_use, 10, labels=False, duplicates="drop")
    a2 = float(np.mean([values[deciles == d].std(ddof=1) for d in np.unique(deciles)]) / values.std(ddof=1))
    ventiles = pd.qcut(pt_use, 20, labels=False, duplicates="drop") if len(pt_use) >= 200 else None
    ventile_ratio = float(np.mean([values[ventiles == d].std(ddof=1) for d in np.unique(ventiles)]) / values.std(ddof=1)) if ventiles is not None else np.nan
    # A3 and A4.
    D_full = C.design(C.rcs_basis(pt_use, knots), G_use)
    a3 = C.split_half(Zs, D_full, 200, rng)
    pool_all = C.pool_genes(cohort if mask is None else C.S3Cohort(cohort.name, expr, cohort.cov, None, cohort.nephron, None, cohort.floor, cohort.cov_names), ALL_DECLARED, OUTCOME_GENES)
    pool = C.Pool(expr, pool_all)
    target_r = float(np.corrcoef(values, pt_use)[0, 1])
    target_deciles = pool.target_deciles(expr, used)
    sets, tol, attempts = C.matched_pt(pool, target_deciles, pt_use, target_r, reliability_sets, rng)
    random_rel = np.array([C.split_half(pool.Z[:, s].astype(float), D_full, 20, rng) for s in sets]) if sets else np.array([np.nan])
    a4 = C.percentile_of(a3, random_rel)
    # A5: composition.
    imm, stro = composition(expr, set(genes))
    columns = [imm, stro]
    has_purity = cohort.name == "TCGA"
    if has_purity:
        columns.insert(0, expr.index.map(cohort.cov["purity_absolute"]).to_numpy(float))
    matrix = np.column_stack(columns)
    keep = np.isfinite(matrix).all(1)
    a5 = float(1 - C.residual_matrix(res[keep][:, None], C.design(matrix[keep])).var() / res[keep].var())
    vif = float(1 / max(1e-9, 1 - np.corrcoef(values, pt_use)[0, 1] ** 2))
    tert_pt = pd.qcut(pt_use, 3, labels=["PT low", "PT mid", "PT high"])
    tert_res = pd.qcut(res, 3, labels=["residual low", "residual mid", "residual high"])
    overlap = pd.crosstab(tert_pt, tert_res)
    row = dict(cohort=cohort.name, score=name, set=label, n=len(values), genes_total=len(genes), genes_measured=sum(g in expr.columns for g in genes), genes_used=len(used), r_pt=target_r, A1_r2_on_pt=float(a1), A2_decile_sd_ratio=a2, ventile_sd_ratio=ventile_ratio, A3_residual_reliability=a3, A4_percentile_in_RP=a4, RP_median_reliability=float(np.nanmedian(random_rel)), RP_q975_reliability=float(np.nanpercentile(random_rel, 97.5)), RP_sets=len(sets), RP_tolerance=tol, RP_attempts=attempts, A5_r2_residual_on_composition=a5, n_composition=int(keep.sum()), vif=vif, min_overlap_cell=int(overlap.to_numpy().min()), gate=C.gate_cohort(a1, a2, a3, a4, a5))
    return row, overlap


def calibration(cohort, sets, names, pt, G, seed, out_rows, sets_store):
    rng = np.random.default_rng(seed)
    expr = cohort.expr
    pool = C.Pool(expr, C.pool_genes(cohort, ALL_DECLARED, OUTCOME_GENES))
    n = len(expr)
    Zcache = {}
    D_g = C.design(G)
    for name in names:
        used = C.used_genes(expr, sets[name], cohort.floor)
        if len(used) < 2:
            out_rows.append(dict(cohort=cohort.name, score=name, genes_used=len(used), note="fewer than 2 genes used"))
            continue
        Zs = C.zscore(expr[used].to_numpy(float))
        values = Zs.mean(1)
        r = float(np.corrcoef(values, pt)[0, 1])
        draws = rng.integers(0, n, (BOOT, n))
        boot = np.empty(BOOT)
        # Patient bootstrap with z-scores rebuilt in each resample.
        expr_values = expr[used].to_numpy(float)
        pt_genes = [g for g in PT if g in expr.columns]
        pt_values = expr[pt_genes].to_numpy(float)
        for b in range(BOOT):
            i = draws[b]
            boot[b] = np.corrcoef(C.zscore(expr_values[i]).mean(1), C.zscore(pt_values[i]).mean(1))[0, 1]
        lo, hi = np.nanpercentile(boot, [2.5, 97.5])
        deciles = pool.target_deciles(expr, used)
        cells = pool.target_cells(expr, used)
        S_e = C.matched_expression(pool, deciles, N_E, rng)
        S_es = C.matched_expression_sd(pool, cells, N_E, rng)
        rand_e = C.corr_columns(pool.scores(S_e), pt)
        rand_es = C.corr_columns(pool.scores(S_es), pt)
        # Partial on G: the same statistic in both real and random sets.
        partial = float(C.partial_r(values, pt, D_g)[0])
        rand_partial = C.partial_r(pt, pool.scores(S_e), D_g)
        coh = C.coherence(values, len(used))
        rand_coh = np.array([C.coherence(pool.score(s), len(used)) for s in S_e[:200]])
        out_rows.append(dict(cohort=cohort.name, score=name, genes_used=len(used), n=n, r=r, lo=float(lo), hi=float(hi), percentile_RE=C.percentile_of(r, rand_e), RE_median=float(np.median(rand_e)), RE_q025=float(np.percentile(rand_e, 2.5)), RE_q975=float(np.percentile(rand_e, 97.5)), beyond_RE=C.beyond(r, rand_e), percentile_RES=C.percentile_of(r, rand_es), RES_median=float(np.median(rand_es)), beyond_RES=C.beyond(r, rand_es),
                             partial_r_given_G=partial, percentile_partial_G=C.percentile_of(partial, rand_partial), partial_RE_median=float(np.median(rand_partial)), partial_RE_q025=float(np.percentile(rand_partial, 2.5)), partial_RE_q975=float(np.percentile(rand_partial, 97.5)), beyond_partial_G=C.beyond(partial, rand_partial), coherence=coh, coherence_RE_median=float(np.median(rand_coh)), r_score_G=float(np.corrcoef(values, G)[0, 1])))
    return out_rows


def pairwise(cohort, sets, names, pt):
    rows = []
    expr = cohort.expr
    knots = C.rcs_knots(pt)
    D = C.design(C.rcs_basis(pt, knots))
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            ga, gb = C.used_genes(expr, sets[a], cohort.floor), C.used_genes(expr, sets[b], cohort.floor)
            if len(ga) < 1 or len(gb) < 1:
                continue
            shared = set(ga) & set(gb)
            sa = C.zscore(expr[ga].to_numpy(float)).mean(1)
            sb = C.zscore(expr[gb].to_numpy(float)).mean(1)
            row = dict(cohort=cohort.name, a=a, b=b, used_a=len(ga), used_b=len(gb), shared=len(shared), r=float(np.corrcoef(sa, sb)[0, 1]), r_residual_pt=float(C.partial_r(sa, sb, D)[0]))
            ka, kb = [g for g in ga if g not in shared], [g for g in gb if g not in shared]
            if len(ka) >= 2 and len(kb) >= 2:
                xa = C.zscore(expr[ka].to_numpy(float)).mean(1)
                xb = C.zscore(expr[kb].to_numpy(float)).mean(1)
                row.update(r_shared_removed=float(np.corrcoef(xa, xb)[0, 1]), r_residual_pt_shared_removed=float(C.partial_r(xa, xb, D)[0]))
            rows.append(row)
    return rows


def published_scores_check(tcga, sets):
    directory = REPO / "data" / "external" / "cbioportal_hypoxia_2026-11-05"
    rows = []
    for attribute, name in (("BUFFA", "buffa_metagene"), ("WINTER", "winter_up"), ("RAGNUM", "ragnum32")):
        table = pd.DataFrame(json.loads((directory / f"tcga_pancan_{attribute}_HYPOXIA_SCORE_patient.json").read_text()))
        values = pd.to_numeric(table.set_index("patientId")["value"], errors="coerce")
        scores, _ = C.score(tcga.expr, sets[name], tcga.floor)
        s = pd.Series(scores, index=tcga.expr.index)
        common = s.index.intersection(values.index)
        rows.append(dict(published=f"{attribute}_HYPOXIA_SCORE", gene_list_score=name, n=len(common), spearman=float(stats.spearmanr(s.loc[common], values.loc[common]).statistic)))
    return rows


def main():
    C.check_frozen()
    started = time.time()
    sets, data = C.gene_sets()
    global ALL_DECLARED, OUTCOME_GENES
    ALL_DECLARED = sorted({g for v in sets.values() for g in v})
    OUTCOME_GENES = sorted(set(mod.MYELOID_INFLAMMATION) | set(mod.IMMUNE) | set(mod.STROMAL) | set(mod.T_EFFECTOR) | set(mod.IMMOTION_MYELOID) | set(mod.JAVELIN26))
    tcga, cptac, emtab = C.load_tcga(), C.load_cptac(), C.load_emtab()
    print("loaded", time.time() - started, tcga.expr.shape, cptac.expr.shape, emtab.expr.shape, flush=True)
    summary = {}
    gate_rows, var_rows, overlaps, calib_rows, pair_rows = [], [], {}, [], []
    names = C.SEVEN + C.CALIBRATION
    all_names = names + C.DESCRIPTIVE
    for offset, cohort in enumerate((tcga, cptac, emtab)):
        pt, _ = C.module(cohort.expr, PT)
        pool_for_g = C.pool_genes(cohort, ALL_DECLARED)
        G = C.zscore(cohort.expr[pool_for_g].to_numpy(np.float32)).mean(1).astype(float)
        summary[cohort.name] = dict(n=len(cohort.expr), pool_genes=len(pool_for_g), r_pt_G=float(np.corrcoef(pt, G)[0, 1]), pt_genes_used=len(C.used_genes(cohort.expr, PT, None)))
        print(cohort.name, summary[cohort.name], flush=True)
        calibration(cohort, sets, names, pt, G, C.SEED + 10 + offset, calib_rows, None)
        print(cohort.name, "calibration done", time.time() - started, flush=True)
        pair_rows += pairwise(cohort, sets, C.SEVEN + C.DESCRIPTIVE + C.CALIBRATION, pt)
        for j, name in enumerate(C.SEVEN):
            row, overlap = gate_row(cohort, name, sets[name], pt, G, C.SEED + 100 * (offset + 1) + j)
            gate_rows.append(row)
            overlaps[f"{cohort.name}|{name}"] = overlap
            values, _ = C.score(cohort.expr, sets[name], cohort.floor)
            var_rows += variance_table(cohort, values, pt, name)
            if cohort.flag is not None:
                mask = ~cohort.flag.to_numpy()
                row2, _ = gate_row(cohort, name, sets[name], pt, G, C.SEED + 500 * (offset + 1) + j, label="flagged excluded", mask=mask)
                gate_rows.append(row2)
            print(cohort.name, name, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items() if k.startswith(("A", "gate", "r_pt", "genes_used"))}, round(time.time() - started), flush=True)
    gate = pd.DataFrame(gate_rows)
    gate.to_csv(OUT / "gate_scores.csv", index=False)
    pd.DataFrame(var_rows).to_csv(OUT / "variance_explained.csv", index=False)
    calib = pd.DataFrame(calib_rows)
    calib.to_csv(OUT / "calibration_pt_with_scores.csv", index=False)
    pd.DataFrame(pair_rows).to_csv(OUT / "pairwise_scores.csv", index=False)
    with open(OUT / "overlap_tertiles.json", "w") as handle:
        json.dump({k: v.to_dict() for k, v in overlaps.items()}, handle, indent=1)

    # Hallmark with its PT genes retained, against the version with them removed.
    full = json.loads(C.GENE_SETS.read_text())["sets"][C.PRIMARY]["genes"]
    retained = []
    for cohort in (tcga, cptac, emtab):
        pt, _ = C.module(cohort.expr, PT)
        kept, _ = C.score(cohort.expr, full, cohort.floor)
        removed, _ = C.score(cohort.expr, sets[C.PRIMARY], cohort.floor)
        retained.append(dict(cohort=cohort.name, r_pt_with_shared_genes=float(np.corrcoef(kept, pt)[0, 1]), r_pt_without_shared_genes=float(np.corrcoef(removed, pt)[0, 1])))
    pd.DataFrame(retained).to_csv(OUT / "hallmark_shared_genes.csv", index=False)

    # Starting points.
    check = published_scores_check(tcga, sets)
    pd.DataFrame(check).to_csv(OUT / "published_score_crosscheck.csv", index=False)
    axes = pd.read_csv(OUT_ROOT / "d15_module_axes" / "module_axes.csv")
    keep = axes[axes.astype(str).apply(lambda c: c.str.contains("hif_target")).any(axis=1)]
    keep.to_csv(OUT / "d15_hif_rows_for_reference.csv", index=False)
    # Gate decision.
    primary = gate[(gate.score == C.PRIMARY) & (gate.set == "all tumors") & (gate.cohort.isin(["TCGA", "CPTAC"]))]
    decision = dict(primary_score=C.PRIMARY, gate_by_cohort=dict(zip(primary.cohort, primary.gate.astype(bool))), gate_passes=bool(primary.gate.all()), summary=summary)
    (OUT / "gate_decision.json").write_text(json.dumps(decision, indent=1))
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3a_axes.py", C.SEED,
                 [C.SPEC, C.GENE_SETS, ART / "survival_full_table.csv", OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", OUT_ROOT / "d02a_nephron_index" / "tumor_table_CPTAC.csv", OUT_ROOT / "s2a_third_cohort" / "emtab1980_patient_table.csv"],
                 purpose="Parts A and B of SPEC_2026-11-05_S3.md: separability gate, calibration against random gene sets, pairwise score relations.")
    pd.set_option("display.width", 260, "display.max_columns", 50, "display.max_rows", 300)
    print(gate[["cohort", "score", "set", "n", "genes_used", "r_pt", "A1_r2_on_pt", "A2_decile_sd_ratio", "A3_residual_reliability", "A4_percentile_in_RP", "RP_q975_reliability", "RP_sets", "A5_r2_residual_on_composition", "gate"]].round(3).to_string())
    print(calib[["cohort", "score", "genes_used", "r", "lo", "hi", "percentile_RE", "RE_median", "beyond_RE", "percentile_RES", "partial_r_given_G", "percentile_partial_G", "beyond_partial_G", "coherence", "coherence_RE_median", "r_score_G"]].round(3).to_string())
    print(json.dumps(decision, indent=1)); print(pd.DataFrame(check).round(3).to_string()); print(pd.DataFrame(retained).round(3).to_string())
    print("total", round(time.time() - started), flush=True)


if __name__ == "__main__":
    main()
