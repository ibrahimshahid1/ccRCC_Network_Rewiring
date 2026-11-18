"""S3 Part C: immune limb. Spec: results/remediation_2026-11-05/hypoxia/SPEC_2026-11-05_S3.md.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3b_immune.py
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
import statsmodels.api as sm  # noqa: E402

import s3_common as C  # noqa: E402
import modules as mod  # noqa: E402
from common import ART, OUT_ROOT, REPO, write_readme  # noqa: E402

OUT = C.OUT / "c_immune"
OUT.mkdir(parents=True, exist_ok=True)
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
BOOT = 2000
BOOT_EXCESS = 1000
N_RP_PRIMARY, N_RP_SECONDARY, N_RPC = 2000, 1000, 500
THORSSON = REPO / "data" / "external" / "thorsson2018_panimmune_2026-11-05"
PRIMARY_OUT = ["myeloid_inflammation", "immune"]
MODULE_OUT = {"myeloid_inflammation": mod.MYELOID_INFLAMMATION, "immune": mod.IMMUNE, "t_effector": mod.T_EFFECTOR, "immotion_myeloid": mod.IMMOTION_MYELOID, "javelin26": mod.JAVELIN26, "stromal": mod.STROMAL}
TABLE_OUT = ["leukocyte_fraction", "cibersort_macrophages", "cibersort_m2", "cibersort_cd8", "cibersort_treg", "cibersort_neutrophils"]


def thorsson_tables(patients):
    """Leukocyte fraction (one value per sample, tumor samples only) and CIBERSORT relative fractions, per patient."""
    leuk = pd.read_csv(THORSSON / "TCGA_all_leuk_estimate.masked.20170107.tsv", sep="\t", header=None, names=["type", "sample", "value"])
    leuk = leuk[leuk.type == "KIRC"]
    leuk = leuk[leuk["sample"].str[13:15].astype(int) < 10]
    leuk["patient"] = leuk["sample"].str[:12]
    fraction = leuk.groupby("patient").value.mean()
    ciber = pd.read_csv(THORSSON / "TCGA.Kallisto.fullIDs.cibersort.relative.tsv", sep="\t")
    ciber = ciber[ciber.CancerType == "KIRC"].copy()
    ciber["sample"] = ciber.SampleID.str.replace(".", "-", regex=False)
    ciber = ciber[ciber["sample"].str[13:15].astype(int) < 10]
    ciber["patient"] = ciber["sample"].str[:12]
    grouped = ciber.groupby("patient").mean(numeric_only=True)
    out = pd.DataFrame(index=patients)
    out["leukocyte_fraction"] = fraction.reindex(patients)
    out["cibersort_macrophages"] = (grouped["Macrophages.M0"] + grouped["Macrophages.M1"] + grouped["Macrophages.M2"]).reindex(patients)
    out["cibersort_m2"] = grouped["Macrophages.M2"].reindex(patients)
    out["cibersort_cd8"] = grouped["T.cells.CD8"].reindex(patients)
    out["cibersort_treg"] = grouped["T.cells.regulatory..Tregs."].reindex(patients)
    out["cibersort_neutrophils"] = grouped["Neutrophils"].reindex(patients)
    return out


def covariate_matrix(cohort, names=None):
    names = cohort.cov_names if names is None else names
    return cohort.cov[names].to_numpy(float)


def fit_row(y, score_values, pt, cov, sites):
    """Standardized y and score on score + RCS(PT) + covariates, with cluster-robust or HC3 P. Returns beta, partial r, delta R2, P."""
    Dbase = C.design(C.rcs_basis(pt, C.rcs_knots(pt)), cov) if cov is not None and cov.shape[1] else C.design(C.rcs_basis(pt, C.rcs_knots(pt)))
    ys, xs = C.zscore(y), C.zscore(score_values)
    X = np.column_stack([xs, Dbase])
    if sites is not None:
        model = sm.OLS(ys, X).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(sites)[0], "use_correction": True}, use_t=False)
        t = model.params[0] / model.bse[0]
        p = float(2 * stats.t.sf(abs(t), len(np.unique(sites)) - 1))
    else:
        model = sm.OLS(ys, X).fit(cov_type="HC3", use_t=False)
        t = model.params[0] / model.bse[0]
        p = float(2 * stats.t.sf(abs(t), len(ys) - X.shape[1]))
    r2_base = 1 - (C.residual_matrix(ys[:, None], Dbase) ** 2).sum() / ((ys - ys.mean()) ** 2).sum()
    r2_full = 1 - model.ssr / ((ys - ys.mean()) ** 2).sum()
    return dict(beta=float(model.params[0]), partial_r=float(C.partial_r(ys, xs, Dbase)[0]), delta_r2=float(r2_full - r2_base), r2_base=float(r2_base), p=p)


def boot_partial(y, x, pt, cov, sites, rng, reps=BOOT):
    n = len(y)
    values = np.empty(reps)
    if sites is not None:
        unique, index = C.cluster_index(sites)
    for b in range(reps):
        i = C.cluster_draw(unique, index, rng) if sites is not None else rng.integers(0, n, n)
        ptb = pt[i]
        D = C.design(C.rcs_basis(ptb, C.rcs_knots(ptb)), cov[i]) if cov is not None and cov.shape[1] else C.design(C.rcs_basis(ptb, C.rcs_knots(ptb)))
        try:
            values[b] = C.partial_r(y[i], x[i], D)[0]
        except np.linalg.LinAlgError:
            values[b] = np.nan
    return values


def analysis_mask(y, cov, pt):
    keep = np.isfinite(y) & np.isfinite(pt)
    if cov is not None and cov.shape[1]:
        keep &= np.isfinite(cov).all(1)
    return keep


def run_cohort(cohort, sets, tables, all_declared, outcome_genes, seed, tag=""):
    started = time.time()
    rng = np.random.default_rng(seed)
    expr = cohort.expr
    pt, _ = C.module(expr, PT)
    cov = covariate_matrix(cohort)
    sites = cohort.site
    pool = C.Pool(expr, C.pool_genes(cohort, all_declared, outcome_genes))
    G = C.zscore(expr[C.pool_genes(cohort, all_declared)].to_numpy(np.float32)).mean(1).astype(float)
    outcomes = list(MODULE_OUT) + (TABLE_OUT if tables is not None else [])
    rows, sens_rows, random_store = [], [], {}
    # Random reference sets once per score: matched on size, expression and r with PT in this cohort.
    for j, name in enumerate(C.SEVEN):
        used_all = C.used_genes(expr, sets[name], cohort.floor)
        score_all = C.zscore(expr[used_all].to_numpy(float)).mean(1)
        target = float(np.corrcoef(score_all, pt)[0, 1])
        deciles = pool.target_deciles(expr, used_all)
        wanted = N_RP_PRIMARY if name == C.PRIMARY else N_RP_SECONDARY
        path = OUT / f"sets_{cohort.name}{tag}_{name}_RP.npz"
        if path.exists():
            S = C.load_sets(path)
            tol, attempts = np.nan, np.nan
        else:
            S, tol, attempts = C.matched_pt(pool, deciles, pt, target, wanted, rng)
            C.save_sets(path, S)
        R = pool.scores(S)
        print(cohort.name, name, "RP sets", len(S), "tol", tol, "attempts", attempts, round(time.time() - started), flush=True)
        for outcome in outcomes:
            if outcome in MODULE_OUT:
                # Spec: genes shared by a score and a module are removed from the score for that test.
                used = [g for g in used_all if g not in set(MODULE_OUT[outcome])]
                y_all = C.module(expr, MODULE_OUT[outcome])[0]
            else:
                used = list(used_all)
                y_all = tables[outcome].to_numpy(float)
            if len(used) < 2:
                rows.append(dict(cohort=cohort.name, score=name, outcome=outcome, note="fewer than 2 score genes after removing shared genes"))
                continue
            x_all = C.zscore(expr[used].to_numpy(float)).mean(1)
            keep = analysis_mask(y_all, cov, pt)
            y, x, p_, c_ = y_all[keep], x_all[keep], pt[keep], cov[keep]
            s_ = sites[keep] if sites is not None else None
            fit = fit_row(y, x, p_, c_, s_)
            boot_rng = np.random.default_rng(seed + 1000 * j + (hash_outcome(outcome)))
            draws = boot_partial(y, x, p_, c_, s_, boot_rng)
            lo, hi = np.nanpercentile(draws, [2.5, 97.5])
            D = C.design(C.rcs_basis(p_, C.rcs_knots(p_)), c_)
            random_partial = C.partial_r(y, R[keep], D)
            row = dict(cohort=cohort.name, score=name, outcome=outcome, n=int(keep.sum()), genes_used=len(used), shared_removed=len(used_all) - len(used), **fit, lo=float(lo), hi=float(hi), RP_sets=len(S), RP_median=float(np.median(random_partial)), RP_q025=float(np.percentile(random_partial, 2.5)), RP_q975=float(np.percentile(random_partial, 97.5)), percentile_RP=C.percentile_of(fit["partial_r"], random_partial), beyond_RP=C.beyond(fit["partial_r"], random_partial))
            # Interval of partial r minus the RP median, against 200 sets, for the primary outcomes.
            if outcome in PRIMARY_OUT and cohort.name == "TCGA":
                excess = []
                ex_rng = np.random.default_rng(seed + 7000 + j)
                subset = R[keep][:, ex_rng.choice(R.shape[1], min(200, R.shape[1]), replace=False)]
                if s_ is not None:
                    unique, index = C.cluster_index(s_)
                for b in range(BOOT_EXCESS):
                    i = C.cluster_draw(unique, index, ex_rng) if s_ is not None else ex_rng.integers(0, len(y), len(y))
                    Db = C.design(C.rcs_basis(p_[i], C.rcs_knots(p_[i])), c_[i])
                    observed = C.partial_r(y[i], x[i], Db)[0]
                    reference = np.median(C.partial_r(y[i], subset[i], Db))
                    excess.append(observed - reference)
                row.update(excess_lo=float(np.nanpercentile(excess, 2.5)), excess_hi=float(np.nanpercentile(excess, 97.5)))
            rows.append(row)
            # Sensitivity for all scores on the primary outcomes, and for the primary score on every outcome.
            if outcome in PRIMARY_OUT or name == C.PRIMARY:
                sens_rows += sensitivities(cohort, name, outcome, y_all, x_all, pt, cov, sites, G, keep)
        print(cohort.name, name, "done", round(time.time() - started), flush=True)
    return rows, sens_rows


def hash_outcome(text):
    return sum(ord(ch) * (i + 1) for i, ch in enumerate(text)) % 997


def sensitivities(cohort, score_name, outcome, y_all, x_all, pt, cov, sites, G, keep):
    rows = []
    base = dict(cohort=cohort.name, score=score_name, outcome=outcome)

    def one(label, mask, extra=None):
        y, x, p_, c_ = y_all[mask], x_all[mask], pt[mask], cov[mask]
        columns = [C.rcs_basis(p_, C.rcs_knots(p_)), c_]
        if extra is not None:
            columns.append(extra[mask])
        D = C.design(*columns)
        rows.append(dict(base, sensitivity=label, n=int(mask.sum()), partial_r=float(C.partial_r(y, x, D)[0])))

    one("reference", keep)
    if sites is not None:
        counts = pd.Series(sites[keep]).value_counts()
        dummies = np.column_stack([(sites == s).astype(float) for s in counts[counts >= 3].index[1:]])
        one("site fixed effects", keep, dummies)
    if cohort.nephron is not None:
        nephron = cohort.nephron.to_numpy(float)
        mask = keep & np.isfinite(nephron)
        one("nephron index added", mask, nephron[:, None])
    if cohort.flag is not None:
        one("flagged excluded", keep & ~cohort.flag.to_numpy())
    one("G added", keep, G[:, None])
    # Linear PT by score interaction on the same complete cases.
    y, x, p_, c_ = C.zscore(y_all[keep]), C.zscore(x_all[keep]), C.zscore(pt[keep]), cov[keep]
    X = np.column_stack([np.ones(len(y)), x, C.rcs_basis(p_, C.rcs_knots(p_)), c_, x * p_])
    if sites is not None:
        model = sm.OLS(y, X).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(sites[keep])[0]})
        t = model.params[-1] / model.bse[-1]
        p = float(2 * stats.t.sf(abs(t), len(np.unique(sites[keep])) - 1))
    else:
        model = sm.OLS(y, X).fit(cov_type="HC3")
        t = model.params[-1] / model.bse[-1]
        p = float(2 * stats.t.sf(abs(t), len(y) - X.shape[1]))
    rows.append(dict(base, sensitivity="PT by score interaction", n=int(keep.sum()), partial_r=float(model.params[-1]), interaction_p=p))
    # Slope within PT tertiles.
    tertile = pd.qcut(pt[keep], 3, labels=False)
    for level, label in zip((0, 1, 2), ("low", "middle", "high")):
        mask = tertile == level
        D = C.design(p_[mask], c_[mask])
        rows.append(dict(base, sensitivity=f"within PT tertile, {label}", n=int(mask.sum()), partial_r=float(C.partial_r(y[mask], x[mask], D)[0])))
    return rows


def coherent_reference(cohort, name, sets, tables, all_declared, outcome_genes, seed):
    """R-PC reference for the primary score on the primary outcomes."""
    rng = np.random.default_rng(seed)
    expr = cohort.expr
    pt, _ = C.module(expr, PT)
    cov = covariate_matrix(cohort)
    pool = C.Pool(expr, C.pool_genes(cohort, all_declared, outcome_genes))
    used_all = C.used_genes(expr, sets[name], cohort.floor)
    score_all = C.zscore(expr[used_all].to_numpy(float)).mean(1)
    target = float(np.corrcoef(score_all, pt)[0, 1])
    target_coh = C.coherence(score_all, len(used_all))
    deciles = pool.target_deciles(expr, used_all)
    path = OUT / f"sets_{cohort.name}_{name}_RPC.npz"
    if path.exists():
        S = C.load_sets(path)
    else:
        S, _, attempts = C.matched_pt(pool, deciles, pt, target, N_RPC, rng, target_coherence=target_coh)
        C.save_sets(path, S)
        print(cohort.name, name, "RPC sets", len(S), "attempts", attempts, flush=True)
    rows = []
    if not S:
        return [dict(cohort=cohort.name, score=name, RPC_sets=0, target_coherence=target_coh)]
    R = pool.scores(S)
    for outcome in PRIMARY_OUT:
        y_all = C.module(expr, MODULE_OUT[outcome])[0]
        used = [g for g in used_all if g not in set(MODULE_OUT[outcome])]
        x_all = C.zscore(expr[used].to_numpy(float)).mean(1)
        keep = analysis_mask(y_all, cov, pt)
        D = C.design(C.rcs_basis(pt[keep], C.rcs_knots(pt[keep])), cov[keep])
        observed = float(C.partial_r(y_all[keep], x_all[keep], D)[0])
        random_partial = C.partial_r(y_all[keep], R[keep], D)
        rows.append(dict(cohort=cohort.name, score=name, outcome=outcome, RPC_sets=len(S), target_coherence=target_coh, partial_r=observed, RPC_median=float(np.median(random_partial)), RPC_q025=float(np.percentile(random_partial, 2.5)), RPC_q975=float(np.percentile(random_partial, 97.5)), percentile_RPC=C.percentile_of(observed, random_partial), beyond_RPC=C.beyond(observed, random_partial)))
    return rows


def main():
    C.check_frozen()
    started = time.time()
    sets, _ = C.gene_sets()
    all_declared = sorted({g for v in sets.values() for g in v})
    outcome_genes = sorted({g for v in MODULE_OUT.values() for g in v})
    tcga, cptac, emtab = C.load_tcga(), C.load_cptac(), C.load_emtab()
    tables = thorsson_tables(tcga.expr.index)
    print("table coverage", tables.notna().sum().to_dict(), flush=True)
    rows, sens = [], []
    for offset, (cohort, table) in enumerate(((tcga, tables), (cptac, None), (emtab, None))):
        r, s = run_cohort(cohort, sets, table, all_declared, outcome_genes, C.SEED + 20000 * (offset + 1))
        rows += r
        sens += s
        pd.DataFrame(rows).to_csv(OUT / "immune_partial_checkpoint.csv", index=False)
    result = pd.DataFrame(rows)
    result["q"] = np.nan
    for cohort in result.cohort.unique():
        mask = result.cohort == cohort
        result.loc[mask, "q"] = C.bh(result.loc[mask, "p"].to_numpy())
    result.to_csv(OUT / "immune_partial.csv", index=False)
    sensitivity = pd.DataFrame(sens)
    sensitivity.to_csv(OUT / "immune_sensitivity.csv", index=False)
    coherent = []
    for cohort in (tcga, cptac):
        for name in (C.PRIMARY, "hif_target", "buffa_metagene"):
            coherent += coherent_reference(cohort, name, sets, tables, all_declared, outcome_genes, C.SEED + 41000 + hash_outcome(name) + hash_outcome(cohort.name))
            print("RPC", cohort.name, name, round(time.time() - started), flush=True)
    coherent = pd.DataFrame(coherent)
    coherent.to_csv(OUT / "immune_coherent_reference.csv", index=False)
    # Labels for the primary score.
    labels = {}
    for outcome in PRIMARY_OUT:
        a = result[(result.cohort == "TCGA") & (result.score == C.PRIMARY) & (result.outcome == outcome)].iloc[0]
        b = result[(result.cohort == "CPTAC") & (result.score == C.PRIMARY) & (result.outcome == outcome)].iloc[0]
        labels[outcome] = C.immune_label(a.partial_r, a.lo, a.hi, a.q, bool(a.beyond_RP), b.partial_r, b.lo, b.hi, bool(b.beyond_RP), a.excess_lo, a.excess_hi)
    limb = C.immune_limb(list(labels.values()))
    # The same rule applied to each secondary score, reported and not used for the verdict.
    other = {}
    for name in C.SECONDARY:
        for outcome in PRIMARY_OUT:
            a = result[(result.cohort == "TCGA") & (result.score == name) & (result.outcome == outcome)]
            b = result[(result.cohort == "CPTAC") & (result.score == name) & (result.outcome == outcome)]
            if len(a) and len(b) and pd.notna(a.iloc[0].get("partial_r")) and pd.notna(b.iloc[0].get("partial_r")):
                a, b = a.iloc[0], b.iloc[0]
                other[f"{name}|{outcome}"] = C.immune_label(a.partial_r, a.lo, a.hi, a.q, bool(a.beyond_RP), b.partial_r, b.lo, b.hi, bool(b.beyond_RP), a.excess_lo, a.excess_hi)
    flagged = sensitivity[(sensitivity.sensitivity == "flagged excluded") & (sensitivity.score == C.PRIMARY) & (sensitivity.outcome.isin(PRIMARY_OUT))]
    decision = dict(primary_score=C.PRIMARY, labels=labels, limb=limb, secondary_labels=other, flagged_excluded_partial_r=flagged[["cohort", "outcome", "partial_r"]].to_dict("records"))
    (OUT / "immune_decision.json").write_text(json.dumps(decision, indent=1))
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3b_immune.py", C.SEED,
                 [C.SPEC, C.GENE_SETS, ART / "survival_full_table.csv", THORSSON / "TCGA_all_leuk_estimate.masked.20170107.tsv", THORSSON / "TCGA.Kallisto.fullIDs.cibersort.relative.tsv"],
                 purpose="Part C of SPEC_2026-11-05_S3.md: immune limb.")
    pd.set_option("display.width", 260, "display.max_columns", 50, "display.max_rows", 400, "display.max_colwidth", 40)
    print(result[result.outcome.isin(PRIMARY_OUT + ["leukocyte_fraction"])][["cohort", "score", "outcome", "n", "genes_used", "partial_r", "lo", "hi", "q", "delta_r2", "RP_median", "RP_q025", "RP_q975", "percentile_RP", "beyond_RP", "excess_lo", "excess_hi"]].round(3).to_string())
    print(coherent.round(3).to_string()); print(json.dumps(decision, indent=1)); print("total", round(time.time() - started))


if __name__ == "__main__":
    main()
