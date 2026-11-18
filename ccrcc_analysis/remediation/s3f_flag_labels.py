"""S3: the flagged-excluded labels the specification lists as qualifiers. Exploratory, because the flag was defined post hoc in stage 1.
The rule is applied again on the set without flagged tumors, with random sets, folds and residualization redone in that set.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3f_flag_labels.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s3_common as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import fast_ridge as FR  # noqa: E402
import modules as mod  # noqa: E402
import s3b_immune as IM  # noqa: E402
import s3c_morphology as MO  # noqa: E402
from common import ART, XPS, write_readme  # noqa: E402
from cv import splits_from_assignments  # noqa: E402

OUT = C.OUT / "f_flag_labels"
OUT.mkdir(parents=True, exist_ok=True)
IM.OUT = OUT
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)


def immune(sets):
    all_declared = sorted({g for v in sets.values() for g in v})
    outcome_genes = sorted({g for v in IM.MODULE_OUT.values() for g in v})
    tcga, cptac = C.load_tcga(), C.load_cptac()
    tables = IM.thorsson_tables(tcga.expr.index)
    t_keep = list(tcga.expr.index[~tcga.flag.to_numpy()])
    c_keep = list(cptac.expr.index[~cptac.flag.to_numpy()])
    t_sub, c_sub = tcga.subset(t_keep), cptac.subset(c_keep)
    rows = []
    for offset, (cohort, table) in enumerate(((t_sub, tables.loc[t_keep]), (c_sub, None))):
        r, _ = IM.run_cohort(cohort, sets, table, all_declared, outcome_genes, C.SEED + 90000 * (offset + 1), tag="_noflag")
        rows += r
    result = pd.DataFrame(rows)
    result["q"] = np.nan
    for cohort in result.cohort.unique():
        mask = result.cohort == cohort
        result.loc[mask, "q"] = C.bh(result.loc[mask, "p"].to_numpy())
    result.to_csv(OUT / "immune_partial_noflag.csv", index=False)
    labels = {}
    for outcome in IM.PRIMARY_OUT:
        a = result[(result.cohort == "TCGA") & (result.score == C.PRIMARY) & (result.outcome == outcome)].iloc[0]
        b = result[(result.cohort == "CPTAC") & (result.score == C.PRIMARY) & (result.outcome == outcome)].iloc[0]
        labels[outcome] = C.immune_label(a.partial_r, a.lo, a.hi, a.q, bool(a.beyond_RP), b.partial_r, b.lo, b.hi, bool(b.beyond_RP), a.excess_lo, a.excess_hi)
    return labels, C.immune_limb(list(labels.values())), result


def morphology(sets):
    all_declared = sorted({g for v in sets.values() for g in v})
    cache = np.load(XPS / "input_audit" / "mean_embeddings.npz", allow_pickle=False)
    X_all, patients_all = cache["X"].astype(np.float64), cache["patients"].astype(str)
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
    tcga_all = C.load_tcga().subset(patients_all)
    keep_mask = ~tcga_all.flag.to_numpy()
    patients = patients_all[keep_mask]
    X = X_all[keep_mask]
    assign = assignments[assignments.patient.isin(patients)]
    sites = assign.drop_duplicates("patient").set_index("patient").loc[patients, "tss"].to_numpy(str)
    splits = splits_from_assignments(patients, assign)
    folds = FR.build_folds(X, splits, sites)
    tcga = tcga_all.subset(patients)
    expr = tcga.expr
    rna_pt, _ = C.module(expr, PT)
    image = FR.oof_matrix(folds, rna_pt[:, None], MO.N_REPEATS).mean(0)[:, 0]
    outcome_genes = sorted(set(mod.MYELOID_INFLAMMATION) | set(mod.IMMUNE) | set(mod.STROMAL) | set(mod.T_EFFECTOR) | set(mod.IMMOTION_MYELOID) | set(mod.JAVELIN26))
    pool = C.Pool(expr, C.pool_genes(tcga, all_declared, outcome_genes))
    observed, used = {}, {}
    for name in C.SEVEN:
        observed[name], used[name] = C.score(expr, sets[name], tcga.floor)
    Y = np.column_stack([observed[n] for n in C.SEVEN])
    pred = MO.predict_residuals(folds, splits, Y, rna_pt)
    T1, T2 = MO.statistics(Y, pred, rna_pt, image)
    blocks = C.block_labels(rna_pt, sites, 5)
    D = C.design(C.rcs_basis(rna_pt, C.rcs_knots(rna_pt)))
    rows = []
    unique, index = C.cluster_index(sites)
    for j, name in enumerate(C.SEVEN):
        y = Y[:, j]
        rng = np.random.default_rng(C.SEED + 95000 + j)
        fitted = y - C.residual_matrix(y[:, None], D)[:, 0]
        residual = y - fitted
        Yp = np.column_stack([fitted + C.permute_within(residual, blocks, rng) for _ in range(MO.PERMS)])
        P1, P2 = MO.run_targets(folds, splits, Yp, rna_pt, image, f"perm {name}")
        del Yp
        S, tol, _ = C.matched_pt(pool, pool.target_deciles(expr, used[name]), rna_pt, float(np.corrcoef(y, rna_pt)[0, 1]), MO.N_RP_PRIMARY if name == C.PRIMARY else MO.N_RP_SECONDARY, rng)
        R = pool.scores(S)
        R1, R2 = MO.run_targets(folds, splits, R, rna_pt, image, f"RP {name}")
        take = rng.choice(len(S), min(200, len(S)), replace=False)
        pred_r = MO.predict_residuals(folds, splits, R[:, take], rna_pt)
        excess = np.empty(MO.BOOT_EXCESS)
        for b in range(MO.BOOT_EXCESS):
            i = C.cluster_draw(unique, index, rng)
            excess[b] = C.partial_spearman(y[i], pred[i, j], [rna_pt[i], image[i]])[0] - np.nanmedian(C.partial_spearman(R[i][:, take], pred_r[i], [rna_pt[i], image[i]]))
        rows.append(dict(score=name, n=len(y), T1=float(T1[j]), T2=float(T2[j]), perm_p_T1=float((1 + np.nansum(P1 >= T1[j])) / (MO.PERMS + 1)), perm_p_T2=float((1 + np.nansum(P2 >= T2[j])) / (MO.PERMS + 1)), RP_sets=len(S), RP_tolerance=tol, RP_median_T2=float(np.nanmedian(R2)), RP_q975_T2=float(np.nanpercentile(R2, 97.5)), percentile_RP_T1=C.percentile_of(T1[j], R1), percentile_RP_T2=C.percentile_of(T2[j], R2), excess_T2=float(T2[j] - np.nanmedian(R2)), excess_T2_lo=float(np.nanpercentile(excess, 2.5)), excess_T2_hi=float(np.nanpercentile(excess, 97.5))))
        print(rows[-1], flush=True)
    table = pd.DataFrame(rows)
    table["q_T1"] = C.bh(table.perm_p_T1.to_numpy())
    table["q_T2"] = C.bh(table.perm_p_T2.to_numpy())
    table.to_csv(OUT / "morphology_noflag.csv", index=False)
    rng = np.random.default_rng(C.SEED + 96000)
    y = Y[:, 0]
    means = {}
    for kind in ("all", "within site"):
        Ys = np.column_stack([y[rng.permutation(len(y))] if kind == "all" else C.permute_within(y, pd.factorize(sites)[0], rng) for _ in range(MO.N_SHUFFLE)])
        _, S2 = MO.run_targets(folds, splits, Ys, rna_pt, image, f"shuffle {kind}")
        means[kind] = float(np.nanmean(S2))
    validity = all(v <= 0.05 for v in means.values())
    labels = {r.score: C.morphology_label(validity, r.T1, r.T2, r.percentile_RP_T1, r.percentile_RP_T2, r.q_T1, r.q_T2, r.excess_T2_hi) for r in table.itertuples()}
    return labels, means, table


def main():
    C.check_frozen()
    started = time.time()
    sets, _ = C.gene_sets()
    immune_labels, limb, _ = immune(sets)
    print("immune", immune_labels, limb, round(time.time() - started), flush=True)
    morph_labels, means, table = morphology(sets)
    decision = dict(status="exploratory: flag defined post hoc in stage 1", immune_labels=immune_labels, immune_limb=limb, morphology_labels=morph_labels, morphology_label_primary=morph_labels[C.PRIMARY], shuffled_label_mean_T2=means)
    (OUT / "flag_decision.json").write_text(json.dumps(decision, indent=1))
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3f_flag_labels.py", C.SEED, [C.SPEC, C.GENE_SETS, XPS / "input_audit" / "mean_embeddings.npz", XPS / "cv_assignments.csv", ART / "survival_full_table.csv"],
                 purpose="Flagged-excluded labels listed as qualifiers in SPEC_2026-11-05_S3.md. Pipeline, folds and random sets redone without flagged tumors. No effect on the verdict.")
    pd.set_option("display.width", 220, "display.max_columns", 30)
    print(table.round(3).to_string()); print(json.dumps(decision, indent=1)); print("total", round(time.time() - started), flush=True)


if __name__ == "__main__":
    main()
