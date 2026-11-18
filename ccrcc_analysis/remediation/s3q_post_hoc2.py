"""S3 post hoc P9 and P10. Amendment: results/remediation_2026-11-05/hypoxia/AMENDMENT_2_2026-11-05_S3_post_hoc.md.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3q_post_hoc2.py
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
from lifelines import CoxPHFitter  # noqa: E402

import fast_ridge as FR  # noqa: E402
import modules as mod  # noqa: E402
import s3c_morphology as MO  # noqa: E402
from common import ART, XPS, sha256, write_readme  # noqa: E402
from cv import splits_from_assignments  # noqa: E402

OUT = C.OUT / "p_post_hoc"
AMENDMENT = C.OUT / "AMENDMENT_2_2026-11-05_S3_post_hoc.md"
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
OUTCOME_GENES = sorted(set(mod.MYELOID_INFLAMMATION) | set(mod.IMMUNE) | set(mod.STROMAL) | set(mod.T_EFFECTOR) | set(mod.IMMOTION_MYELOID) | set(mod.JAVELIN26))


def z(x):
    x = np.asarray(x, float)
    return (x - x.mean()) / x.std(ddof=0)


def g_renormalized(cohort, pool):
    tpm = np.power(2.0, cohort.expr.astype(np.float64)) - 1
    top = tpm.mean(0).sort_values(ascending=False).index[:100]
    mt = [g for g in tpm.columns if g.startswith("MT-")]
    kept = [g for g in tpm.columns if g not in set(top) and g not in set(mt)]
    renorm = np.log2(tpm[kept].div(tpm[kept].sum(1), axis=0) * 1e6 + 1)
    return C.zscore(renorm[[g for g in pool if g in renorm.columns]].to_numpy(np.float32)).mean(1).astype(float)


def p9(cohort, covariates, all_declared, seed):
    expr = cohort.expr
    pt = C.module(expr, PT)[0]
    pool = C.pool_genes(cohort, all_declared)
    G = C.zscore(expr[pool].to_numpy(np.float32)).mean(1).astype(float)
    G2 = g_renormalized(cohort, pool)
    frame = cohort.cov[covariates + ["os_time", "os_event"]].copy()
    frame["pt"], frame["G"], frame["G2"] = pt, G, G2
    frame = frame.dropna()
    frame = frame[frame.os_time > 0].copy()
    for column in ["pt", "G", "G2", "age"] + (["purity_absolute"] if "purity_absolute" in covariates else []):
        frame[column] = z(frame[column])
    rows = []
    reference = None
    for label, extra in (("without G", []), ("with G", ["G"]), ("with renormalized G", ["G2"])):
        s = CoxPHFitter().fit(frame[covariates + ["pt"] + extra + ["os_time", "os_event"]], "os_time", "os_event").summary.loc["pt"]
        hr, lo, hi = float(np.exp(s["coef"])), float(np.exp(s["coef lower 95%"])), float(np.exp(s["coef upper 95%"]))
        if reference is None:
            reference = (hr, lo, hi)
        read = "reference" if label == "without G" else ("robust" if reference[1] <= hr <= reference[2] and (reference[2] >= 1 or hi < 1) else "sensitive")
        rows.append(dict(cohort=cohort.name, model=label, n=len(frame), events=int(frame.os_event.sum()), HR=hr, lo=lo, hi=hi, read=read))
    hr_table = pd.DataFrame(rows)
    rng = np.random.default_rng(seed)
    corr_rows = []
    n = len(expr)
    idx = rng.integers(0, n, (2000, n))
    for name, genes in (("FAO", mod.FATTY_ACID_OXIDATION), ("myeloid inflammation", mod.MYELOID_INFLAMMATION)):
        axis = C.module(expr, genes)[0]
        for label, D in (("Pearson", None), ("partial given G", C.design(G))):
            if D is None:
                r = float(np.corrcoef(pt, axis)[0, 1])
                draws = np.array([np.corrcoef(pt[i], axis[i])[0, 1] for i in idx])
            else:
                r = float(C.partial_r(pt, axis, D)[0])
                draws = np.array([C.partial_r(pt[i], axis[i], D[i])[0] for i in idx])
            lo, hi = np.percentile(draws, [2.5, 97.5])
            corr_rows.append(dict(cohort=cohort.name, axis=name, statistic=label, n=n, r=r, lo=float(lo), hi=float(hi)))
    return hr_table, pd.DataFrame(corr_rows)


def p10(sets, all_declared):
    cache = np.load(XPS / "input_audit" / "mean_embeddings.npz", allow_pickle=False)
    X_all, patients_all = cache["X"].astype(np.float64), cache["patients"].astype(str)
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
    tcga_all = C.load_tcga().subset(patients_all)
    keep = ~tcga_all.flag.to_numpy()
    patients = patients_all[keep]
    assign = assignments[assignments.patient.isin(patients)]
    sites = assign.drop_duplicates("patient").set_index("patient").loc[patients, "tss"].to_numpy(str)
    splits = splits_from_assignments(patients, assign)
    folds = FR.build_folds(X_all[keep], splits, sites)
    tcga = tcga_all.subset(patients)
    expr = tcga.expr
    pt = C.module(expr, PT)[0]
    image = FR.oof_matrix(folds, pt[:, None], MO.N_REPEATS).mean(0)[:, 0]
    pool = C.Pool(expr, C.pool_genes(tcga, all_declared, OUTCOME_GENES))
    G = C.zscore(expr[C.pool_genes(tcga, all_declared)].to_numpy(np.float32)).mean(1).astype(float)
    purity = tcga.cov["purity_absolute"].to_numpy(float)
    nephron = tcga.nephron.to_numpy(float)
    mask = np.isfinite(purity) & np.isfinite(nephron)
    rows = []
    for j, name in enumerate((C.PRIMARY, "immotion_angio")):
        values, used = C.score(expr, sets[name], tcga.floor)
        rng = np.random.default_rng(C.SEED + 71000 + j)
        pred = MO.predict_residuals(folds, splits, values[:, None], pt)[:, 0]
        S, tol, _ = C.matched_pt(pool, pool.target_deciles(expr, used), pt, float(np.corrcoef(values, pt)[0, 1]), 1000, rng)
        R = pool.scores(S)
        pred_r = MO.predict_residuals(folds, splits, R, pt)
        tg = C.partial_spearman(values, pred, [pt, image, G])[0]
        rg = C.partial_spearman(R, pred_r, [pt, image, G])
        imm = C.module(expr, mod.IMMUNE, set(sets[name]))[0]
        stro = C.module(expr, mod.STROMAL, set(sets[name]))[0]
        comp = [pt[mask], image[mask], purity[mask], imm[mask], stro[mask], nephron[mask]]
        t3 = C.partial_spearman(values[mask], pred[mask], comp)[0]
        r3 = C.partial_spearman(R[mask], pred_r[mask], comp)
        rows.append(dict(score=name, n=len(values), n_T3=int(mask.sum()), RP_sets=len(S), RP_tolerance=tol, T2_given_G=float(tg), T2_given_G_RP_median=float(np.nanmedian(rg)), T2_given_G_RP_q975=float(np.nanpercentile(rg, 97.5)), T2_given_G_percentile_RP=C.percentile_of(tg, rg), T3=float(t3), T3_RP_median=float(np.nanmedian(r3)), T3_RP_q975=float(np.nanpercentile(r3, 97.5)), T3_percentile_RP=C.percentile_of(t3, r3)))
    return pd.DataFrame(rows)


def main():
    C.check_frozen()
    started = time.time()
    (OUT / "amendment2_sha256.txt").write_text(sha256(AMENDMENT) + "\n")
    sets, _ = C.gene_sets()
    all_declared = sorted({g for v in sets.values() for g in v})
    tcga, cptac = C.load_tcga(), C.load_cptac()
    a, b = p9(tcga, ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"], all_declared, C.SEED + 70900)
    c, d = p9(cptac, ["age", "sex_male", "grade_high", "stage_high"], all_declared, C.SEED + 70901)
    hr = pd.concat([a, c], ignore_index=True)
    corr = pd.concat([b, d], ignore_index=True)
    hr.to_csv(OUT / "p9_pt_hr_given_G.csv", index=False)
    corr.to_csv(OUT / "p9_pt_axes_given_G.csv", index=False)
    flag = p10(sets, all_declared)
    flag.to_csv(OUT / "p10_flag_excluded_given_G.csv", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 30)
    print(hr.round(3).to_string()); print(corr.round(3).to_string()); print(flag.round(3).T.to_string()); print("total", round(time.time() - started), flush=True)


if __name__ == "__main__":
    main()
