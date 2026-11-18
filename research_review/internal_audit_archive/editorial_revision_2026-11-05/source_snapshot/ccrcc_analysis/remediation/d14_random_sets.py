"""D14 post hoc: random gene-set negative control for the PT survival association and image recovery.
    OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d14_random_sets.py
"""
import json
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, OUT_ROOT, XPS, outdir  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from scipy import stats  # noqa: E402

import bulk_io as B  # noqa: E402
import cptac_external as CE  # noqa: E402
import fast_ridge as FR  # noqa: E402
import modules as mod  # noqa: E402
import nephron_index as NI  # noqa: E402
from cv import splits_from_assignments  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
OUT = outdir("d14_pt_definitions")
COV = ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"]
N_SETS = 2000


def z(x):
    return (x - x.mean()) / x.std(ddof=0)


def cox(frame, score, covariates):
    d = frame[[score] + covariates + ["os_time", "os_event"]].dropna()
    d = d[d.os_time > 0].copy()
    d[score] = z(d[score])
    s = CoxPHFitter().fit(d, "os_time", "os_event").summary.loc[score]
    return float(np.exp(s["coef"])), float(np.exp(s["coef lower 95%"])), float(np.exp(s["coef upper 95%"])), len(d), int(d.os_event.sum())


def main():
    tumor, _ = B.tcga_split()
    surv = pd.read_csv(ART / "survival_full_table.csv", index_col=0)
    frozen = pd.read_csv(XPS.parents[1] / "pt_morphology_labels.csv", index_col=0)
    tumor = tumor.loc[frozen.index]
    means = tumor.mean(0)
    excluded = set(mod.PT_IDENTITY) | set(mod.FATTY_ACID_OXIDATION)
    pool = sorted(g for g in tumor.columns if means[g] >= 1 and g not in excluded and not g.startswith(("MT-", "RPL", "RPS")))
    values = tumor[pool].to_numpy(np.float64)
    values = (values - values.mean(0)) / (values.std(0, ddof=1) + 1e-9)
    global_score = pd.Series(values.mean(1), index=tumor.index)
    rng = np.random.default_rng(SEED)
    sets = [rng.choice(len(pool), 10, replace=False) for _ in range(N_SETS)]
    scores = np.column_stack([values[:, s].mean(1) for s in sets])
    frame = surv[COV + ["os_time", "os_event"]].join(frozen[["pt_identity_no_fbp1", "fatty_acid_oxidation", "myeloid_inflammation"]])
    d = frame.dropna(subset=COV + ["os_time", "os_event"])
    d = d[d.os_time > 0].copy()
    position = pd.Series(np.arange(len(tumor)), index=tumor.index).loc[d.index].to_numpy()
    base = d[COV + ["os_time", "os_event"]].copy()
    hrs = np.empty(N_SETS)
    for j in range(N_SETS):
        base["score"] = z(pd.Series(scores[position, j], index=d.index))
        hrs[j] = float(np.exp(CoxPHFitter().fit(base, "os_time", "os_event").params_["score"]))
    # Ridge recovery of every random set on the image folds.
    cache = np.load(XPS / "input_audit" / "mean_embeddings.npz", allow_pickle=False)
    X, patients = cache["X"].astype(np.float64), cache["patients"].astype(str)
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
    groups = assignments.drop_duplicates("patient").set_index("patient").loc[patients, "tss"].to_numpy(str)
    folds = FR.build_folds(X, splits_from_assignments(patients, assignments), groups)
    index_of = pd.Series(np.arange(len(tumor)), index=tumor.index).loc[patients].to_numpy()
    Y = scores[index_of]
    oof = np.zeros_like(Y)
    for start in range(0, N_SETS, 200):
        oof[:, start:start + 200] = FR.oof_matrix(folds, Y[:, start:start + 200], 5).mean(0)
    rho = FR.spearman_columns(Y, oof)
    pt = frozen.pt_identity_no_fbp1
    pearson_pt = np.array([np.corrcoef(pt.to_numpy(), scores[:, j])[0, 1] for j in range(N_SETS)])
    pd.DataFrame(dict(set=np.arange(N_SETS), hr=hrs, image_rho=rho, r_with_pt=pearson_pt)).to_csv(OUT / "random_gene_set_hr_rho.csv", index=False)

    # The PT score against this distribution, and conditional on the global score.
    frame["global"] = global_score
    pt_hr = cox(frame, "pt_identity_no_fbp1", COV)
    pt_given_global = cox(frame, "pt_identity_no_fbp1", COV + ["global"])
    global_alone = cox(frame, "global", COV)
    global_given_pt = cox(frame, "global", COV + ["pt_identity_no_fbp1"])
    ridge_saved = pd.read_csv(XPS / "oof_ridge.csv", index_col=0).loc[patients, "img_pt_identity_no_fbp1"].to_numpy(float)
    y_pt = frozen.loc[patients, "pt_identity_no_fbp1"].to_numpy(float)
    pt_rho = float(stats.spearmanr(y_pt, ridge_saved).statistic)
    g = global_score.loc[patients].to_numpy(float)
    global_oof = FR.oof_matrix(folds, g[:, None], 5).mean(0)[:, 0]
    def residual(a, b):
        slope, intercept = np.polyfit(b, a, 1)
        return a - slope * b - intercept
    mil = pd.read_csv(XPS / "oof_abmil.csv", index_col=0).loc[patients, "img_pt_identity_no_fbp1"].to_numpy(float)
    summary = dict(n_sets=N_SETS, genes_in_pool=len(pool), random_hr_median=float(np.median(hrs)), random_hr_q025=float(np.percentile(hrs, 2.5)), random_hr_q975=float(np.percentile(hrs, 97.5)),
                   share_random_hr_below_1=float((hrs < 1).mean()), pt_hr=pt_hr[0], pt_hr_percentile=float((hrs <= pt_hr[0]).mean()),
                   random_rho_median=float(np.median(rho)), random_rho_q025=float(np.percentile(rho, 2.5)), random_rho_q975=float(np.percentile(rho, 97.5)), pt_ridge_rho=pt_rho, pt_rho_percentile=float((rho <= pt_rho).mean()),
                   random_r_with_pt_mean=float(pearson_pt.mean()), r_pt_global=float(np.corrcoef(pt.to_numpy(), global_score.to_numpy())[0, 1]),
                   hr_pt_given_global=pt_given_global[0], hr_pt_given_global_lo=pt_given_global[1], hr_pt_given_global_hi=pt_given_global[2], n=pt_given_global[3], events=pt_given_global[4],
                   hr_global_alone=global_alone[0], hr_global_alone_lo=global_alone[1], hr_global_alone_hi=global_alone[2], hr_global_given_pt=global_given_pt[0], hr_global_given_pt_lo=global_given_pt[1], hr_global_given_pt_hi=global_given_pt[2],
                   global_image_rho=float(stats.spearmanr(g, global_oof).statistic), partial_image_rho_given_global_mil=float(stats.spearmanr(residual(y_pt, g), residual(mil, g)).statistic),
                   r_fao_pt_given_global=float(np.corrcoef(residual(frozen.pt_identity_no_fbp1.to_numpy(), global_score.to_numpy()), residual(frozen.fatty_acid_oxidation.to_numpy(), global_score.to_numpy()))[0, 1]),
                   r_myeloid_pt_given_global=float(np.corrcoef(residual(frozen.pt_identity_no_fbp1.to_numpy(), global_score.to_numpy()), residual(frozen.myeloid_inflammation.to_numpy(), global_score.to_numpy()))[0, 1]))
    # CPTAC check of the same comparison.
    cohort = NI.load_cohort("CPTAC")
    log = cohort["tumor_log"]
    keep = [g for g in pool if g in log.columns]
    c_values = log[keep].to_numpy(np.float64)
    c_values = (c_values - c_values.mean(0)) / (c_values.std(0, ddof=1) + 1e-9)
    c_global = pd.Series(c_values.mean(1), index=log.index)
    clin = CE.clinical().join(mod.module_score(log, mod.PT_DIFFERENTIATION_NO_FBP1).rename("pt")).join(c_global.rename("global"))
    c_cov = ["age", "sex_male", "grade_high", "stage_high"]
    summary["cptac_r_pt_global"] = float(np.corrcoef(clin.dropna(subset=["pt"]).pt, clin.dropna(subset=["pt"])["global"])[0, 1])
    c_res = cox(clin, "pt", c_cov + ["global"])
    summary.update(cptac_hr_pt_given_global=c_res[0], cptac_hr_pt_given_global_lo=c_res[1], cptac_hr_pt_given_global_hi=c_res[2])
    (OUT / "random_set_summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
