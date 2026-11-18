"""S3: independent recomputation of the two values the limb labels rest on, with different code paths.
Immune: partial r recovered from the t statistic of a statsmodels OLS with its own spline columns.
Morphology: scikit-learn StandardScaler and Ridge, fold by fold, with inner GroupKFold alpha selection, against fast_ridge predictions.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3_crosscheck.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s3_common as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import statsmodels.api as sm  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.linear_model import Ridge  # noqa: E402
from sklearn.model_selection import GroupKFold  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402

import fast_ridge as FR  # noqa: E402
import modules as mod  # noqa: E402
from common import XPS  # noqa: E402
from cv import splits_from_assignments  # noqa: E402

PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)


def harrell(x):
    """Own restricted cubic spline, written from the formula with knots at the same quantiles."""
    t = np.quantile(x, [0.05, 0.35, 0.65, 0.95])
    plus = lambda u: np.where(u > 0, u ** 3, 0.0)  # noqa: E731
    columns = [x]
    for j in range(2):
        columns.append((plus(x - t[j]) - plus(x - t[2]) * (t[3] - t[j]) / (t[3] - t[2]) + plus(x - t[3]) * (t[2] - t[j]) / (t[3] - t[2])) / (t[3] - t[0]) ** 2)
    return np.column_stack(columns)


def main():
    C.check_frozen()
    sets, _ = C.gene_sets()
    out = {}
    for cohort in (C.load_tcga(), C.load_cptac()):
        expr = cohort.expr
        y = expr[[g for g in mod.MYELOID_INFLAMMATION if g in expr.columns]]
        y = ((y - y.mean()) / (y.std(ddof=1) + 1e-9)).mean(axis=1).to_numpy()
        used = [g for g in sets[C.PRIMARY] if g in expr.columns and g not in set(mod.MYELOID_INFLAMMATION) and expr[g].mean() >= 1 and expr[g].std() > 0]
        x = ((expr[used] - expr[used].mean()) / expr[used].std(ddof=1)).mean(axis=1).to_numpy()
        pt_frame = expr[PT]
        pt = ((pt_frame - pt_frame.mean()) / pt_frame.std(ddof=1)).mean(axis=1).to_numpy()
        cov = cohort.cov[cohort.cov_names].to_numpy(float)
        keep = np.isfinite(cov).all(1)
        X = sm.add_constant(np.column_stack([x[keep], harrell(pt[keep]), cov[keep]]))
        fit = sm.OLS(y[keep], X).fit()
        t = fit.tvalues[1]
        out[f"{cohort.name}_partial_r"] = float(t / np.sqrt(t ** 2 + fit.df_resid))
    saved = pd.read_csv(C.OUT / "c_immune" / "immune_partial.csv")
    for cohort in ("TCGA", "CPTAC"):
        out[f"{cohort}_partial_r_saved"] = float(saved[(saved.cohort == cohort) & (saved.score == C.PRIMARY) & (saved.outcome == "myeloid_inflammation")].partial_r.iloc[0])
    # Morphology, repeat 0 only.
    cache = np.load(XPS / "input_audit" / "mean_embeddings.npz", allow_pickle=False)
    embeddings = cache["X"].astype(np.float64)
    patients = cache["patients"].astype(str)
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
    sites = assignments.drop_duplicates("patient").set_index("patient").loc[patients, "tss"].to_numpy(str)
    splits = splits_from_assignments(patients, assignments)[:5]
    tcga = C.load_tcga().subset(patients)
    y, used = C.score(tcga.expr, sets[C.PRIMARY], tcga.floor)
    rna_pt, _ = C.module(tcga.expr, PT)
    sk = np.full(len(y), np.nan)
    fr = np.full(len(y), np.nan)
    for train, test in splits:
        knots = C.rcs_knots(rna_pt[train])
        D_all = C.design(C.rcs_basis(rna_pt, knots))
        beta = np.linalg.lstsq(D_all[train], y[train], rcond=None)[0]
        res = y - D_all @ beta
        scaler = StandardScaler().fit(embeddings[train])
        Ztr, Zte = scaler.transform(embeddings[train]), scaler.transform(embeddings[test])
        best, best_err = None, np.inf
        for alpha in np.logspace(0, 6, 7):
            err = 0.0
            for a, b in GroupKFold(n_splits=min(3, len(np.unique(sites[train])))).split(Ztr, groups=sites[train]):
                inner = StandardScaler().fit(embeddings[train][a])
                model = Ridge(alpha=alpha, solver="svd").fit(inner.transform(embeddings[train][a]), res[train][a])
                err += ((model.predict(inner.transform(embeddings[train][b])) - res[train][b]) ** 2).mean()
            if err < best_err:
                best, best_err = alpha, err
        sk[test] = Ridge(alpha=best, solver="svd").fit(Ztr, res[train]).predict(Zte)
        fold = FR.OuterFold(embeddings, train, test, sites)
        index, values = fold.predict(C.fold_residuals(y[:, None], rna_pt, train))
        fr[index] = values[:, 0]
    out["repeat0_pearson_sklearn_fast_ridge"] = float(np.corrcoef(sk, fr)[0, 1])
    out["repeat0_max_abs_difference"] = float(np.abs(sk - fr).max())
    out["repeat0_T1_sklearn"] = float(C.partial_spearman(y, sk, [rna_pt])[0])
    out["repeat0_T1_fast_ridge"] = float(C.partial_spearman(y, fr, [rna_pt])[0])
    # A partial Spearman from residual ranks written out by hand, with a linear covariate, to catch a defect in the helper.
    ry, rp, rc = stats.rankdata(y), stats.rankdata(fr), stats.rankdata(rna_pt)
    e1 = ry - np.polyval(np.polyfit(rc, ry, 1), rc)
    e2 = rp - np.polyval(np.polyfit(rc, rp, 1), rc)
    out["repeat0_T1_linear_rank_by_hand"] = float(np.corrcoef(e1, e2)[0, 1])
    (C.OUT / "crosscheck.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
