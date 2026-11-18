"""Evaluate H1, then exploratory H2/H3 from verified site-separated OOF predictions.

The dated run specification is required. Primary purity-controlled H2 additionally
requires validated metadata for the exact diagnostic slide. Convergence failures
remain unavailable, and fixed-prediction bootstrap intervals are labeled conditional.

    python hne_pipeline/evaluate.py --run-dir <versioned-run> --dry-run
    python hne_pipeline/evaluate.py --run-dir <versioned-run>
"""
from __future__ import annotations
import argparse
import json
import warnings
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import config as C  # noqa: E402
from contracts import atomic_text, file_sha256, verify_labels
from cv import splits_from_assignments

PURITY = "purity_absolute"
BASELINES = {"grade (4-level)": ["grade4"],
             "stage (4-level)": ["stage4"],
             "site (TSS)": ["tss"],
             "purity (ABSOLUTE)": [PURITY],
             "purity (ABSOLUTE spline sensitivity)": [PURITY],
             "grade + stage + site + purity": ["grade4", "stage4", "tss", PURITY],
             "Aran H&E (sample-level sensitivity)": ["purity_aran_he"],
             "exact-slide purity": ["slide_purity"],
             "grade + ABSOLUTE + exact-slide purity": ["grade4", PURITY, "slide_purity"]}


def _z(x):
    x = np.asarray(x, float)
    return (x - np.nanmean(x)) / (np.nanstd(x) + 1e-9)


def bootstrap_indices(n, B, seed=0, groups=None):
    rng = np.random.default_rng(seed)
    if groups is None:
        for _ in range(B):
            yield rng.integers(0, n, n)
    else:
        groups = np.asarray(groups)
        sites = np.unique(groups)
        for _ in range(B):
            yield np.concatenate([np.flatnonzero(groups == site)
                                  for site in rng.choice(sites, len(sites), replace=True)])


def spearman_ci(a, b, B=1000, seed=0, groups=None, predictive=False):
    a, b = np.asarray(a, float), np.asarray(b, float)
    keep = np.isfinite(a) & np.isfinite(b)
    a, b = a[keep], b[keep]
    groups = None if groups is None else np.asarray(groups)[keep]
    if len(a) < 3 or np.ptp(a) == 0 or np.ptp(b) == 0:
        return dict(spearman=np.nan, ci_lo=np.nan, ci_hi=np.nan, n=len(a), r2=np.nan, mae=np.nan)
    boot = np.array([stats.spearmanr(a[i], b[i]).statistic
                     for i in bootstrap_indices(len(a), B, seed, groups)])
    boot = boot[np.isfinite(boot)]
    low, high = np.percentile(boot, [2.5, 97.5]) if len(boot) else (np.nan, np.nan)
    result = dict(spearman=float(stats.spearmanr(a, b).statistic), ci_lo=float(low),
                  ci_hi=float(high), n=int(len(a)))
    if predictive:
        result.update(r2=float(1 - ((a-b)**2).sum()/((a-a.mean())**2).sum()),
                      mae=float(np.abs(a-b).mean()))
    return result


# ------------------------------- H1: recovery -------------------------------
def h1_recovery(df, labels=C.LABELS, B=1000, seed=0):
    rows = []
    for label in labels:
        if f"img_{label}" in df:
            rows.append(dict(label=label,
                             **spearman_ci(df[f"rna_{label}"], df[f"img_{label}"], B, seed,
                                           groups=df["tss"] if "tss" in df else None, predictive=True)))
    return pd.DataFrame(rows)


def _design(df, terms):
    """Numeric design matrix: one-hot with a missing level, or value plus missing indicator."""
    blocks = []
    for term in terms:
        column = df[term]
        if pd.api.types.is_numeric_dtype(column):
            blocks.append(column.fillna(column.mean()).to_numpy(float))
            if column.isna().any():
                blocks.append(column.isna().to_numpy(float))
        else:
            blocks.append(pd.get_dummies(column.fillna("missing"), dtype=float).to_numpy())
    return np.column_stack([np.ones(len(df))] + blocks)


def h1_baselines(df, label=C.PRIMARY_LABEL, B=1000, seed=0, splits=None):
    """Clinical and site predictors of the RNA label, on the same patient folds as the image."""
    from cv import patient_cv_splits
    from sklearn.compose import ColumnTransformer
    from sklearn.preprocessing import OneHotEncoder, StandardScaler, SplineTransformer
    from sklearn.linear_model import Ridge
    from sklearn.pipeline import make_pipeline
    y = df[f"rna_{label}"].to_numpy(float)
    if splits is None:
        splits = patient_cv_splits(df.index.to_numpy(), C.N_FOLDS, C.N_REPEATS,
                                   seed, groups=df.tss.to_numpy())
    rows = []
    for name, terms in BASELINES.items():
        if "slide_purity" in terms and not exact_slide_purity_available(df):
            rows.append(dict(baseline=name, status="unavailable: exact-slide purity not validated", n=0))
            continue
        if not set(terms) <= set(df):
            rows.append(dict(baseline=name, status="unavailable: missing input", n=0))
            continue
        usable = df[terms].notna().all(axis=1).to_numpy() & np.isfinite(y)
        total = np.zeros(len(y))
        count = np.zeros(len(y))
        for train, test in splits:
            train, test = train[usable[train]], test[usable[test]]
            if not len(test):
                continue
            if len(train) < 5:
                raise ValueError(f"Insufficient complete-case training for {name}")
            numeric = [term for term in terms if pd.api.types.is_numeric_dtype(df[term])]
            categorical = [term for term in terms if term not in numeric]
            transforms = []
            if numeric:
                if name == "purity (ABSOLUTE spline sensitivity)":
                    transforms.append(("purity_spline", SplineTransformer(n_knots=4, degree=3, include_bias=False), numeric))
                else:
                    transforms.append(("numeric", StandardScaler(), numeric))
            if categorical:
                transforms.append(("categorical", OneHotEncoder(handle_unknown="ignore", sparse_output=False), categorical))
            model = make_pipeline(ColumnTransformer(transforms), Ridge(alpha=1.0))
            model.fit(df.iloc[train][terms], y[train])
            total[test] += model.predict(df.iloc[test][terms])
            count[test] += 1
        keep = count > 0
        predicted = total[keep] / count[keep]
        row = dict(baseline=name, status="complete cases; train-fold transforms", **spearman_ci(
            y[keep], predicted, B, seed, groups=df.tss.to_numpy()[keep], predictive=True))
        if f"img_{label}" in df and keep.sum() >= 3:
            image = df[f"img_{label}"].to_numpy()[keep]
            row["image_spearman_same_cases"] = float(stats.spearmanr(y[keep], image).statistic)
            deltas = []
            for index in bootstrap_indices(int(keep.sum()), B, seed, df.tss.to_numpy()[keep]):
                deltas.append(stats.spearmanr(y[keep][index], image[index]).statistic
                              - stats.spearmanr(y[keep][index], predicted[index]).statistic)
            finite = np.asarray(deltas)[np.isfinite(deltas)]
            row["delta_rho_image_minus_baseline"] = row["image_spearman_same_cases"] - row["spearman"]
            row["delta_rho_ci_lo"], row["delta_rho_ci_hi"] = (np.percentile(finite,[2.5,97.5])
                                                                            if len(finite) else [np.nan,np.nan])
        rows.append(row)
    return pd.DataFrame(rows)


def _residual(y, X):
    return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]


def h1_beyond_covariates(df, label=C.PRIMARY_LABEL, B=1000, seed=0):
    """Image-to-RNA recovery after removing grade, stage, site and purity from both sides."""
    X = _design(df, BASELINES["grade + stage + site + purity"])
    return spearman_ci(_residual(df[f"rna_{label}"].to_numpy(float), X),
                       _residual(df[f"img_{label}"].to_numpy(float), X), B, seed)


def h1_within_site(df, label=C.PRIMARY_LABEL):
    rows = []
    for site, group in df.groupby("tss_group"):
        rows.append(dict(site=site, n=len(group), spearman=float(stats.spearmanr(
            group[f"rna_{label}"], group[f"img_{label}"]).statistic)))
    return pd.DataFrame(rows)


def purity_checks(df, label=C.PRIMARY_LABEL, B=1000, seed=0):
    """How much purity sits behind the label and the image prediction."""
    rows = [dict(check="RNA label ~ purity", **spearman_ci(df[PURITY], df[f"rna_{label}"], B, seed)),
            dict(check="image prediction ~ purity",
                 **spearman_ci(df[PURITY], df[f"img_{label}"], B, seed))]
    if "img_purity" in df:
        rows.append(dict(check="purity head ~ purity",
                         **spearman_ci(df[PURITY], df["img_purity"], B, seed)))
    return pd.DataFrame(rows)


# ------------------------- H2: prognostic beyond grade ----------------------
def fit_cox(*args, **kwargs):
    """A nonconverged fit must never become an apparently valid HR or LR p value."""
    from lifelines import CoxPHFitter
    from lifelines.exceptions import ConvergenceWarning
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        return CoxPHFitter().fit(*args, **kwargs)


def exact_slide_purity_available(df):
    fields = {"slide_purity", "slide_purity_file_id", "slide_purity_review_status",
              "slide_purity_method", "slide_purity_validation_evidence"}
    if not fields <= set(df):
        return False
    present = df.slide_purity.notna()
    if not present.any():
        return False
    d = df.loc[present]
    if (not d.slide_purity.between(0,1).all()
            or not d.slide_purity_review_status.eq("validated").all()
            or d[["slide_purity_method","slide_purity_validation_evidence"]].isna().any().any()):
        raise ValueError("Slide purity values need validated review metadata and [0,1] range")
    manifest = pd.read_csv(C.MANIFEST_CSV).set_index("patient")
    if not d.slide_purity_file_id.eq(manifest.loc[d.index,"file_id"]).all():
        raise ValueError("Slide purity refers to a different WSI UUID")
    return True


def h2_beat_grade(df, image_label=C.PRIMARY_LABEL, covariates=C.SURV_COVARIATES,
                  B=C.BOOTSTRAP, seed=0, prefix="img_"):
    """Nested complete-case model: does the score add to the supplied covariates?

    One unpenalised Cox estimator for the test and the bootstrap. Two-sided LR test.
    prefix="rna_" fits the same model with the RNA label, which sets the ceiling.
    """
    from lifelines import CoxPHFitter
    from lifelines.utils import concordance_index
    from lifelines.statistics import proportional_hazard_test

    score = f"{prefix}{image_label}"
    if len(set(covariates)) != len(covariates) or score in covariates:
        raise ValueError("Nested test must add a score that is absent from the reduced model")
    d = df[df["os_time"] > 0].dropna(subset=["os_time", "os_event", score] + covariates).copy()
    d["image_pt"] = _z(d[score])
    for column in covariates:
        if d[column].nunique() > 2:
            d[column] = _z(d[column])
    base_cols = covariates + ["os_time", "os_event"]
    full_cols = covariates + ["image_pt", "os_time", "os_event"]

    base = fit_cox(d[base_cols], "os_time", "os_event")
    full = fit_cox(d[full_cols], "os_time", "os_event")
    lr = 2 * (full.log_likelihood_ - base.log_likelihood_)
    if lr < -1e-6:
        raise ValueError("Nested Cox likelihood decreased; the fit is numerically invalid")
    lr = max(0., lr)
    try:
        ph = proportional_hazard_test(full, d[full_cols], time_transform="rank")
        ph_p = float(ph.summary.loc["image_pt", "p"])
    except Exception:
        ph_p = np.nan

    rng = np.random.default_rng(seed)
    n = len(d)
    gains = []
    for _ in range(B):
        sample = rng.integers(0, n, n)
        oob = np.setdiff1d(np.arange(n), np.unique(sample))
        if len(oob) < 15 or d.iloc[oob]["os_event"].sum() < 3:
            continue
        train, held_out = d.iloc[sample], d.iloc[oob]
        try:
            b = fit_cox(train[base_cols], "os_time", "os_event")
            f = fit_cox(train[full_cols], "os_time", "os_event")
            if f.log_likelihood_ < b.log_likelihood_ - 1e-6:
                continue
        except Exception:
            continue
        gains.append(
            concordance_index(held_out["os_time"], -f.predict_partial_hazard(held_out),
                              held_out["os_event"])
            - concordance_index(held_out["os_time"], -b.predict_partial_hazard(held_out),
                                held_out["os_event"]))
    gains = np.array(gains)
    interval = full.confidence_intervals_.loc["image_pt"]
    return dict(n=n, events=int(d["os_event"].sum()),
                image_HR=float(np.exp(full.params_["image_pt"])),
                image_HR_ci=tuple(float(np.exp(v).round(3)) for v in interval),
                lr_stat=float(lr), lr_p=float(stats.chi2.sf(lr, 1)), ph_p=ph_p,
                c_base=float(base.concordance_index_), c_full=float(full.concordance_index_),
                ph_all=ph.summary["p"].to_dict() if 'ph' in locals() else {},
                bootstrap_successes=len(gains), bootstrap_requested=B,
                dC_oob_mean=float(gains.mean()) if len(gains) else np.nan,
                dC_oob_ci=(tuple(float(v) for v in np.percentile(gains, [2.5, 97.5]).round(4))
                           if len(gains) else (np.nan, np.nan)))


def h2_sensitivities(df, score):
    """Named exploratory sensitivities; later additions are recorded in analysis_decisions.json."""
    from lifelines import CoxPHFitter
    base = ["age", "sex_male"]
    grade_stage = base + ["grade_high", "stage_high"]
    specs = [("original-plan clinical baseline", grade_stage, [], None),
             ("+ ABSOLUTE purity", grade_stage + [PURITY], [], None),
             ("4-level grade and stage", base, ["grade4", "stage4"], None),
             ("stratified by site", grade_stage, [], "tss_group"),
             ("stratified by stage", base + ["grade_high"], [], "stage_high"),
             ("stage-stratified + ABSOLUTE", base + ["grade_high", PURITY], [], "stage_high"),
             ("nonlinear ABSOLUTE", grade_stage + [PURITY], [], None)]
    rows = []
    for name, numeric, categorical, strata in specs:
        needed = ["os_time", "os_event", score] + numeric + categorical + ([strata] if strata else [])
        d = df[df["os_time"] > 0].dropna(subset=needed)
        X = d[numeric + ["os_time", "os_event"]].copy()
        for column in numeric:
            if X[column].nunique() > 2:
                X[column] = _z(X[column])
        if categorical:
            X = X.join(pd.get_dummies(d[categorical], drop_first=True, dtype=float))
        if name == "nonlinear ABSOLUTE":
            from sklearn.preprocessing import SplineTransformer
            basis = SplineTransformer(n_knots=4, degree=3, include_bias=False).fit_transform(d[[PURITY]])
            # Same spline function space, orthonormal coordinates for stable Newton steps.
            u, singular, _ = np.linalg.svd(basis-basis.mean(0), full_matrices=False)
            basis = u[:,singular > singular.max()*1e-10]
            X = X.drop(columns=[PURITY])
            for i in range(basis.shape[1]):
                X[f"purity_spline_{i}"] = basis[:,i]
        terms = {} if strata is None else {"strata": [strata]}
        if strata:
            X[strata] = d[strata]
        try:
            fit_base = fit_cox(X, "os_time", "os_event", **terms)
            X["score"] = _z(d[score])
            fit_full = fit_cox(X, "os_time", "os_event", **terms)
            lr = 2 * (fit_full.log_likelihood_ - fit_base.log_likelihood_)
            if lr < -1e-6:
                raise ValueError("Invalid nested Cox likelihood in sensitivity model")
            lr = max(0.,lr)
            low, high = np.exp(fit_full.confidence_intervals_.loc["score"])
            rows.append(dict(model=name, status="converged", n=len(d), events=int(d["os_event"].sum()),
                             HR_per_SD=float(np.exp(fit_full.params_["score"])), ci_lo=float(low),
                             ci_hi=float(high), LR_p=float(stats.chi2.sf(lr, 1))))
        except (ValueError, np.linalg.LinAlgError) as exc:
            rows.append(dict(model=name, status="unavailable: numerical fit failure", n=len(d),
                             events=int(d["os_event"].sum()), fit_error=str(exc)))
        except Exception as exc:
            from lifelines.exceptions import ConvergenceWarning, ConvergenceError
            if not isinstance(exc, (ConvergenceWarning, ConvergenceError)):
                raise
            rows.append(dict(model=name, status="unavailable: Cox did not converge", n=len(d),
                             events=int(d["os_event"].sum()), fit_error=str(exc)))
    return pd.DataFrame(rows)


# --------------------- H3: coupling reproduction + disagreement -------------
def h3_coupling(df, anchor=C.PRIMARY_LABEL, partners=("fatty_acid_oxidation",
                                                      "myeloid_inflammation", "emt"), B=1000):
    rows = []
    for partner in partners:
        rna_r = stats.pearsonr(df[f"rna_{anchor}"], df[f"rna_{partner}"])[0]
        img_r = stats.pearsonr(df[f"img_{anchor}"], df[f"img_{partner}"])[0]
        row = dict(pair=f"{anchor}~{partner}", rna_r=rna_r, img_r=img_r,
                   sign_preserved=bool(np.sign(rna_r) == np.sign(img_r)))
        a, b = df[f"rna_{anchor}"].to_numpy(), df[f"rna_{partner}"].to_numpy()
        x, y = df[f"img_{anchor}"].to_numpy(), df[f"img_{partner}"].to_numpy()
        boot = []
        for index in bootstrap_indices(len(df), B, 0, df.tss if "tss" in df else None):
            boot.append((stats.pearsonr(a[index],b[index]).statistic,
                         stats.pearsonr(x[index],y[index]).statistic))
        boot = np.asarray(boot)
        if len(boot):
            row["rna_ci_lo"], row["rna_ci_hi"] = np.percentile(boot[:,0],[2.5,97.5])
            row["img_ci_lo"], row["img_ci_hi"] = np.percentile(boot[:,1],[2.5,97.5])
            row["difference_ci_lo"], row["difference_ci_hi"] = np.percentile(boot[:,1]-boot[:,0],[2.5,97.5])
        if "grade_high" in df:   # grade alone could produce a coupling between two predictions
            d = df.dropna(subset=["grade_high"])
            X = np.column_stack([np.ones(len(d)), d["grade_high"].to_numpy(float)])
            row["img_r_given_grade"] = stats.pearsonr(
                _residual(d[f"img_{anchor}"].to_numpy(float), X),
                _residual(d[f"img_{partner}"].to_numpy(float), X))[0]
        rows.append(row)
    disagreement = {}
    residual = _z(df[f"img_{anchor}"]) - _z(df[f"rna_{anchor}"])
    for covariate in ["grade_high", "stage_high"]:
        if covariate in df:
            disagreement[f"|resid|~{covariate}"] = float(
                stats.spearmanr(np.abs(residual), df[covariate], nan_policy="omit").statistic)
    return {"coupling": pd.DataFrame(rows), "disagreement": disagreement}


# ------------------------------- the report ---------------------------------
def table(frame):
    return frame.to_markdown(index=False, floatfmt=".4g")


def null_section(save=False):
    label = C.PRIMARY_LABEL
    rows = []
    for path in sorted(C.RUNS_DIR.glob("oof_abmil_perm*.csv")):
        df = pd.read_csv(path, index_col=0)
        rows.append(dict(file=path.name,
                         **spearman_ci(df[f"rna_{label}"], df[f"img_{label}"], B=1000,
                                       groups=df.tss if "tss" in df else None)))
    if not rows:
        return ["## Permuted-label null", "No permuted-label run found."]
    frame = pd.DataFrame(rows)
    if save:
        frame.to_csv(C.RUNS_DIR / "permuted_diagnostics.csv",index=False)
    return ["## Permuted-label diagnostic (primary head)", table(frame),
            "One permutation seed is a diagnostic; it does not estimate an empirical null distribution or a permutation p value."]


def qc_section():
    path = C.EMB_DIR / "embedding_log.tsv"
    if not path.exists():
        return []
    log = pd.read_csv(path, sep="\t")
    status = log["status"].astype(str).str.split(":").str[0].value_counts().to_dict()
    return ["## Embedding QC", f"- slide status counts: {status}",
            f"- tiles per slide: median {log['n_tiles'].median():.0f}, "
            f"minimum {log['n_tiles'].min():.0f}", ""]


def real_section(df, ridge, multi, splits=None, B=C.BOOTSTRAP, artifacts=None):
    artifacts = {} if artifacts is None else artifacts
    label = C.PRIMARY_LABEL
    recovery = h1_recovery(df)
    primary = recovery.loc[recovery.label.eq(label)].iloc[0]
    passed = bool(np.isfinite(primary.ci_lo) and primary.ci_lo > 0)
    artifacts["h1_recovery"] = recovery
    baselines = h1_baselines(df, splits=splits)
    artifacts["h1_baselines"] = baselines
    lines = ["## H1: RNA label recovery", table(recovery), "",
             "Intervals resample whole TSS sites, conditional on the saved OOF predictions; "
             "they do not refit the imaging models.", "",
             f"H1 gate (lower 95% site-cluster CI > 0): {'PASS' if passed else 'FAIL'}.", "",
             "### Same-fold baselines", table(baselines), ""]
    if ridge is not None:
        artifacts["ridge_recovery"] = h1_recovery(ridge)
        lines += ["### Mean-pool ridge comparator", table(artifacts["ridge_recovery"]), ""]
    if not passed:
        lines += ["## H2/H3", "Not evaluated: the H1 gate failed. This does not establish absence "
                  "of a biological tissue phenotype."]
        return lines
    lines += ["## H2 primary status", "The requested purity-controlled primary test requires "
              "purity of the exact diagnostic slide. Aran H&E estimates are sample-level "
              "sensitivities and cannot fill that field.", ""]
    if exact_slide_purity_available(df):
        h2 = h2_beat_grade(df, covariates=C.SURV_COVARIATES + [PURITY, "slide_purity"], B=B)
        lines += ["### Purity-controlled primary", str(h2), ""]
    else:
        lines += ["Primary H2 unavailable: exact-slide purity has not been measured.", ""]
    rows = []
    for name, extra in [("ABSOLUTE", [PURITY]), ("CPE sensitivity", ["purity_cpe"]),
                        ("ABSOLUTE + Aran H&E sensitivity", [PURITY, "purity_aran_he"])]:
        if not set(extra) <= set(df):
            continue
        result = h2_beat_grade(df, covariates=C.SURV_COVARIATES + extra, B=B)
        rows.append(dict(model=name, **result))
    artifacts["h2_exploratory"] = pd.DataFrame(rows)
    artifacts["h2_sensitivities"] = h2_sensitivities(df, f"img_{label}")
    lines += ["### Exploratory H2: available purity covariates", table(pd.DataFrame(rows).drop(columns=["ph_all"])), "",
              "Nested Cox fits use identical complete cases and one unpenalized estimator. "
              "OOB delta C resamples the Cox layer with fixed OOF image scores, not the complete "
              "MIL pipeline. These retrospective internal analyses do not establish external "
              "prognostic validation.", "",
              "### PH sensitivities (descriptive)", table(artifacts["h2_sensitivities"].drop(columns=["fit_error"], errors="ignore")), "",
              "### Schoenfeld diagnostics", json.dumps({row["model"]:row["ph_all"] for row in rows}, indent=2), ""]
    if multi is not None:
        h3 = h3_coupling(multi)
        artifacts["h3_head_recovery"] = h1_recovery(multi)
        artifacts["h3_coupling"] = h3["coupling"]
        lines += ["## H3 (secondary)", table(artifacts["h3_head_recovery"]), table(h3["coupling"]), "",
                  "Correlation of model outputs does not establish cell-localized coupling."]
    else:
        lines += ["## H3", "Not run: six-head OOF predictions are unavailable."]
    return lines


def read_optional(name):
    path = C.RUNS_DIR / name
    if not path.exists():
        return None
    metadata = json.loads(path.with_suffix(".json").read_text())
    if metadata["permute"] is not None:
        raise ValueError("Real-label evaluation cannot use a permuted prediction file")
    expected = {"label_sha256": verify_labels(C.LABELS_CSV),
                "manifest_sha256": file_sha256(C.MANIFEST_CSV),
                "covariates_sha256": file_sha256(C.COVARIATES_CSV),
                "cv_sha256": file_sha256(C.RUNS_DIR / "cv_assignments.csv")}
    if any(metadata[key] != value for key, value in expected.items()):
        raise ValueError(f"Prediction inputs differ from current run inputs: {name}")
    frame = pd.read_csv(path, index_col=0)
    labels = pd.read_csv(C.LABELS_CSV, index_col=0)
    for label in C.LABELS:
        if f"rna_{label}" in frame and not np.allclose(frame[f"rna_{label}"], labels.loc[frame.index, label]):
            raise ValueError("Prediction file RNA targets differ from frozen labels")
    return frame


def rna_ceiling():
    """RNA-only survival model on the slide cohort. Uses no image data, so it needs no amendment."""
    labels = pd.read_csv(C.LABELS_CSV, index_col=0)
    df = labels.join(pd.read_csv(C.COVARIATES_CSV, index_col=0), how="inner")
    label = C.PRIMARY_LABEL
    df[f"rna_{label}"] = df[label]
    h2 = h2_beat_grade(df, prefix="rna_", B=0)
    purity = spearman_ci(df[PURITY], df[label])
    r_squared = df[[PURITY, label]].dropna().corr().iloc[0, 1] ** 2
    lines = ["# RNA ceiling for H2 (no image data)", "",
             f"- {label}: HR per SD {h2['image_HR']:.3f} {h2['image_HR_ci']}, "
             f"LR p={h2['lr_p']:.3g}, PH p={h2['ph_p']:.3g}, n={h2['n']}, events={h2['events']}",
             f"- C-index {h2['c_base']:.3f} to {h2['c_full']:.3f}",
             f"- label vs ABSOLUTE purity: Spearman {purity['spearman']:.3f} "
             f"[{purity['ci_lo']:.3f}, {purity['ci_hi']:.3f}], Pearson R2 {r_squared:.4f}, "
             f"n={purity['n']}", "",
             table(h2_sensitivities(df, f"rna_{label}"))]
    (C.STUDY / "rna_ceiling_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dry-run", action="store_true", help="permuted-label nulls only")
    parser.add_argument("--rna-ceiling", action="store_true", help="RNA-only survival model")
    parser.add_argument("--run-dir", type=Path)
    args = parser.parse_args()
    if args.run_dir:
        C.RUNS_DIR = args.run_dir
    if args.rna_ceiling:
        rna_ceiling()
        return
    C.RUNS_DIR.mkdir(parents=True, exist_ok=True)

    lines = ["# H&E morphology study: results", ""] + qc_section() + null_section(save=not args.dry_run) + [""]
    if args.dry_run:
        print("\n".join(lines))
        return
    spec_path = C.RUNS_DIR / "analysis_spec.json"
    if not spec_path.exists():
        raise SystemExit("Missing dated analysis_spec.json; record retrospective choices before fitting.")
    spec = json.loads(spec_path.read_text())
    verify_labels(C.LABELS_CSV)
    if spec["cv_sha256"] != file_sha256(C.RUNS_DIR / "cv_assignments.csv"):
        raise ValueError("Saved CV assignments changed")
    if spec["covariates_sha256"] != file_sha256(C.COVARIATES_CSV):
        raise ValueError("Analysis covariates changed")
    lines += ["Analysis status: " + spec["status"] + ".", ""]
    primary = read_optional("oof_abmil.csv")
    if primary is None:
        raise SystemExit("oof_abmil.csv not found. Run train_mil.py --model abmil first.")
    cov = pd.read_csv(C.COVARIATES_CSV, index_col=0)
    def enrich(frame):
        if frame is None:
            return None
        if not frame.index.is_unique or set(frame.index) != set(cov.index):
            raise ValueError("Prediction/covariate cohort mismatch")
        return frame.join(cov.drop(columns=[c for c in cov if c in frame]), validate="one_to_one")
    primary = enrich(primary)
    assignments = pd.read_csv(C.RUNS_DIR / "cv_assignments.csv", dtype={"tss": str})
    splits = splits_from_assignments(primary.index.to_numpy(), assignments)
    artifacts = {}
    lines += real_section(primary, enrich(read_optional("oof_ridge.csv")),
                          enrich(read_optional("oof_abmil-multi.csv")), splits=splits, artifacts=artifacts)
    for name, frame in artifacts.items():
        frame.drop(columns=["ph_all"], errors="ignore").to_csv(C.RUNS_DIR / f"{name}.csv", index=False)
        atomic_text(C.RUNS_DIR / f"{name}.json", frame.to_json(orient="records", indent=2) + "\n")
    atomic_text(C.RUNS_DIR / "results_report.md", "\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
