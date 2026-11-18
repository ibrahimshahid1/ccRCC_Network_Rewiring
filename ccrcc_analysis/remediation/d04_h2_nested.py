"""D04: nested H2 with RNA PT in the model; grade-only and purity-only image predictors from the same site folds;
delta C with intervals as the primary effect size; competing-explanation baselines on identical patients.
    OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d04_h2_nested.py
"""
from __future__ import annotations

import json
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, XPS, outdir, upsert_claims, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from lifelines.statistics import proportional_hazard_test  # noqa: E402
from lifelines.utils import concordance_index  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.compose import ColumnTransformer  # noqa: E402
from sklearn.linear_model import LinearRegression, Ridge  # noqa: E402
from sklearn.pipeline import make_pipeline  # noqa: E402
from sklearn.preprocessing import OneHotEncoder, SplineTransformer, StandardScaler  # noqa: E402

import fast_ridge as FR  # noqa: E402
from cv import splits_from_assignments  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
OUT = outdir("d04_h2_nested")
SCRIPT = Path(__file__)
COV = ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"]
B = 500
GRADE = {"G1": 1.0, "G2": 2.0, "G3": 3.0, "G4": 4.0}
STAGE = {"Stage I": 1.0, "Stage II": 2.0, "Stage III": 3.0, "Stage IV": 4.0}
LABEL_MODELS = {
    "M0 clinical+ABSOLUTE": [],
    "M1 +RNA PT": ["rna_pt"],
    "M2 +image PT": ["img_pt"],
    "M3 +RNA PT +image PT": ["rna_pt", "img_pt"],
    "M4 +image grade": ["img_grade"],
    "M5 +image purity": ["img_purity"],
    "M6 +image grade +image purity": ["img_grade", "img_purity"],
    "M7 +image grade +image purity +image PT": ["img_grade", "img_purity", "img_pt"],
    "M8 +RNA PT +image grade +image purity": ["rna_pt", "img_grade", "img_purity"],
    "M9 +RNA PT +image grade +image purity +image PT": ["rna_pt", "img_grade", "img_purity", "img_pt"],
    "M10 +ridge image PT": ["ridge_pt"],
    "M11 +RNA PT +ridge image PT": ["rna_pt", "ridge_pt"],
}
CONTRASTS = [("image PT beyond clinical+ABSOLUTE (saved H2 contrast)", "M2 +image PT", "M0 clinical+ABSOLUTE"),
             ("RNA PT beyond clinical+ABSOLUTE", "M1 +RNA PT", "M0 clinical+ABSOLUTE"),
             ("image PT beyond RNA PT (primary H2 contrast)", "M3 +RNA PT +image PT", "M1 +RNA PT"),
             ("RNA PT beyond image PT", "M3 +RNA PT +image PT", "M2 +image PT"),
             ("image grade beyond clinical+ABSOLUTE", "M4 +image grade", "M0 clinical+ABSOLUTE"),
             ("image purity beyond clinical+ABSOLUTE", "M5 +image purity", "M0 clinical+ABSOLUTE"),
             ("image grade and purity beyond clinical+ABSOLUTE", "M6 +image grade +image purity", "M0 clinical+ABSOLUTE"),
             ("image PT beyond image grade and purity", "M7 +image grade +image purity +image PT", "M6 +image grade +image purity"),
             ("image PT beyond RNA PT, image grade, image purity", "M9 +RNA PT +image grade +image purity +image PT", "M8 +RNA PT +image grade +image purity"),
             ("ridge image PT beyond clinical+ABSOLUTE", "M10 +ridge image PT", "M0 clinical+ABSOLUTE"),
             ("ridge image PT beyond RNA PT", "M11 +RNA PT +ridge image PT", "M1 +RNA PT")]


def z(x):
    x = np.asarray(x, float)
    return (x - np.nanmean(x)) / np.nanstd(x)


def fit(d, terms):
    return CoxPHFitter().fit(d[COV + terms + ["os_time", "os_event"]], "os_time", "os_event")


def ridge_predictors(table, X, splits, groups):
    out = pd.DataFrame(index=table.index)
    out["img_grade"] = FR.ridge_oof_masked(X, table.grade4.map(GRADE), splits, groups)
    out["img_stage"] = FR.ridge_oof_masked(X, table.stage4.map(STAGE), splits, groups)
    out["img_purity_ridge"] = FR.ridge_oof_masked(X, table.purity_absolute, splits, groups)
    out["ridge_pt"] = FR.ridge_oof_masked(X, table.rna_pt, splits, groups)
    return out


def nested_stack(X, y, baseline, splits, groups):
    """Image plus baseline predictions: the second stage is fit on inner out-of-fold image scores within training only."""
    total, count = np.zeros(len(y)), np.zeros(len(y))
    for train, test in splits:
        outer = FR.OuterFold(X, train, test, groups)
        _, image_test = outer.predict(y[:, None])
        inner_scores = np.zeros(len(train))
        position = {patient: i for i, patient in enumerate(train)}
        alpha = outer.choose_alpha(y[:, None])
        for partition in outer.inner:
            pred = partition.predict(y[:, None], alpha)
            inner_scores[[position[p] for p in partition.test]] = pred[:, 0]
        stage2 = LinearRegression().fit(np.column_stack([inner_scores, baseline[train]]), y[train])
        total[test] += stage2.predict(np.column_stack([image_test[:, 0], baseline[test]]))
        count[test] += 1
    return total / count


def fold_baseline(frame, y, splits, numeric, categorical, spline=False):
    total, count = np.zeros(len(y)), np.zeros(len(y))
    for train, test in splits:
        steps = []
        if numeric:
            steps.append(("num", SplineTransformer(n_knots=4, degree=3, include_bias=False) if spline else StandardScaler(), numeric))
        if categorical:
            steps.append(("cat", OneHotEncoder(handle_unknown="ignore", sparse_output=False), categorical))
        model = make_pipeline(ColumnTransformer(steps), Ridge(alpha=1.0))
        model.fit(frame.iloc[train][numeric + categorical], y[train])
        total[test] += model.predict(frame.iloc[test][numeric + categorical])
        count[test] += 1
    return total / count


def paired_delta(y, a, b, sites, seed=SEED, reps=2000):
    rng = np.random.default_rng(seed)
    unique = np.unique(sites)
    index = {s: np.flatnonzero(sites == s) for s in unique}
    deltas, values_a, values_b = [], [], []
    for _ in range(reps):
        i = np.concatenate([index[s] for s in rng.choice(unique, len(unique))])
        ra, rb = stats.spearmanr(y[i], a[i]).statistic, stats.spearmanr(y[i], b[i]).statistic
        deltas.append(ra - rb); values_a.append(ra); values_b.append(rb)
    return np.nanpercentile(deltas, [2.5, 97.5]), np.nanpercentile(values_a, [2.5, 97.5]), np.nanpercentile(values_b, [2.5, 97.5])


def main():
    cache = np.load(XPS / "input_audit" / "mean_embeddings.npz", allow_pickle=False)
    X = cache["X"].astype(np.float64)
    patients = cache["patients"].astype(str)
    oof = pd.read_csv(XPS / "oof_abmil.csv", index_col=0).loc[patients]
    ridge_saved = pd.read_csv(XPS / "oof_ridge.csv", index_col=0).loc[patients]
    table = oof.rename(columns={"img_pt_identity_no_fbp1": "img_pt", "rna_pt_identity_no_fbp1": "rna_pt"}).copy()
    groups = table.tss.to_numpy(str)
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
    splits = splits_from_assignments(patients, assignments)
    predictors = ridge_predictors(table, X, splits, groups)
    predictors.to_csv(OUT / "ridge_image_predictors_oof.csv")
    table = table.join(predictors.drop(columns=["img_purity_ridge"]))
    # The saved MIL purity head is the image purity predictor; the ridge version is a sensitivity.
    table["img_purity_ridge"] = predictors["img_purity_ridge"]

    # Nested Cox on identical complete cases.
    keep = table[COV + ["os_time", "os_event", "rna_pt", "img_pt", "img_grade", "img_purity"]].dropna()
    d = keep[keep.os_time > 0].copy()
    d = d.join(table[["ridge_pt", "img_stage", "img_purity_ridge"]])
    for column in ["rna_pt", "img_pt", "img_grade", "img_purity", "ridge_pt", "img_stage", "img_purity_ridge"]:
        d[column] = z(d[column])
    d["age_z"] = d.age
    d["age"] = z(d.age)
    d["purity_absolute"] = z(d.purity_absolute)
    rows, fits = [], {}
    for name, terms in LABEL_MODELS.items():
        model = fit(d, terms)
        fits[name] = model
        row = dict(model=name, n=len(d), events=int(d.os_event.sum()), c_in_sample=float(model.concordance_index_), log_lik=float(model.log_likelihood_))
        for term in terms:
            s = model.summary.loc[term]
            row[f"HR_{term}"] = float(np.exp(s["coef"]))
            row[f"lo_{term}"] = float(np.exp(s["coef lower 95%"]))
            row[f"hi_{term}"] = float(np.exp(s["coef upper 95%"]))
            row[f"p_{term}"] = float(s["p"])
        try:
            ph = proportional_hazard_test(model, d[COV + terms + ["os_time", "os_event"]], time_transform="rank").summary["p"]
            row["ph_min_p"] = float(ph.min())
            row["ph_min_term"] = str(ph.idxmin())
        except Exception:
            pass
        rows.append(row)
    models = pd.DataFrame(rows)
    models.to_csv(OUT / "nested_cox_models.csv", index=False)

    # Likelihood-ratio tests, conditional on fixed OOF scores.
    lr_rows = []
    for label, full, reduced in CONTRASTS:
        stat = 2 * (fits[full].log_likelihood_ - fits[reduced].log_likelihood_)
        df = len(fits[full].params_) - len(fits[reduced].params_)
        lr_rows.append(dict(contrast=label, lr=float(stat), df=df, p_conditional=float(stats.chi2.sf(max(stat, 0), df))))

    # Paired out-of-bag delta C on the same resamples for every contrast.
    rng = np.random.default_rng(SEED)
    n = len(d)
    deltas = {label: [] for label, _, _ in CONTRASTS}
    held = 0
    for _ in range(B):
        sample = rng.integers(0, n, n)
        oob = np.setdiff1d(np.arange(n), np.unique(sample))
        train, test = d.iloc[sample], d.iloc[oob]
        if test.os_event.sum() < 3:
            continue
        held += 1
        c = {}
        for name, terms in LABEL_MODELS.items():
            try:
                model = fit(train, terms)
                c[name] = concordance_index(test.os_time, -model.predict_partial_hazard(test), test.os_event)
            except Exception:
                c[name] = np.nan
        for label, full, reduced in CONTRASTS:
            deltas[label].append(c[full] - c[reduced])
    delta_rows = []
    for label, full, reduced in CONTRASTS:
        values = np.asarray(deltas[label], float)
        values = values[np.isfinite(values)]
        delta_rows.append(dict(contrast=label, full=full, reduced=reduced, n=n, events=int(d.os_event.sum()), resamples=len(values), delta_c_oob_mean=float(values.mean()),
                               ci_lo=float(np.percentile(values, 2.5)), ci_hi=float(np.percentile(values, 97.5)),
                               share_positive=float((values > 0).mean()),
                               in_sample_delta_c=float(fits[full].concordance_index_ - fits[reduced].concordance_index_)))
    delta = pd.DataFrame(delta_rows).merge(pd.DataFrame(lr_rows), on="contrast")
    delta.to_csv(OUT / "delta_c_contrasts.csv", index=False)

    # Sensitivities: stage strata (PH), original TSS strata instead of pooled "other", ridge purity head, spline purity.
    sens = []
    def stratified(frame, terms, strata, label):
        cols = [c for c in COV if c != strata] + terms + ["os_time", "os_event", strata]
        model = CoxPHFitter().fit(frame[cols], "os_time", "os_event", strata=[strata])
        for term in terms:
            s = model.summary.loc[term]
            sens.append(dict(model=label, term=term, n=len(frame), events=int(frame.os_event.sum()), HR=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"]))))
    stratified(d, ["rna_pt", "img_pt"], "stage_high", "stage stratified, both scores")
    stratified(d, ["img_pt"], "stage_high", "stage stratified, image only")
    stratified(d, ["rna_pt"], "stage_high", "stage stratified, RNA only")
    d_tss = d.join(table[["tss"]], rsuffix="_r").copy()
    d_tss["tss_stratum"] = table.loc[d_tss.index, "tss"]
    model = CoxPHFitter().fit(d_tss[COV + ["rna_pt", "img_pt", "os_time", "os_event", "tss_stratum"]], "os_time", "os_event", strata=["tss_stratum"])
    for term in ("rna_pt", "img_pt"):
        s = model.summary.loc[term]
        sens.append(dict(model="original TSS strata (D28), both scores", term=term, n=len(d_tss), events=int(d_tss.os_event.sum()), HR=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"]))))
    extended = fit(d, ["rna_pt", "img_grade", "img_stage", "img_purity_ridge", "img_pt"])
    for term in ("rna_pt", "img_pt", "img_grade", "img_stage", "img_purity_ridge"):
        s = extended.summary.loc[term]
        sens.append(dict(model="ridge purity and image stage added", term=term, n=len(d), events=int(d.os_event.sum()), HR=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"]))))
    pd.DataFrame(sens).to_csv(OUT / "h2_sensitivities.csv", index=False)

    # Competing explanations for image to PT recovery, identical patients, same site folds, paired site-cluster intervals.
    slide = pd.read_csv(OUT_ROOT / "d02b_slide_records" / "patient_slide_table.csv", index_col=0)
    composition_columns = [f"{loc}_{f}" for loc in ("top", "bottom") for f in ("percent_normal_cells", "percent_tumor_nuclei", "percent_stromal_cells", "percent_necrosis")]
    frame = table.join(slide[composition_columns + ["I_log", "f_cons"]], how="left")
    frame["grade_num"], frame["stage_num"] = frame.grade4.map(GRADE), frame.stage4.map(STAGE)
    complete_cols = ["age", "sex_male", "grade_num", "stage_num", "purity_absolute", "I_log"]
    frame["has_composition"] = frame[composition_columns].notna().sum(axis=1) >= 4
    usable = frame[complete_cols].notna().all(axis=1) & frame.has_composition
    position = np.flatnonzero(usable.to_numpy())
    sub = frame.iloc[position].copy()
    # Median imputation of a missing TOP or BOTTOM field happens inside training folds.
    sub_patients = sub.index.to_numpy()
    y = sub.rna_pt.to_numpy(float)
    sub_groups = sub.tss.to_numpy(str)
    sub_assign = assignments[assignments.patient.isin(sub_patients)]
    sub_splits = splits_from_assignments(sub_patients, sub_assign)
    for column in composition_columns:
        sub[column + "_missing"] = sub[column].isna().astype(float)
    filled = sub.copy()
    def composition_baseline(columns):
        total, count = np.zeros(len(y)), np.zeros(len(y))
        for train, test in sub_splits:
            medians = sub.iloc[train][columns].median()
            Xc = sub[columns].fillna(medians).to_numpy(float)
            miss = sub[[c + "_missing" for c in columns]].to_numpy(float)
            design = np.column_stack([Xc, miss])
            model = make_pipeline(StandardScaler(), Ridge(alpha=1.0)).fit(design[train], y[train])
            total[test] += model.predict(design[test])
            count[test] += 1
        return total / count
    preds = {}
    preds["site (held-out sites)"] = fold_baseline(sub, y, sub_splits, [], ["tss"])
    preds["clinical (age, sex, grade4, stage4)"] = fold_baseline(sub, y, sub_splits, ["age", "sex_male", "grade_num", "stage_num"], [])
    preds["ABSOLUTE linear"] = fold_baseline(sub, y, sub_splits, ["purity_absolute"], [])
    preds["ABSOLUTE spline"] = fold_baseline(sub, y, sub_splits, ["purity_absolute"], [], spline=True)
    preds["nephron index (RNA)"] = fold_baseline(sub, y, sub_splits, ["I_log"], [])
    preds["pathologist composition (TOP+BOTTOM)"] = composition_baseline(composition_columns)
    # Combined baseline: clinical, ABSOLUTE, composition, index.
    def combined():
        total, count = np.zeros(len(y)), np.zeros(len(y))
        base = ["age", "sex_male", "grade_num", "stage_num", "purity_absolute", "I_log"]
        for train, test in sub_splits:
            medians = sub.iloc[train][composition_columns].median()
            Xc = sub[composition_columns].fillna(medians).to_numpy(float)
            design = np.column_stack([sub[base].to_numpy(float), Xc, sub[[c + "_missing" for c in composition_columns]].to_numpy(float)])
            model = make_pipeline(StandardScaler(), Ridge(alpha=1.0)).fit(design[train], y[train])
            total[test] += model.predict(design[test])
            count[test] += 1
        return total / count, np.column_stack([sub[base].to_numpy(float), sub[composition_columns].fillna(sub[composition_columns].median()).to_numpy(float)])
    preds["clinical+ABSOLUTE+composition+index"], design_all = combined()
    preds["image MIL (saved OOF)"] = sub.img_pt.to_numpy(float)
    preds["image ridge"] = sub.ridge_pt.to_numpy(float)
    X_sub = X[position]
    preds["image ridge + clinical (nested stack)"] = nested_stack(X_sub, y, sub[["age", "sex_male", "grade_num", "stage_num"]].to_numpy(float), sub_splits, sub_groups)
    preds["image ridge + all baselines (nested stack)"] = nested_stack(X_sub, y, design_all, sub_splits, sub_groups)
    image = preds["image MIL (saved OOF)"]
    compete = []
    combined_base = preds["clinical+ABSOLUTE+composition+index"]
    for name, pred in preds.items():
        interval_delta, interval_a, interval_b = paired_delta(y, image, pred, sub_groups)
        rho = stats.spearmanr(y, pred).statistic if np.ptp(pred) > 0 else np.nan
        compete.append(dict(predictor=name, n=len(y), spearman=float(rho), ci_lo=float(interval_b[0]), ci_hi=float(interval_b[1]),
                            r2=float(1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum()),
                            delta_rho_image_mil_minus=float(stats.spearmanr(y, image).statistic - rho), delta_lo=float(interval_delta[0]), delta_hi=float(interval_delta[1])))
    competing = pd.DataFrame(compete)
    # Gain of image over the combined baseline when stacked, paired by site cluster.
    stack = preds["image ridge + all baselines (nested stack)"]
    interval_delta, _, _ = paired_delta(y, stack, combined_base, sub_groups)
    gain = dict(stack_rho=float(stats.spearmanr(y, stack).statistic), baseline_rho=float(stats.spearmanr(y, combined_base).statistic),
                delta=float(stats.spearmanr(y, stack).statistic - stats.spearmanr(y, combined_base).statistic), lo=float(interval_delta[0]), hi=float(interval_delta[1]), n=len(y))
    competing.to_csv(OUT / "competing_explanations_recovery.csv", index=False)
    # Partial Spearman of image with RNA PT after removing all baselines, in-sample residuals, site bootstrap.
    resid = lambda v: v - design_all_i @ np.linalg.lstsq(design_all_i, v, rcond=None)[0]
    design_all_i = np.column_stack([np.ones(len(y)), design_all])
    partial = float(stats.spearmanr(resid(y), resid(image)).statistic)
    rng_p = np.random.default_rng(SEED + 1)
    unique = np.unique(sub_groups)
    idx_map = {s: np.flatnonzero(sub_groups == s) for s in unique}
    vals = []
    for _ in range(1000):
        i = np.concatenate([idx_map[s] for s in rng_p.choice(unique, len(unique))])
        Di = design_all_i[i]
        ri = lambda v: v - Di @ np.linalg.lstsq(Di, v, rcond=None)[0]
        vals.append(stats.spearmanr(ri(y[i]), ri(image[i])).statistic)
    partial_ci = np.nanpercentile(vals, [2.5, 97.5])

    # Image to RNA-derived composition.
    index_rows = []
    for column in ("I_log", "f_cons"):
        target = frame[column].to_numpy(float)
        if column == "f_cons":
            target = np.log10(target + 1e-4)
        pred = FR.ridge_oof_masked(X, target, splits, groups)
        mask = np.isfinite(target)
        index_rows.append(dict(target=column, n=int(mask.sum()), spearman=float(stats.spearmanr(target[mask], pred[mask]).statistic)))
    pd.DataFrame(index_rows).to_csv(OUT / "image_predicts_nephron_index.csv", index=False)

    summary = dict(n=len(d), events=int(d.os_event.sum()), held_resamples=held, stack_gain=gain,
                   partial_spearman_after_all_baselines=dict(value=partial, ci_lo=float(partial_ci[0]), ci_hi=float(partial_ci[1]), n=len(y)))
    (OUT / "d04_summary.json").write_text(json.dumps(summary, indent=1))
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d04_h2_nested.py", SEED,
                 [XPS / "oof_abmil.csv", XPS / "oof_ridge.csv", XPS / "cv_assignments.csv", XPS / "input_audit" / "mean_embeddings.npz",
                  OUT_ROOT / "d02b_slide_records" / "patient_slide_table.csv"],
                 purpose="H2 with RNA PT in the model, image grade and purity predictors from the same site folds, delta C primary, competing baselines on identical patients.",
                 notes="All intervals are conditional on fixed OOF scores unless the MIL seed refit table says otherwise. The MIL image purity score is the saved auxiliary head (img_purity); grade and stage image scores are ridge on mean embeddings.")
    pd.set_option("display.width", 240, "display.max_columns", 40, "display.max_colwidth", 60)
    print(models[[c for c in models.columns if c.startswith("HR_") or c in ("model", "n", "events", "c_in_sample", "ph_min_p", "ph_min_term")]].round(3).to_string())
    print(delta[["contrast", "delta_c_oob_mean", "ci_lo", "ci_hi", "share_positive", "in_sample_delta_c", "lr", "df", "p_conditional"]].round(4).to_string())
    print(pd.DataFrame(sens).round(3).to_string())
    print(competing.round(3).to_string())
    print(json.dumps(summary, indent=1))
    print(pd.DataFrame(index_rows).round(3).to_string())


if __name__ == "__main__":
    main()
