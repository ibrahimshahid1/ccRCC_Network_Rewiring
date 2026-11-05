"""Reproducible RNA/purity associations and matched-cohort Cox sensitivities."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import KFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import SplineTransformer

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "hne_pipeline"))
import evaluate as E
import config as C
import modules as M
from purity import build_table
from contracts import verify_labels, atomic_text


def association(frame, purity, label=C.PRIMARY_LABEL, B=1000):
    d = frame[[purity, label]].dropna()
    x, y = d[[purity]].to_numpy(), d[label].to_numpy()
    pearson = float(stats.pearsonr(x[:, 0], y).statistic)
    cv = list(KFold(5, shuffle=True, random_state=0).split(d))
    linear_oof = cross_val_predict(LinearRegression(), x, y, cv=cv)
    spline = make_pipeline(SplineTransformer(n_knots=4, degree=3, include_bias=False), LinearRegression())
    spline_oof = cross_val_predict(spline, x, y, cv=cv)
    spline_fit = spline.fit(x,y)
    spline_r2 = float(spline_fit.score(x,y))
    boot, spline_boot = [], []
    for index in E.bootstrap_indices(len(d), B, 0, d.index.str[5:7]):
        boot.append(stats.pearsonr(x[index, 0], y[index]).statistic**2)
        spline_boot.append(spline.fit(x[index],y[index]).score(x[index],y[index]))
    reduced_terms = ["age", "grade_high", "stage_high"]
    complete = frame[reduced_terms + [label, purity]].dropna()
    reduced = LinearRegression().fit(complete[reduced_terms], complete[label])
    full = LinearRegression().fit(complete[reduced_terms + [purity]], complete[label])
    sse_reduced = ((complete[label] - reduced.predict(complete[reduced_terms]))**2).sum()
    sse_full = ((complete[label] - full.predict(complete[reduced_terms + [purity]]))**2).sum()
    return dict(purity=purity, n=len(d), pearson=pearson,
                spearman=float(stats.spearmanr(x[:,0], y).statistic), linear_r2=pearson**2,
                linear_r2_ci_lo=float(np.percentile(boot,2.5)), linear_r2_ci_hi=float(np.percentile(boot,97.5)),
                spline_r2=spline_r2, spline_r2_ci_lo=float(np.percentile(spline_boot,2.5)),
                spline_r2_ci_hi=float(np.percentile(spline_boot,97.5)),
                linear_cv_r2=float(1-((y-linear_oof)**2).sum()/((y-y.mean())**2).sum()),
                spline_cv_r2=float(1-((y-spline_oof)**2).sum()/((y-y.mean())**2).sum()),
                partial_r2=float((sse_reduced-sse_full)/sse_reduced), partial_n=len(complete))


def run(output, B=300):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    verify_labels(C.LABELS_CSV)
    labels = pd.read_csv(C.LABELS_CSV, index_col=0)
    purity = build_table(C.STUDY / "inputs_v2")
    frame = labels.join(purity, validate="one_to_one")
    agreement = frame[["purity_absolute","purity_cpe"]].dropna()
    difference = agreement.purity_cpe-agreement.purity_absolute
    pd.DataFrame([dict(n=len(agreement),pearson=agreement.corr().iloc[0,1],
        spearman=stats.spearmanr(agreement.iloc[:,0],agreement.iloc[:,1]).statistic,
        mean_cpe_minus_absolute=difference.mean(),mean_absolute_difference=difference.abs().mean())]).to_csv(
            output / "purity_agreement.csv",index=False)
    expr = M.build_tcga_cache()
    frame["pt_full"] = M.module_score(expr, M.PT_DIFFERENTIATION_FULL).reindex(frame.index)
    frame[f"rna_{C.PRIMARY_LABEL}"] = frame[C.PRIMARY_LABEL]
    frame["rna_pt_full"] = frame.pt_full
    associations = pd.DataFrame([association(frame, p) for p in
        ["purity_absolute", "purity_cpe", "purity_absolute_strict_vial"]])
    associations.to_csv(output / "rna_purity_associations.csv", index=False)
    rows = []
    for name, purity_term, label in [
        ("no-FBP1 PT + ABSOLUTE (primary RNA analysis)", "purity_absolute", C.PRIMARY_LABEL),
        ("no-FBP1 PT + CPE sensitivity", "purity_cpe", C.PRIMARY_LABEL),
        ("no-FBP1 PT + strict-vial ABSOLUTE sensitivity", "purity_absolute_strict_vial", C.PRIMARY_LABEL),
        ("full PT + ABSOLUTE sensitivity", "purity_absolute", "pt_full")]:
        result = E.h2_beat_grade(frame, image_label=label, prefix="rna_",
                                 covariates=C.SURV_COVARIATES + [purity_term], B=B)
        rows.append(dict(model=name, **result))
    survival = pd.DataFrame(rows)
    atomic_text(output / "rna_survival_results.json", json.dumps(rows, indent=2) + "\n")
    survival.drop(columns=["ph_all"]).to_csv(output / "rna_survival_results.csv", index=False)
    correlation = float(frame[[C.PRIMARY_LABEL,"pt_full"]].corr().iloc[0,1])
    report = ["# RNA purity and survival analysis", "",
        "Primary PT target: frozen no-FBP1 differentiation score. Clinical grade is TCGA "
        "Fuhrman G1/G2 versus G3/G4. ABSOLUTE is the primary published DNA estimate; CPE is "
        "an expression-containing sensitivity. Missing purity is excluded, never substituted.", "",
        "## How much PT variation is associated with published purity?", E.table(associations), "",
        "Linear R2 intervals resample whole TSS sites. CV R2 uses five patient folds with "
        "training-fold spline knots. Partial R2 adds purity to age, Fuhrman grade and stage "
        "on identical complete cases. Negative CV R2 means worse squared error than the "
        "pooled outcome mean; these are associations, not causal fractions.", "",
        f"Full and no-FBP1 PT Pearson r = {correlation:.6f}; they remain distinct endpoints.", "",
        "## Matched-cohort Cox models", E.table(survival.drop(columns=["ph_all"])), "",
        "Reduced/full models share exactly the same patients and events. All fits use "
        "unpenalized Cox. OOB delta C is descriptive and conditional on the RNA score.", "",
        "## Proportional hazards diagnostics", json.dumps({r['model']:r['ph_all'] for r in rows}, indent=2), "",
        "Stage-stratified sensitivities are reported separately in survival_full_report.md. "
        "A small purity association does not establish that PT is tumor-intrinsic or quantify "
        "benign kidney contamination. ABSOLUTE legacy calls that lack vial barcodes remain "
        "explicitly flagged; the strict-vial analysis excludes them. Exact-slide purity and "
        "validated donor-aware benign-PT deconvolution remain unavailable."]
    atomic_text(output / "rna_purity_report.md", "\n".join(report) + "\n")
    print(associations.to_string(index=False))
    print(survival[["model","n","events","image_HR","lr_p"]].to_string(index=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bootstrap", type=int, default=300)
    args = parser.parse_args()
    run(args.output, args.bootstrap)


if __name__ == "__main__":
    main()
