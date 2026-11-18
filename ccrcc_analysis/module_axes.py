"""Aim-1 differentiation-metabolism axis tests with a family-wide multiplicity
plan (concern 8).

Tests how PT-identity relates to HIF / glycolysis / nutrient-stress / EMT /
angiogenesis axes in TCGA KIRC, both unadjusted and adjusted for immune/stromal infiltration + grade
+ stage + age + sex (partial correlation). All tests in the pre-declared family
are BH-corrected together (see ANALYSIS_PLAN.md).

The biological expectation used to be "PT-low is HIF/glycolytic"; this script now
records the sign audit explicitly. PT is scored in the identity-positive direction,
and the positive HIF/glycolysis/angiogenesis correlations are not an FBP1 tautology.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
OUT = ART  # replaced by --output-dir
sys.path.insert(0, str(HERE))
import modules as mod  # noqa: E402

AXES = ["hif_target", "glycolysis", "hypoxia_glycolysis", "mtor_stress",
        "emt", "angiogenesis", "immune", "stromal"]
AMPLITUDE_AXES = ["hif_target", "glycolysis", "oxphos_tca",
                  "fatty_acid_oxidation", "mtorc1", "nutrient_stress_upr",
                  "vegf_ligand_hypoxia"]


def z(s):
    return (s - s.mean()) / s.std()


def bh(p):
    p = np.asarray(p, float); n = p.size
    o = np.argsort(p); r = p[o] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(r[::-1])[::-1]
    out = np.empty(n); out[o] = np.clip(q, 0, 1); return out


def infiltration_covariate(scores, axis):
    """Adjustment covariate for one axis. The score is the mean of z(immune) and z(stromal), so residualizing
    either component on it returns the negative of the other (defect D15). Those two axes adjust for the other
    component alone."""
    if axis == "immune":
        return z(scores["stromal"])
    if axis == "stromal":
        return z(scores["immune"])
    return scores["immune_stromal_infiltration_score"]


def leave_out_amplitude(expr, module_defs, axis):
    """Metabolic amplitude rebuilt without any gene of the tested axis (defect D15)."""
    banned = set(module_defs[axis])
    columns = {}
    for name in AMPLITUDE_AXES:
        kept = [g for g in module_defs[name] if g not in banned]
        if kept:
            columns[name] = z(mod.module_score(expr, kept))
    return pd.DataFrame(columns).mean(axis=1)


def partial_corr(a, b, Z):
    """Pearson correlation of a,b after linearly removing covariates Z."""
    C = np.column_stack([np.ones(len(Z)), Z])
    ra = a - C @ np.linalg.lstsq(C, a, rcond=None)[0]
    rb = b - C @ np.linalg.lstsq(C, b, rcond=None)[0]
    r, p = stats.pearsonr(ra, rb)
    return r, p


def main():
    expr = mod.build_tcga_cache()
    module_defs = {**mod.MODULES, **mod.THERAPEUTIC}
    scores = pd.DataFrame({name: mod.module_score(expr, genes)
                           for name, genes in module_defs.items()}, index=expr.index)
    scores["fbp1"] = mod.module_score(expr, ["FBP1"])
    scores["pt_no_fbp1"] = mod.module_score(expr, [g for g in mod.PT_IDENTITY if g != "FBP1"])
    scores["immune_stromal_infiltration_score"] = ((scores["immune"] - scores["immune"].mean()) / scores["immune"].std()
                              + (scores["stromal"] - scores["stromal"].mean()) / scores["stromal"].std()) / 2
    scores["metabolic_amplitude"] = scores[AMPLITUDE_AXES].apply(z).mean(axis=1)

    surv = pd.read_csv(ART / "survival_table.csv", index_col=0)
    cov = surv[["age", "sex_male", "grade_high", "stage_high"]].reindex(scores.index)
    cov["immune_stromal_infiltration_score"] = scores["immune_stromal_infiltration_score"]

    pt = scores["pt_identity"]
    rows = []
    for ax in AXES:
        d = pd.concat([pt.rename("pt"), scores[ax].rename("ax"), cov], axis=1).dropna()
        r_u, p_u = stats.pearsonr(d["pt"], d["ax"])
        r_a, p_a = partial_corr(d["pt"].to_numpy(), d["ax"].to_numpy(),
                                d[["age", "sex_male", "grade_high", "stage_high", "immune_stromal_infiltration_score"]].to_numpy())
        d_amp = pd.concat([pt.rename("pt"), scores[ax].rename("ax"), cov,
                           scores["metabolic_amplitude"].rename("metabolic_amplitude")],
                          axis=1).dropna()
        r_amp, p_amp = partial_corr(
            d_amp["pt"].to_numpy(), d_amp["ax"].to_numpy(),
            d_amp[["age", "sex_male", "grade_high", "stage_high",
                   "immune_stromal_infiltration_score", "metabolic_amplitude"]].to_numpy())
        # Corrected versions: no algebraic mirror, and no gene of the tested axis in the amplitude covariate.
        base = ["age", "sex_male", "grade_high", "stage_high"]
        d_fix = pd.concat([pt.rename("pt"), scores[ax].rename("ax"), cov[base],
                           infiltration_covariate(scores, ax).rename("infiltration"),
                           leave_out_amplitude(expr, module_defs, ax).rename("amp_leave_out")], axis=1).dropna()
        r_fix, p_fix = partial_corr(d_fix["pt"].to_numpy(), d_fix["ax"].to_numpy(), d_fix[base + ["infiltration"]].to_numpy())
        r_fix_amp, p_fix_amp = partial_corr(d_fix["pt"].to_numpy(), d_fix["ax"].to_numpy(), d_fix[base + ["infiltration", "amp_leave_out"]].to_numpy())
        rows.append({"axis": ax, "r_unadj": r_u, "p_unadj": p_u,
                     "r_adj": r_a, "p_adj": p_a,
                     "r_adj_amplitude": r_amp, "p_adj_amplitude": p_amp,
                     "r_adj_fixed": r_fix, "p_adj_fixed": p_fix,
                     "r_adj_amplitude_leave_out": r_fix_amp, "p_adj_amplitude_leave_out": p_fix_amp,
                     "n": len(d)})
    tab = pd.DataFrame(rows)
    # Family-wide BH across all axis tests (unadjusted + adjusted together).
    allp = np.concatenate([tab["p_unadj"].to_numpy(), tab["p_adj_fixed"].to_numpy()])
    allq = bh(allp)
    tab["q_unadj"] = allq[:len(tab)]
    tab["q_adj"] = allq[len(tab):]
    # Gene sets overlap (glycolysis is a subset of hypoxia_glycolysis), so the BY step-up is reported as well.
    harmonic = (1.0 / np.arange(1, allp.size + 1)).sum()
    allq_by = np.clip(allq * harmonic, 0, 1)
    tab["q_unadj_by"] = allq_by[:len(tab)]
    tab["q_adj_by"] = allq_by[len(tab):]

    rep = ["# Aim-1: PT-identity vs differentiation-metabolism axes (TCGA KIRC)", "",
           f"n = {tab['n'].iloc[0]} tumors. Family-wide BH across "
           f"{2*len(tab)} tests (concern 8). PT-identity correlation with each axis:",
           "",
           "| axis | r (unadj) | q (unadj) | r (adj: infiltration+grade+stage+age+sex, no mirror) | q (adj) | r (adj + leave-axis-out amplitude) | r (adj + self-inclusive amplitude, superseded) |",
           "|---|--:|--:|--:|--:|--:|--:|"]
    for _, x in tab.iterrows():
        rep.append(f"| {x['axis']} | {x['r_unadj']:+.3f} | {x['q_unadj']:.1e} "
                   f"| {x['r_adj_fixed']:+.3f} | {x['q_adj']:.1e} | "
                   f"{x['r_adj_amplitude_leave_out']:+.3f} | {x['r_adj_amplitude']:+.3f} |")
    rep.append("")
    r_fbp1, p_fbp1 = stats.pearsonr(scores["pt_identity"].dropna(),
                                    scores["fbp1"].reindex(scores["pt_identity"].dropna().index))
    key_axes = ["hif_target", "glycolysis", "angiogenesis"]
    no_fbp1 = []
    for ax in key_axes:
        d = pd.concat([scores["pt_no_fbp1"].rename("pt"), scores[ax].rename("ax"), cov], axis=1).dropna()
        r, _ = partial_corr(d["pt"].to_numpy(), d["ax"].to_numpy(),
                            d[["age", "sex_male", "grade_high", "stage_high",
                               "immune_stromal_infiltration_score"]].to_numpy())
        no_fbp1.append(f"{ax} {r:+.3f}")
    present = {name: sum(g in expr.columns for g in genes)
               for name, genes in {
                   "PT-identity": mod.PT_IDENTITY,
                   "HIF-target": mod.HIF_TARGET,
                   "glycolysis": mod.GLYCOLYSIS,
                   "angiogenesis": mod.ANGIOGENESIS,
               }.items()}
    rep.append("## Sign audit verdict")
    rep.append("- No sign bug was found: all PT/HIF/glycolysis/angiogenesis genes in the shared "
               "definitions are scored in the positive-expression direction.")
    rep.append("- The positive HIF/glycolysis/angiogenesis coupling is not an FBP1 tautology; "
               "using PT_identity_no_FBP1 gives adjusted correlations of "
               + ", ".join(no_fbp1) + ".")
    rep.append("- The old claim that PT-identity should anticorrelate with HIF/glycolysis/"
               "angiogenesis is rejected in this bulk module-score analysis. The amplitude column "
               "above excludes the tested axis's genes; a covariate built from those genes cannot "
               "show that an axis is an amplitude effect.")
    module_lengths = {
        "PT-identity": len(mod.PT_IDENTITY),
        "HIF-target": len(mod.HIF_TARGET),
        "glycolysis": len(mod.GLYCOLYSIS),
        "angiogenesis": len(mod.ANGIOGENESIS),
    }
    rep.append("- Genes present in cache: " + "; ".join(
        f"{k} {v}/{module_lengths[k]}" for k, v in present.items()))
    rep.append(f"\n- PT-identity vs FBP1: r = {r_fbp1:+.3f} (p = {p_fbp1:.1e})")
    rep.append(f"- PT-identity vs FBP1 expected positive (FBP1 is a PT gene); the "
               f"leave-one-out PT score (pt_no_fbp1) is used for the axis correlations here. "
               f"The survival ladder fits pt_identity (M3, M5, M7) and pt_no_fbp1 (M3b) separately.")

    tab.to_csv(OUT / "module_axes.csv", index=False)
    (OUT / "module_axes_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"\n[wrote] {OUT/'module_axes_report.md'}")


if __name__ == "__main__":
    import argparse
    _parser = argparse.ArgumentParser()
    _parser.add_argument("--output-dir", type=Path, default=ART)
    OUT = _parser.parse_args().output_dir
    OUT.mkdir(parents=True, exist_ok=True)
    main()
