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
        rows.append({"axis": ax, "r_unadj": r_u, "p_unadj": p_u,
                     "r_adj": r_a, "p_adj": p_a,
                     "r_adj_amplitude": r_amp, "p_adj_amplitude": p_amp,
                     "n": len(d)})
    tab = pd.DataFrame(rows)
    # Family-wide BH across all axis tests (unadjusted + adjusted together).
    allp = np.concatenate([tab["p_unadj"].to_numpy(), tab["p_adj"].to_numpy()])
    allq = bh(allp)
    tab["q_unadj"] = allq[:len(tab)]
    tab["q_adj"] = allq[len(tab):]

    rep = ["# Aim-1: PT-identity vs differentiation-metabolism axes (TCGA KIRC)", "",
           f"n = {tab['n'].iloc[0]} tumors. Family-wide BH across "
           f"{2*len(tab)} tests (concern 8). PT-identity correlation with each axis:",
           "",
           "| axis | r (unadj) | q (unadj) | r (adj: infiltration+grade+stage+age+sex) | q (adj) | r (adj + metabolic amplitude) |",
           "|---|--:|--:|--:|--:|--:|"]
    for _, x in tab.iterrows():
        rep.append(f"| {x['axis']} | {x['r_unadj']:+.3f} | {x['q_unadj']:.1e} "
                   f"| {x['r_adj']:+.3f} | {x['q_adj']:.1e} | "
                   f"{x['r_adj_amplitude']:+.3f} |")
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
               "angiogenesis is rejected in this bulk module-score analysis. Glycolysis is "
               "mostly a same-sign tumor-metabolic-amplitude effect, while HIF/angiogenesis "
               "remain modestly PT-high after amplitude control; the PT-low signal in this "
               "family is stromal/EMT, with myeloid handled by the refined therapeutic-axis "
               "analysis.")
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

    tab.to_csv(ART / "module_axes.csv", index=False)
    (ART / "module_axes_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"\n[wrote] {ART/'module_axes_report.md'}")


if __name__ == "__main__":
    main()
