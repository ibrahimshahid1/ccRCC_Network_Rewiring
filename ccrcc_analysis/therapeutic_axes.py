"""Does the PT-identity axis map onto the IMmotion treatment-predictive axes?

Tests, with the refinements that matter: tumor HIF/VEGF-ligand SPLIT from
endothelial vessel biology, and T-effector SPLIT from myeloid inflammation.
Question: is PT-high the angiogenic / VEGF-axis group and PT-low the
myeloid/immune group (the IMmotion151 angiogenesis<->myeloid axis)? Uses
PT_identity_no_FBP1 throughout to avoid the FBP1 tautology.
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
OUT = ART  # replaced by --output-dir
CPTAC = HERE.parent / "ccrcc_data" / "cptac_ccrcc"
sys.path.insert(0, str(HERE))
import modules as mod  # noqa: E402

AXES = ["hif_target", "glycolysis", "vegf_ligand_hypoxia", "endothelial_angio",
        "angiogenesis", "t_effector", "myeloid_inflammation", "mtorc1",
        "nutrient_stress_upr", "oxphos_tca", "fatty_acid_oxidation", "emt"]


def z(s): return (s - s.mean()) / s.std()


def bh(p):
    p = np.asarray(p, float); n = p.size; o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    out = np.empty(n); out[o] = np.clip(q, 0, 1); return out


def pcorr(a, b, Z):
    C = np.column_stack([np.ones(len(Z)), Z])
    ra = a - C @ np.linalg.lstsq(C, a, rcond=None)[0]
    rb = b - C @ np.linalg.lstsq(C, b, rcond=None)[0]
    r, p = stats.pearsonr(ra, rb); return r, p


def load_cptac_rna(genes):
    from cptac_io import load_omic
    return load_omic("transcriptomics.csv", genes, root=CPTAC)[0]

def main():
    expr = mod.build_tcga_cache()
    sc = pd.DataFrame({n: mod.module_score(expr, g)
                       for n, g in {**mod.MODULES, **mod.THERAPEUTIC}.items()}, index=expr.index)
    sc["pt_no_fbp1"] = mod.module_score(expr, [g for g in mod.PT_IDENTITY if g != "FBP1"])
    surv = pd.read_csv(ART / "survival_table.csv", index_col=0)
    cov = surv[["age", "sex_male", "grade_high", "stage_high"]].reindex(sc.index)
    cov["immune_stromal_infiltration_score"] = (z(sc["immune"]) + z(sc["stromal"])) / 2

    rep = ["# PT-identity vs treatment-relevant axes — IMmotion mapping (TCGA KIRC)", "",
           "PT = PT_identity_no_FBP1. Partial correlations adjust for "
           "age+sex+grade+stage+immune/stromal infiltration. Family-wide BH.", ""]

    # ---- A. PT vs each refined axis ----
    Zc = ["age", "sex_male", "grade_high", "stage_high", "immune_stromal_infiltration_score"]
    rows = []
    for ax in AXES:
        d = pd.concat([sc["pt_no_fbp1"].rename("pt"), sc[ax].rename("ax"), cov], axis=1).dropna()
        r, p = pcorr(d["pt"].to_numpy(), d["ax"].to_numpy(), d[Zc].to_numpy())
        rows.append({"axis": ax, "r_adj": r, "p": p, "n": len(d)})
    tab = pd.DataFrame(rows)
    tab["q"] = bh(tab["p"].to_numpy())
    rep.append("## A. PT-identity partial correlation with each axis")
    rep.append("| axis | r (adj) | q | PT-high or PT-low? |")
    rep.append("|---|--:|--:|---|")
    for _, x in tab.iterrows():
        lab = ("PT-HIGH" if x["r_adj"] > 0 else "PT-LOW") if x["q"] < 0.05 else "ns"
        rep.append(f"| {x['axis']} | {x['r_adj']:+.3f} | {x['q']:.1e} | {lab} |")

    # ---- B. Angiogenesis split: tumor HIF-ligand vs endothelial vessel ----
    rep.append("")
    rep.append("## B. Angiogenesis split (does the vessel signal differ from tumor hypoxia?)")
    d = pd.concat([sc["pt_no_fbp1"].rename("pt"), sc["vegf_ligand_hypoxia"].rename("lig"),
                   sc["endothelial_angio"].rename("endo"), cov], axis=1).dropna()
    # PT vs ligand, additionally adjusting for endothelial vessel content:
    r_lig, p_lig = pcorr(d["pt"].to_numpy(), d["lig"].to_numpy(), d[Zc + ["endo"]].to_numpy())
    r_endo, p_endo = pcorr(d["pt"].to_numpy(), d["endo"].to_numpy(), d[Zc + ["lig"]].to_numpy())
    rep.append(f"- PT vs tumor VEGF-ligand/hypoxia, adjusting for endothelial: r={r_lig:+.3f} (p={p_lig:.1e})")
    rep.append(f"- PT vs endothelial vessel, adjusting for tumor ligand:      r={r_endo:+.3f} (p={p_endo:.1e})")

    # ---- C. IMmotion mapping verdict ----
    rep.append("")
    rep.append("## C. IMmotion-axis mapping (raw correlations among the predictive axes)")
    key = ["pt_no_fbp1", "endothelial_angio", "vegf_ligand_hypoxia", "t_effector", "myeloid_inflammation"]
    K = sc[key].corr()
    rep.append("|  | " + " | ".join(key) + " |")
    rep.append("|---|" + "---|" * len(key))
    for a in key:
        rep.append(f"| {a} | " + " | ".join(f"{K.loc[a,b]:+.2f}" for b in key) + " |")
    rep.append("")
    rep.append(f"- PT vs endothelial-angiogenesis: {K.loc['pt_no_fbp1','endothelial_angio']:+.2f}")
    rep.append(f"- PT vs T-effector: {K.loc['pt_no_fbp1','t_effector']:+.2f}")
    rep.append(f"- PT vs myeloid-inflammation: {K.loc['pt_no_fbp1','myeloid_inflammation']:+.2f}")

    # ---- D. PT-tertile state profile ----
    rep.append("")
    rep.append("## D. State profile by PT tertile (mean z-score per axis)")
    grp = pd.qcut(sc["pt_no_fbp1"], 3, labels=["PT-low", "PT-mid", "PT-high"])
    prof = sc[AXES].apply(z).groupby(grp).mean()
    rep.append("| axis | PT-low | PT-mid | PT-high |")
    rep.append("|---|--:|--:|--:|")
    for ax in AXES:
        rep.append(f"| {ax} | {prof.loc['PT-low',ax]:+.2f} | {prof.loc['PT-mid',ax]:+.2f} "
                   f"| {prof.loc['PT-high',ax]:+.2f} |")

    # ---- E. CPTAC RNA replication ----
    rep.append("")
    rep.append("## E. CPTAC RNA replication (key axes)")
    rna = load_cptac_rna(mod.GENE_UNIVERSE)
    clin = pd.read_csv(CPTAC / "clinical.csv").set_index("Patient_ID")
    csc = pd.DataFrame(index=rna.index)
    csc["pt"] = mod.module_score(rna, [g for g in mod.PT_IDENTITY if g != "FBP1"])
    for ax in ["endothelial_angio", "t_effector", "myeloid_inflammation", "vegf_ligand_hypoxia", "hif_target"]:
        csc[ax] = mod.module_score(rna, mod.THERAPEUTIC.get(ax, mod.MODULES.get(ax)))
    ccov = pd.DataFrame(index=rna.index)
    ccov["age"] = pd.to_numeric(clin["age"], errors="coerce").reindex(rna.index)
    ccov["sex_male"] = (clin["sex"].astype(str).str.lower() == "male").astype(float).reindex(rna.index)
    ccov["grade_high"] = clin["histologic_grade"].astype(str).str.extract(r"(G\d)")[0].map(
        {"G1": 0, "G2": 0, "G3": 1, "G4": 1}).reindex(rna.index)
    for ax in ["endothelial_angio", "t_effector", "myeloid_inflammation", "vegf_ligand_hypoxia", "hif_target"]:
        d = pd.concat([csc["pt"], csc[ax].rename("ax"), ccov], axis=1).dropna()
        r, p = pcorr(d["pt"].to_numpy(), d["ax"].to_numpy(), d[["age", "sex_male", "grade_high"]].to_numpy())
        rep.append(f"- PT vs {ax}: r={r:+.3f} (p={p:.2g}, n={len(d)})")

    tab.to_csv(OUT / "therapeutic_axes.csv", index=False)
    (OUT / "therapeutic_axes_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"\n[wrote] {OUT/'therapeutic_axes_report.md'}")


if __name__ == "__main__":
    import argparse
    _parser = argparse.ArgumentParser()
    _parser.add_argument("--output-dir", type=Path, default=ART)
    OUT = _parser.parse_args().output_dir
    OUT.mkdir(parents=True, exist_ok=True)
    main()
