"""Does the PT-identity state align with the EXACT published treatment-predictive
signatures? (No-access partial test for the predictive claim.)

Scores the IMmotion150/151 (Angio / Teff / Myeloid) and JAVELIN Renal 101 26-gene
signatures on TCGA + CPTAC, then tests alignment with PT_identity_no_FBP1 and the
four-state classifier. This cannot test the treatment interaction (needs the
controlled-access trial arms + PFS) but shows whether PT-state is a proxy for the
axes those trials used to stratify benefit.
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

PUB = ["immotion_angio", "immotion_teff", "immotion_myeloid", "javelin26"]
METAB = ["hif_target", "glycolysis", "oxphos_tca", "fatty_acid_oxidation",
         "mtorc1", "nutrient_stress_upr", "vegf_ligand_hypoxia"]
TREAT_NOTE = {
    "immotion_angio": "Angio-high => VEGF-TKI (sunitinib) benefit (IMmotion151)",
    "immotion_teff": "Teff-high => atezo+bev benefit (IMmotion151)",
    "immotion_myeloid": "Myeloid-high => worse / angio-low group (IMmotion151)",
    "javelin26": "JAVELIN26-high => avelumab+axitinib PFS benefit (JAVELIN-101)",
}


def z(s): return (s - s.mean()) / s.std()


def pcorr(a, b, Z):
    C = np.column_stack([np.ones(len(Z)), Z])
    ra = a - C @ np.linalg.lstsq(C, a, rcond=None)[0]
    rb = b - C @ np.linalg.lstsq(C, b, rcond=None)[0]
    return stats.pearsonr(ra, rb)


def load_cptac_rna(genes):
    from cptac_io import load_omic
    return load_omic("transcriptomics.csv", genes, root=CPTAC)[0]

def main():
    expr = mod.build_tcga_cache()
    allmods = {**mod.MODULES, **mod.THERAPEUTIC, **mod.PUBLISHED}
    sc = pd.DataFrame({n: mod.module_score(expr, g) for n, g in allmods.items()}, index=expr.index)
    sc["pt"] = mod.module_score(expr, [g for g in mod.PT_IDENTITY if g != "FBP1"])
    surv = pd.read_csv(ART / "survival_table.csv", index_col=0)
    cov = surv[["age", "sex_male", "grade_high", "stage_high"]].reindex(sc.index)
    cov["immune_stromal_infiltration_score"] = (z(sc["immune"]) + z(sc["stromal"])) / 2
    cov["amplitude"] = sc[METAB].apply(z).mean(axis=1)

    rep = ["# PT-identity vs EXACT published treatment-predictive signatures", "",
           "PT = PT_identity_no_FBP1. IMmotion150/151 + JAVELIN-101 signatures. "
           "Partial corr adjusts age+sex+grade+stage+infiltration; '+amp' also removes "
           "tumor-metabolic amplitude.", ""]
    rep.append("## A. PT-identity vs each published signature (TCGA)")
    rep.append("| signature | r (adj) | r (adj+amp) | PT pole | trial meaning |")
    rep.append("|---|--:|--:|---|---|")
    base = ["age", "sex_male", "grade_high", "stage_high", "immune_stromal_infiltration_score"]
    for s in PUB:
        d = pd.concat([sc["pt"].rename("pt"), sc[s].rename("s"), cov], axis=1).dropna()
        r0 = pcorr(d["pt"].to_numpy(), d["s"].to_numpy(), d[base].to_numpy())[0]
        r1 = pcorr(d["pt"].to_numpy(), d["s"].to_numpy(), d[base + ["amplitude"]].to_numpy())[0]
        pole = "PT-high" if r0 > 0 else "PT-low"
        rep.append(f"| {s} | {r0:+.3f} | {r1:+.3f} | {pole} | {TREAT_NOTE[s]} |")

    # Four-state classifier (same definition as pt_state_classifier).
    pt_hi = sc["pt"] > sc["pt"].median()
    lig_hi = sc["vegf_ligand_hypoxia"] > sc["vegf_ligand_hypoxia"].median()
    mye_hi = sc["myeloid_inflammation"] > sc["myeloid_inflammation"].median()
    state = pd.Series(index=sc.index, dtype=object)
    state[pt_hi & lig_hi] = "PThi_VEGFhi"
    state[pt_hi & ~lig_hi] = "PThi_VEGFlo"
    state[~pt_hi & mye_hi] = "PTlo_MYELOIDhi"
    state[~pt_hi & ~mye_hi] = "PTlo_MYELOIDlo"
    prof = sc[PUB].apply(z).groupby(state).mean()
    rep.append("")
    rep.append("## B. Published-signature profile by PT state (mean z)")
    rep.append("| state | " + " | ".join(PUB) + " |")
    rep.append("|---|" + "--:|" * len(PUB))
    for st in ["PThi_VEGFhi", "PThi_VEGFlo", "PTlo_MYELOIDlo", "PTlo_MYELOIDhi"]:
        if st in prof.index:
            rep.append(f"| {st} | " + " | ".join(f"{prof.loc[st,s]:+.2f}" for s in PUB) + " |")

    # CPTAC replication.
    rep.append("")
    rep.append("## C. CPTAC RNA replication (adjust age+sex+grade)")
    rna = load_cptac_rna(mod.GENE_UNIVERSE)
    clin = pd.read_csv(CPTAC / "clinical.csv").set_index("Patient_ID")
    cs = pd.DataFrame(index=rna.index)
    cs["pt"] = mod.module_score(rna, [g for g in mod.PT_IDENTITY if g != "FBP1"])
    for s in PUB:
        cs[s] = mod.module_score(rna, mod.PUBLISHED[s])
    cc = pd.DataFrame(index=rna.index)
    cc["age"] = pd.to_numeric(clin["age"], errors="coerce").reindex(rna.index)
    cc["sex_male"] = (clin["sex"].astype(str).str.lower() == "male").astype(float).reindex(rna.index)
    cc["grade_high"] = clin["histologic_grade"].astype(str).str.extract(r"(G\d)")[0].map(
        {"G1": 0, "G2": 0, "G3": 1, "G4": 1}).reindex(rna.index)
    for s in PUB:
        d = pd.concat([cs["pt"], cs[s].rename("s"), cc], axis=1).dropna()
        r, p = pcorr(d["pt"].to_numpy(), d["s"].to_numpy(), d[["age", "sex_male", "grade_high"]].to_numpy())
        rep.append(f"- PT vs {s}: r={r:+.3f} (p={p:.2g}, n={len(d)})")

    (OUT / "published_alignment_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"\n[wrote] {OUT/'published_alignment_report.md'}")


if __name__ == "__main__":
    import argparse
    _parser = argparse.ArgumentParser()
    _parser.add_argument("--output-dir", type=Path, default=ART)
    OUT = _parser.parse_args().output_dir
    OUT.mkdir(parents=True, exist_ok=True)
    main()
