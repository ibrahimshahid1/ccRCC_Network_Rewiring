"""
bulk_module_test.py  --  do the single-cell modules matter across 600 patients?
===============================================================================

Step 3 of the integrated design. The single-cell analysis (steps 1-2) found
the malignant-transformation network transition: a coordinated hypoxia-
glycolysis module assembles while the proximal-tubule identity neighbourhood
dissolves. Single cell answered "what is the transition?" with 7 patients.

This script asks whether that transition MATTERS across the ~600-patient TCGA
KIRC cohort, by converting the two single-cell modules into per-patient
expression scores and testing their association with grade, stage, driver
mutations, and overall survival -- adjusted for a tumour-purity proxy
(the bulk confound this whole project had to learn to respect).

Note on what is and isn't being tested: single cell found a *rewiring*
(coordination) signal; bulk has one sample per patient and cannot measure
per-patient coordination, so here the module becomes a MEAN-EXPRESSION score.
This tests whether the module's expression is clinically relevant -- a
complementary question, honestly labelled.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
TCGA = HERE.parent / "ccrcc_data" / "tcga_kirc"

# ---- modules from the single-cell finding -------------------------------
HYPOXIA_GLYCOLYSIS = ["HK1", "HK2", "GPI", "PFKL", "PFKP", "ALDOA", "ALDOC",
    "TPI1", "GAPDH", "PGK1", "PGAM1", "ENO1", "ENO2", "PKM", "LDHA", "LDHB",
    "SLC2A1", "SLC16A3", "BNIP3", "BNIP3L", "FAM162A", "CITED2", "SLC3A2"]
PT_IDENTITY = ["LRP2", "CDHR5", "SLC22A5", "FBP1", "GATM", "GLYAT", "MIOX",
    "CUBN", "SLC34A1", "ALDOB", "PCK1"]
# tumour-purity proxy (higher = more non-tumour content = lower purity)
IMMUNE = ["PTPRC", "CD3D", "CD3E", "CD8A", "CD2", "CD68", "CD14", "LYZ",
    "MS4A1", "ITGAM"]
STROMAL = ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRB", "ACTA2",
    "THY1", "FAP", "SPARC"]


def patient_of(b): return "-".join(str(b).split("-")[:3])


def load_expression_symbols():
    """TCGA KIRC log2-TPM as a symbol-indexed (genes x samples) frame."""
    pm = pd.read_csv(TCGA / "gencode.v36.annotation.gtf.gene.probemap", sep="\t")
    ens2sym = dict(zip(pm["id"].str.split(".").str[0], pm["gene"]))
    df = pd.read_csv(TCGA / "TCGA-KIRC.star_tpm.tsv.gz", sep="\t", index_col=0)
    df.index = [ens2sym.get(g.split(".")[0]) for g in df.index]
    df = df[df.index.notna()]
    df = df[~df.index.duplicated(keep="first")]
    return df


def module_score(expr_t, genes):
    """Per-sample mean of z-scored (across samples) gene expression."""
    present = [g for g in genes if g in expr_t.columns]
    sub = expr_t[present]
    z = (sub - sub.mean(0)) / (sub.std(0) + 1e-9)
    return z.mean(axis=1), present


def driver_status():
    """patient -> set of non-silently mutated driver genes."""
    df = pd.read_csv(TCGA / "TCGA-KIRC.somaticmutation_wxs.tsv.gz", sep="\t",
                     dtype=str)
    silent = {"synonymous_variant", "intron_variant", "3_prime_utr_variant",
              "5_prime_utr_variant", "upstream_gene_variant",
              "downstream_gene_variant", "intergenic_region"}
    df = df[~df["effect"].astype(str).str.lower().isin(silent)]
    df["patient"] = df["sample"].map(patient_of)
    drivers = {"VHL", "PBRM1", "BAP1", "SETD2"}
    mut = {}
    for p, g in df[df["gene"].isin(drivers)].groupby("patient")["gene"]:
        mut[p] = set(g)
    cohort = set(pd.read_csv(TCGA / "TCGA-KIRC.somaticmutation_wxs.tsv.gz",
                 sep="\t", dtype=str)["sample"].map(patient_of))
    return mut, cohort


def main() -> None:
    from scipy import stats
    from lifelines import CoxPHFitter

    expr = load_expression_symbols()
    samples = pd.read_csv(ART / "samples.csv")
    tumor = samples[samples["sample_type"] == "tumor"]["barcode"].tolist()
    tumor = [b for b in tumor if b in expr.columns]
    expr_t = expr[tumor].T                                  # samples x genes

    glyhif, g1 = module_score(expr_t, HYPOXIA_GLYCOLYSIS)
    ptid, g2 = module_score(expr_t, PT_IDENTITY)
    imm, _ = module_score(expr_t, IMMUNE)
    strom, _ = module_score(expr_t, STROMAL)
    purity_proxy = ((imm - imm.mean()) / imm.std()
                    + (strom - strom.mean()) / strom.std()) / 2

    df = pd.DataFrame({
        "barcode": expr_t.index,
        "patient": [patient_of(b) for b in expr_t.index],
        "hypoxia_glycolysis": glyhif.values,
        "pt_identity": ptid.values,
        "purity_proxy": purity_proxy.values,
    })
    meta = samples.set_index("barcode")
    df["grade_high"] = df["barcode"].map(
        meta["grade"].astype(str).str.upper().map(
            {"G1": 0, "G2": 0, "G3": 1, "G4": 1}))
    df["stage_high"] = df["barcode"].map(meta["stage"].map(
        {"Stage I": 0, "Stage II": 0, "Stage III": 1, "Stage IV": 1}))
    df = df.drop_duplicates("patient")

    rep = ["# Single-cell modules tested in TCGA KIRC bulk (step 3)", ""]
    rep.append(f"tumours scored: {len(df)}   "
               f"hypoxia-glycolysis genes used: {len(g1)}/{len(HYPOXIA_GLYCOLYSIS)}"
               f"   PT-identity genes used: {len(g2)}/{len(PT_IDENTITY)}")
    rep.append("")

    def assoc(score, group, label):
        d = df[[score, group, "purity_proxy"]].dropna()
        lo = d[d[group] == 0][score]
        hi = d[d[group] == 1][score]
        t, p = stats.ttest_ind(hi, lo, equal_var=False)
        # purity-adjusted: residualise score on purity proxy, retest
        res = d[score] - np.polyval(
            np.polyfit(d["purity_proxy"], d[score], 1), d["purity_proxy"])
        t2, p2 = stats.ttest_ind(res[d[group] == 1], res[d[group] == 0],
                                 equal_var=False)
        return (f"  {label}: mean {hi.mean():+.3f} (high) vs {lo.mean():+.3f} "
                f"(low)  p={p:.2e}  | purity-adjusted p={p2:.2e}")

    rep.append("## Association with grade and stage")
    for score in ["hypoxia_glycolysis", "pt_identity"]:
        rep.append(f"{score}:")
        rep.append(assoc(score, "grade_high", "grade G1/G2 vs G3/G4"))
        rep.append(assoc(score, "stage_high", "stage I/II vs III/IV"))
    rep.append("")

    # ---- driver mutations ------------------------------------------------
    mut, cohort = driver_status()
    df["in_mut_cohort"] = df["patient"].isin(cohort)
    rep.append("## Association with driver mutations (mutant vs wild-type)")
    for drv in ["VHL", "PBRM1", "BAP1", "SETD2"]:
        d = df[df["in_mut_cohort"]].copy()
        d["mut"] = d["patient"].map(lambda p: int(drv in mut.get(p, set())))
        for score in ["hypoxia_glycolysis", "pt_identity"]:
            m = d[d["mut"] == 1][score]
            w = d[d["mut"] == 0][score]
            t, p = stats.ttest_ind(m, w, equal_var=False)
            rep.append(f"  {drv} ({len(m)} mut / {len(w)} wt)  {score}: "
                       f"{m.mean():+.3f} vs {w.mean():+.3f}  p={p:.2e}")
    rep.append("")

    # ---- survival --------------------------------------------------------
    surv = pd.read_csv(ART / "survival_table.csv")
    sm = surv.set_index(surv.columns[0])
    s = df.set_index("patient")
    for c in ["os_time", "os_event", "age", "sex_male"]:
        s[c] = sm[c]
    s = s.dropna(subset=["os_time", "os_event"])
    for c in ["hypoxia_glycolysis", "pt_identity", "purity_proxy"]:
        s[c] = (s[c] - s[c].mean()) / s[c].std()

    rep.append("## Overall survival (Cox, TCGA KIRC)")
    rep.append(f"patients with survival data: {len(s.dropna(subset=['age']))}, "
               f"events: {int(s['os_event'].sum())}")
    for score in ["hypoxia_glycolysis", "pt_identity"]:
        rep.append(f"\n{score}:")
        # univariate
        d = s[[score, "os_time", "os_event"]].dropna()
        m = CoxPHFitter().fit(d, "os_time", "os_event")
        r = m.summary.loc[score]
        rep.append(f"  univariate:        HR={np.exp(r['coef']):.3f} "
                   f"[{np.exp(r['coef lower 95%']):.3f},"
                   f"{np.exp(r['coef upper 95%']):.3f}]  p={r['p']:.2e}  "
                   f"C={m.concordance_index_:.3f}")
        # multivariable + clinical
        cov = ["age", "sex_male", "grade_high", "stage_high"]
        d = s[[score] + cov + ["os_time", "os_event"]].dropna()
        m = CoxPHFitter().fit(d, "os_time", "os_event")
        r = m.summary.loc[score]
        rep.append(f"  + age/sex/grade/stage: HR={np.exp(r['coef']):.3f} "
                   f"[{np.exp(r['coef lower 95%']):.3f},"
                   f"{np.exp(r['coef upper 95%']):.3f}]  p={r['p']:.2e}  "
                   f"C={m.concordance_index_:.3f}")
        # + purity proxy
        d = s[[score] + cov + ["purity_proxy", "os_time", "os_event"]].dropna()
        m = CoxPHFitter().fit(d, "os_time", "os_event")
        r = m.summary.loc[score]
        rep.append(f"  + clinical + purity:  HR={np.exp(r['coef']):.3f} "
                   f"[{np.exp(r['coef lower 95%']):.3f},"
                   f"{np.exp(r['coef upper 95%']):.3f}]  p={r['p']:.2e}  "
                   f"C={m.concordance_index_:.3f}")

    (ART / "bulk_module_report.md").write_text("\n".join(rep) + "\n")
    df.to_csv(ART / "bulk_module_scores.csv", index=False)
    print("\n".join(rep))
    print(f"\n[wrote] {ART/'bulk_module_report.md'}")


if __name__ == "__main__":
    main()
