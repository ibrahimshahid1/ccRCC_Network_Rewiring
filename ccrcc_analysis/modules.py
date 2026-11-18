"""Shared a-priori gene sets and module-scoring helpers (concerns 5, 7, 8).

Centralizes the curated, literature-defined modules so TCGA and CPTAC score the
SAME definitions, and so the confirmatory analyses are explicitly a-priori
(not selected from the data-variance panel). Also provides the per-sample
LIONESS within-module coordination score used for the network head-to-head.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
TCGA = HERE.parent / "ccrcc_data" / "tcga_kirc"

# ---- Curated modules. PT_IDENTITY came from a single-cell comparison and was tested in TCGA the same day (D03); not pre-registered ----
PT_IDENTITY = ["LRP2", "CDHR5", "SLC22A5", "FBP1", "GATM", "GLYAT", "MIOX",
               "CUBN", "SLC34A1", "ALDOB", "PCK1"]
PT_DIFFERENTIATION_FULL = tuple(PT_IDENTITY)
PT_DIFFERENTIATION_NO_FBP1 = tuple(g for g in PT_DIFFERENTIATION_FULL if g != "FBP1")
HYPOXIA_GLYCOLYSIS = ["HK1", "HK2", "GPI", "PFKL", "PFKP", "ALDOA", "ALDOC",
    "TPI1", "GAPDH", "PGK1", "PGAM1", "ENO1", "ENO2", "PKM", "LDHA", "LDHB",
    "SLC2A1", "SLC16A3", "BNIP3", "BNIP3L", "FAM162A", "CITED2", "SLC3A2"]
HIF_TARGET = ["CA9", "VEGFA", "EGLN3", "BNIP3", "BNIP3L", "FAM162A", "DDIT4",
              "LDHA", "PGK1", "NDRG1", "ADM"]
GLYCOLYSIS = ["HK1", "HK2", "GPI", "PFKL", "PFKP", "ALDOA", "ALDOC", "TPI1",
              "GAPDH", "PGK1", "PGAM1", "ENO1", "PKM", "LDHA"]
ANGIOGENESIS = ["VEGFA", "KDR", "ESM1", "PECAM1", "ANGPTL4", "CD34", "FLT1", "TEK"]
MTOR_STRESS = ["SLC3A2", "DDIT3", "XBP1", "HSPA5", "ATF4", "DDIT4", "TRIB3", "ASNS"]
EMT = ["VIM", "CD44", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "FN1", "TWIST1"]
IMMUNE = ["PTPRC", "CD3D", "CD3E", "CD8A", "CD2", "CD68", "CD14", "LYZ",
          "MS4A1", "ITGAM"]
STROMAL = ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRB", "ACTA2",
           "THY1", "FAP", "SPARC"]

# --- Refined treatment-relevant axes (IMmotion151/JAVELIN-style) ---
# Tumor-side hypoxia/VEGF-ligand production, SPLIT from endothelial vessel biology.
VEGF_LIGAND_HYPOXIA = ["VEGFA", "CA9", "EGLN3", "EGLN1", "ADM", "ANGPTL4",
                       "NDRG1", "DDIT4", "BNIP3"]
ENDOTHELIAL_ANGIO = ["KDR", "FLT1", "FLT4", "PECAM1", "CD34", "VWF", "CDH5",
                     "TEK", "ESM1", "ROBO4", "CLEC14A", "ECSCR"]
# Immune split: T-effector/IFN-gamma vs myeloid inflammation.
T_EFFECTOR = ["CD8A", "EOMES", "PRF1", "IFNG", "GZMA", "GZMB", "CXCL9",
              "CXCL10", "CXCL11", "IDO1", "HLA-DRA", "STAT1", "CD274", "LAG3", "GZMK"]
MYELOID_INFLAMMATION = ["IL6", "CXCL1", "CXCL2", "CXCL3", "CXCL8", "PTGS2",
                        "IL1B", "CXCL5", "CCL2", "S100A8", "S100A9", "SPP1", "IL1RN"]
MTORC1 = ["SLC7A5", "SLC3A2", "EIF4EBP1", "RPS6KB1", "HK2", "PSAT1", "SHMT2", "PHGDH"]
NUTRIENT_STRESS_UPR = ["DDIT3", "HSPA5", "XBP1", "ATF4", "ATF3", "TRIB3",
                       "ASNS", "PPP1R15A", "HERPUD1", "DNAJB9"]
OXPHOS_TCA = ["NDUFA4", "SDHA", "SDHB", "UQCRC1", "COX5A", "ATP5F1A", "CS",
              "IDH3A", "OGDH", "SUCLA2", "FH", "MDH2"]
FATTY_ACID_OXIDATION = ["CPT1A", "CPT2", "ACADM", "ACADVL", "HADHA", "HADHB",
                        "ACOX1", "EHHADH", "ECI1"]

MODULES = {
    "pt_identity": PT_IDENTITY, "hypoxia_glycolysis": HYPOXIA_GLYCOLYSIS,
    "hif_target": HIF_TARGET, "glycolysis": GLYCOLYSIS,
    "angiogenesis": ANGIOGENESIS, "mtor_stress": MTOR_STRESS, "emt": EMT,
    "immune": IMMUNE, "stromal": STROMAL,
}
# Refined axes used by therapeutic_axes.py (the IMmotion-style mapping).
THERAPEUTIC = {
    "vegf_ligand_hypoxia": VEGF_LIGAND_HYPOXIA, "endothelial_angio": ENDOTHELIAL_ANGIO,
    "t_effector": T_EFFECTOR, "myeloid_inflammation": MYELOID_INFLAMMATION,
    "mtorc1": MTORC1, "nutrient_stress_upr": NUTRIENT_STRESS_UPR,
    "oxphos_tca": OXPHOS_TCA, "fatty_acid_oxidation": FATTY_ACID_OXIDATION,
}
# --- EXACT published treatment-predictive signatures (for the alignment test) ---
# IMmotion150/151 (McDermott 2018 Nat Med; Motzer 2020 Cancer Cell). Angio-high =>
# VEGF-TKI (sunitinib) benefit; Teff-high => atezo+bev benefit; Myeloid-high =>
# worse / angio-low group.
IMMOTION_ANGIO = ["VEGFA", "KDR", "ESM1", "PECAM1", "ANGPTL4", "CD34"]
IMMOTION_TEFF = ["CD8A", "EOMES", "PRF1", "IFNG", "CD274"]
IMMOTION_MYELOID = ["IL6", "CXCL1", "CXCL2", "CXCL3", "CXCL8", "PTGS2"]
# JAVELIN Renal 101 26-gene Immuno signature (Motzer 2020 Nat Med). High =>
# avelumab+axitinib (ICI+TKI) PFS benefit, not sunitinib.
JAVELIN26 = ["CD3G", "CD3E", "CD8B", "THEMIS", "TRAT1", "GRAP2", "CD247", "CD2",
             "CD96", "PRF1", "CD6", "IL7R", "ITK", "GPR18", "EOMES", "SIT1",
             "NLRC3", "CD244", "KLRD1", "SH2D1A", "CCL5", "XCL2", "CST7", "GFI1",
             "KCNA3", "PSTPIP1"]
PUBLISHED = {
    "immotion_angio": IMMOTION_ANGIO, "immotion_teff": IMMOTION_TEFF,
    "immotion_myeloid": IMMOTION_MYELOID, "javelin26": JAVELIN26,
}

GENE_UNIVERSE = sorted(
    {g for v in MODULES.values() for g in v}
    | {g for v in THERAPEUTIC.values() for g in v}
    | {g for v in PUBLISHED.values() for g in v} | {"FBP1"})


def patient_of(b: str) -> str:
    return "-".join(str(b).split("-")[:3])


def build_tcga_cache() -> pd.DataFrame:
    """Symbol-indexed tumor log2-TPM for GENE_UNIVERSE, one row per patient.

    Cached to artifacts/tcga_module_expr.csv so downstream scripts are instant.
    """
    cache = ART / "tcga_module_expr.csv"
    if cache.exists():
        return pd.read_csv(cache, index_col=0)
    pm = pd.read_csv(TCGA / "gencode.v36.annotation.gtf.gene.probemap", sep="\t")
    ens2sym = dict(zip(pm["id"].str.split(".").str[0], pm["gene"]))
    want = set(GENE_UNIVERSE)
    # stream only the rows whose symbol is in the universe
    keep_ens = [e for e, s in ens2sym.items() if s in want]
    df = pd.read_csv(TCGA / "TCGA-KIRC.star_tpm.tsv.gz", sep="\t", index_col=0)
    df.index = [g.split(".")[0] for g in df.index]
    df = df[df.index.isin(keep_ens)]
    df.index = [ens2sym[e] for e in df.index]
    df = df[~df.index.duplicated(keep="first")]
    expr = df.T                                              # samples x genes
    meta = pd.read_csv(ART / "samples.csv")
    tumor = set(meta.loc[meta["sample_type"] == "tumor", "barcode"])
    expr = expr.loc[[b for b in expr.index if b in tumor]]
    expr["patient"] = [patient_of(b) for b in expr.index]
    expr = expr.drop_duplicates("patient").set_index("patient")
    expr.to_csv(cache)
    return expr


def module_score(expr: pd.DataFrame, genes) -> pd.Series:
    """Per-sample mean of z-scored (across samples) gene expression."""
    present = [g for g in genes if g in expr.columns]
    sub = expr[present].apply(pd.to_numeric, errors="coerce")
    z = (sub - sub.mean(0)) / (sub.std(0) + 1e-9)
    return z.mean(axis=1)


def lioness_module_coordination(expr: pd.DataFrame, genes) -> pd.Series:
    """Per-sample within-module coordination via LIONESS single-sample edges.

    e_ij(k) = n*C_all_ij - (n-1)*C_(-k)_ij ; coordination_k = mean_{i<j}|e_ij(k)|.
    Captures per-patient co-expression strength that mean-expression cannot.
    """
    present = [g for g in genes if g in expr.columns]
    Z = expr[present].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    Z = (Z - np.nanmean(Z, 0)) / (np.nanstd(Z, 0) + 1e-9)
    Z = np.nan_to_num(Z)
    n, m = Z.shape
    C_all = (Z.T @ Z) / n
    iu = np.triu_indices(m, 1)
    coord = np.empty(n)
    for k in range(n):
        mask = np.ones(n, bool); mask[k] = False
        Zk = Z[mask]
        Ck = (Zk.T @ Zk) / (n - 1)
        e = n * C_all - (n - 1) * Ck
        coord[k] = np.abs(e[iu]).mean()
    return pd.Series(coord, index=expr.index)
