"""Patient-level single-cell network inference (concerns 1 + 6).

The pooled per-cell permutation in analyze_scrna.py treats ~9k cells as
independent units, which inflates significance (Squair et al., Nat Commun 2021)
and is the direct cause of the 798/800 "rewired" fraction. This module re-does
the malignant-transformation analysis with the PATIENT/DONOR as the unit:

  A. Module coordination (mean |corr| within a curated program) is computed per
     malignant patient and per normal-PT donor; malignant vs normal is tested
     with an exact Mann-Whitney U on the per-unit values, plus a within-donor
     paired delta for the two donors (SS_2017, SS_2022) that contribute both
     malignant and normal cells.

  B. Genome-wide per-gene rewiring per malignant patient (7) and per normal donor (3).
     No unit's own donor is in its reference (defect D01). The count stays descriptive:
     it depends on reference size and depth, and research_review/09_statistical_remediation
     shows that it reduces to one unit-level shift. It is not a calibrated estimate.

Units (scrna_panel.npz): 7 malignant patients; 3 usable normal donors
(SS_2014/2017/2022; SS_2007 has 3 normal cells and is dropped).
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
sys.path.insert(0, str(HERE.parent / "methodology_benchmark"))
sys.path.insert(0, str(HERE / "remediation"))
import methodology as M  # noqa: E402
import sc_reference as SR  # noqa: E402

PANEL = 800
TOPK = 120              # skeleton neighbours for the per-gene rewiring sum
MIN_CELLS = 100         # minimum cells for a patient/donor to be a unit

# Curated programs (same set used by scrna_neighborhood.py).
PROGRAMS = {
    "PT_identity": {"LRP2", "CUBN", "SLC34A1", "SLC5A2", "SLC5A12", "SLC22A5",
        "SLC22A6", "SLC22A8", "SLC13A3", "SLC17A3", "CDHR5", "CDHR2", "ACSM2A",
        "ACSM2B", "GATM", "MIOX", "ALDOB", "PCK1", "FBP1", "ANPEP", "SLC3A1",
        "SLC7A13", "HNF4A", "ALDH6A1", "DCXR", "ASS1", "GLYAT"},
    "hypoxia_HIF": {"VEGFA", "SLC2A1", "HK1", "HK2", "PGK1", "LDHA", "PDK1",
        "CA9", "CA12", "BNIP3", "BNIP3L", "NDRG1", "ANGPTL4", "ADM", "EGLN3",
        "P4HA1", "P4HA2", "PLOD2", "VLDLR", "FAM162A", "HIGD1A", "HIGD2A",
        "DDIT4", "STC1", "STC2", "ANKRD37", "PGF", "MIF", "HILPDA", "CITED2"},
    "glycolysis": {"HK1", "HK2", "GPI", "PFKL", "PFKP", "ALDOA", "ALDOC",
        "TPI1", "GAPDH", "PGK1", "PGAM1", "ENO1", "ENO2", "PKM", "LDHA",
        "LDHB", "SLC2A1", "SLC16A3", "PGM1", "BPGM", "SLC3A2"},
    "OXPHOS_mito": {"NDUFA4", "NDUFB2", "NDUFS3", "NDUFC1", "NDUFC2", "SDHA",
        "SDHB", "UQCRC1", "UQCRB", "COX4I1", "COX5A", "COX6C", "COX7C",
        "ATP5F1A", "ATP5MC1", "CYCS", "VDAC1", "VDAC2", "VDAC3", "TOMM7",
        "TOMM20", "CHCHD2"},
    "dedifferentiation_EMT": {"VIM", "FN1", "COL1A1", "COL3A1", "COL4A1",
        "COL4A2", "SPARC", "TIMP1", "MMP2", "MMP9", "ZEB1", "ZEB2", "SNAI1",
        "SNAI2", "TWIST1", "CDH2", "S100A4", "TAGLN", "ACTA2", "LOX", "LOXL2"},
}


def residualize(X, T):
    T1 = np.column_stack([np.ones(len(T)), T])
    B, *_ = np.linalg.lstsq(T1, X, rcond=None)
    return X - T1 @ B


def module_coh(C, members):
    if len(members) < 2:
        return np.nan
    sub = np.abs(C[np.ix_(members, members)])
    iu = np.triu_indices(len(members), 1)
    return float(sub[iu].mean())


def exact_mwu_greater(a, b):
    """Exact one-sided Mann-Whitney U (a > b) with common-language effect size."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) == 0 or len(b) == 0:
        return np.nan, np.nan, np.nan
    res = stats.mannwhitneyu(a, b, alternative="greater", method="exact")
    cles = res.statistic / (len(a) * len(b))   # P(malignant > normal)
    return float(res.statistic), float(res.pvalue), float(cles)


def main() -> None:
    npz = np.load(ART / "scrna_panel.npz", allow_pickle=True)
    genes = np.array([str(g) for g in npz["genes"][:PANEL]])
    idx = {g: i for i, g in enumerate(genes)}
    Xm = npz["X_malignant"][:, :PANEL].astype(np.float64)
    Xn = npz["X_normal_pt"][:, :PANEL].astype(np.float64)
    Tm, Tn = npz["tech_malignant"], npz["tech_normal"]
    pm = np.array([str(p) for p in npz["patient_malignant"]])
    pn = np.array([str(p) for p in npz["patient_normal"]])

    # One global technical residualisation, then split back out.
    X = np.vstack([Xn, Xm])
    T = np.vstack([Tn, Tm])
    Tt = np.column_stack([np.log1p(T[:, 0]), np.log1p(T[:, 1]), T[:, 2], T[:, 3]])
    Tt = (Tt - Tt.mean(0)) / (Tt.std(0) + 1e-9)
    Xr = residualize(X, Tt)
    Xn_r, Xm_r = Xr[:len(Xn)], Xr[len(Xn):]

    malig_units = [p for p in sorted(set(pm)) if (pm == p).sum() >= MIN_CELLS]
    norm_units = [d for d in sorted(set(pn)) if (pn == d).sum() >= MIN_CELLS]
    paired = sorted(set(malig_units) & set(norm_units))

    # Per-unit correlation matrices.
    Cm = {p: M.corr_matrix(Xm_r[pm == p]) for p in malig_units}
    Cn = {d: M.corr_matrix(Xn_r[pn == d]) for d in norm_units}
    C_norm_pool = M.corr_matrix(Xn_r)

    rep = ["# Patient-level single-cell network inference (ccRCC, GSE159115)", "",
           f"Units: {len(malig_units)} malignant patients "
           f"({', '.join(malig_units)}); {len(norm_units)} normal-PT donors "
           f"({', '.join(norm_units)}).",
           f"Within-donor paired (both malignant + normal): "
           f"{', '.join(paired) if paired else 'none'}.",
           "Cells are NOT treated as independent units; every test below uses the "
           "patient/donor as the experimental unit.", ""]

    # ---- A. Module coordination at the patient level ----
    rep.append("## A. Module coordination (mean within-module |corr|) -- patient level")
    rep.append("")
    rep.append("| module | genes | normal donors (mean) | malignant patients (mean) "
               "| k/N malig > max(normal) | MWU p (exact, 1-sided) | effect P(M>N) |")
    rep.append("|---|--:|---|---|--:|--:|--:|")
    coh_rows = []
    for mod, gene_set in PROGRAMS.items():
        members = [idx[g] for g in gene_set if g in idx]
        if len(members) < 3:
            continue
        nvals = np.array([module_coh(Cn[d], members) for d in norm_units])
        mvals = np.array([module_coh(Cm[p], members) for p in malig_units])
        U, p, cles = exact_mwu_greater(mvals, nvals)
        k = int((mvals > nvals.max()).sum())
        rep.append(f"| {mod} | {len(members)} "
                   f"| {nvals.mean():.3f} ({', '.join(f'{v:.3f}' for v in nvals)}) "
                   f"| {mvals.mean():.3f} ({', '.join(f'{v:.3f}' for v in mvals)}) "
                   f"| {k}/{len(mvals)} | {p:.4f} | {cles:.2f} |")
        for p_ in malig_units:
            coh_rows.append({"module": mod, "unit": p_, "group": "malignant",
                             "coordination": module_coh(Cm[p_], members)})
        for d_ in norm_units:
            coh_rows.append({"module": mod, "unit": d_, "group": "normal",
                             "coordination": module_coh(Cn[d_], members)})

    # Within-donor paired deltas (donor confounding removed).
    if paired:
        rep.append("")
        rep.append("### Within-donor paired coordination delta (malignant - normal, same donor)")
        for mod, gene_set in PROGRAMS.items():
            members = [idx[g] for g in gene_set if g in idx]
            if len(members) < 3:
                continue
            deltas = [f"{d}: {module_coh(Cm[d], members) - module_coh(Cn[d], members):+.3f}"
                      for d in paired]
            rep.append(f"- **{mod}**: " + "; ".join(deltas))

    # ---- B. Genome-wide per-gene rewiring at the patient level ----
    rep.append("")
    rep.append("## B. Per-gene rewiring -- patient level vs donor-variability null")
    skel = M.build_skeleton(M.corr_matrix(Xr[:, :PANEL]), TOPK)
    Zpool = M.fisher_z(C_norm_pool)

    def rewiring_vs_pool(C):
        D = np.abs(M.fisher_z(C) - Zpool)
        D[~skel] = 0.0
        return D.sum(axis=1)

    # Leave-self-out: the unit's own donor never contributes to its reference (D01).
    R_malig, R_norm, _, _ = SR.rewiring_matrix(Xm_r, pm, Xn_r, pn, skel, min_cells=MIN_CELLS)

    pat_p = np.array([exact_mwu_greater(R_malig[:, g], R_norm[:, g])[1]
                      for g in range(len(genes))])
    pat_q = M.bh_fdr(pat_p)
    pat_rewired = pat_q <= 0.10

    # Reproduce the inflated cell-level fraction for contrast.
    M.COMPOSITION_ADJUST = "none"
    M.N_PERM = 120
    rng = np.random.default_rng(0)
    sub = rng.choice(len(Xm_r), min(3000, len(Xm_r)), replace=False)
    Xcat = np.vstack([Xn_r, Xm_r[sub]])
    lab = np.concatenate([np.zeros(len(Xn_r), int), np.ones(len(sub), int)])
    cell_res = M.run_methodology(Xcat, lab, seed=0)
    cell_rewired = cell_res["qvalue"] <= M.FDR_ALPHA

    rep.append("")
    rep.append(f"- cell-level permutation (pooled, ~{len(sub)+len(Xn_r)} cells as units): "
               f"**{int(cell_rewired.sum())}/{len(genes)}** genes 'rewired' (inflated null).")
    rep.append(f"- patient-level (7 malignant vs 3 normal donors per gene, exact MWU, BH<=0.10): "
               f"**{int(pat_rewired.sum())}/{len(genes)}** genes rewired.")
    rep.append("- the patient-level count is descriptive, not a calibrated estimate: it moves from 0 to 507 "
               "with reference size and depth, and is 0 after removing the unit-level shift (D01).")

    # Which curated programs the patient-level rewired genes fall into.
    rep.append("")
    rep.append("### Patient-level rewired genes by curated program")
    rewired_syms = set(genes[pat_rewired])
    for mod, gene_set in PROGRAMS.items():
        hit = sorted(rewired_syms & gene_set)
        if hit:
            rep.append(f"- **{mod}** ({len(hit)}): {', '.join(hit)}")

    out = pd.DataFrame({"gene": genes, "patient_level_p": pat_p,
                        "patient_level_q": pat_q, "patient_level_rewired": pat_rewired,
                        "cell_level_rewired": cell_rewired,
                        "mean_malig_rewiring": R_malig.mean(0),
                        "mean_norm_rewiring": R_norm.mean(0)})
    out.sort_values("patient_level_q").to_csv(
        OUT / "scrna_patient_level_genes.csv", index=False)
    pd.DataFrame(coh_rows).to_csv(OUT / "scrna_patient_level_coherence.csv", index=False)

    (OUT / "scrna_patient_level_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"\n[wrote] {OUT/'scrna_patient_level_report.md'}")
    print(f"[wrote] {OUT/'scrna_patient_level_genes.csv'}")
    print(f"[wrote] {OUT/'scrna_patient_level_coherence.csv'}")


if __name__ == "__main__":
    import argparse
    _parser = argparse.ArgumentParser()
    _parser.add_argument("--output-dir", type=Path, default=ART)
    OUT = _parser.parse_args().output_dir
    OUT.mkdir(parents=True, exist_ok=True)
    main()
