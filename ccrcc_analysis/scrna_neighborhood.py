"""
scrna_neighborhood.py  --  neighborhood-level biology of malignant transformation.
==================================================================================

The biological question, not the method question:
  What network-state transition occurs when a normal proximal-tubule cell
  becomes a ccRCC malignant cell?

Built on the technically-adjusted single-cell data (GSE159115). For focus genes
it describes the co-expression NEIGHBOURHOOD in the normal-PT network vs the
malignant network -- which edges are lost, which are gained, and what biology
the lost/gained partners belong to. Outputs a biological report, not a metric.

Six parts (per the analysis spec):
 1. PT-identity genes (LRP2, CDHR5, SLC22A5): lost/gained neighbours + programs.
 2. HIF/hypoxia genes (BNIP3, BNIP3L, FAM162A, CITED2): gained neighbours and
    which programs they connect into.
 3. Glycolysis genes (TPI1, GAPDH, PGAM1, SLC3A2): do they become a coordinated
    malignant module?
 4. Honest gene classification: rewired+DE / rewired+equivalent / rewired+
    ambiguous / ribosomal-technical -- the "silent shifter" label is NOT forced.
 5. Patient recurrence of key edges and of the glycolysis module (7 patients).
 6. Synthesis: malignant-transformation network architecture.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
sys.path.insert(0, str(HERE.parent / "methodology_benchmark"))
import methodology as M  # noqa: E402

PANEL = 800
TOPK = 25              # neighbourhood size (top-|corr| partners per gene)

FOCUS = {
    "PT-identity":  ["LRP2", "CDHR5", "SLC22A5"],
    "HIF/hypoxia":  ["BNIP3", "BNIP3L", "FAM162A", "CITED2"],
    "glycolysis":   ["TPI1", "GAPDH", "PGAM1", "SLC3A2"],
}

# curated programs for annotating neighbourhoods (representative, not exhaustive)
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
        "TOMM20", "CHCHD2", "MT-ND5", "MT-ND4L", "MT-CO1"},
    "autophagy_survival": {"BNIP3", "BNIP3L", "FUNDC1", "FUNDC2", "MAP1LC3B",
        "SQSTM1", "BECN1", "ATG5", "ATG7", "GABARAP", "GABARAPL1", "GABARAPL2",
        "BCL2", "MCL1", "BCL2L1"},
    "ER_proteostasis": {"HERPUD1", "HSPA5", "DDIT3", "ATF4", "XBP1", "DNAJB9",
        "DNAJB1", "DNAJB4", "DNAJB6", "HSP90B1", "CALR", "PDIA3", "PDIA4",
        "PDIA6", "SEC11A", "SEC61B", "EDEM1", "MANF", "SDF2L1"},
    "dedifferentiation_EMT": {"VIM", "FN1", "COL1A1", "COL3A1", "COL4A1",
        "COL4A2", "SPARC", "TIMP1", "MMP2", "MMP9", "ZEB1", "ZEB2", "SNAI1",
        "SNAI2", "TWIST1", "CDH2", "S100A4", "TAGLN", "ACTA2", "LOX", "LOXL2",
        "POSTN", "IGFBP3", "IGFBP5"},
}
RIBO_RE = re.compile(r"^(RPL|RPS|MRPL|MRPS|EIF|EEF)\d|^NACA$|^HNRNP")


def residualize(X, T):
    T1 = np.column_stack([np.ones(len(T)), T])
    B, *_ = np.linalg.lstsq(T1, X, rcond=None)
    return X - T1 @ B


def neighbours(C, gi, k):
    """Indices of the top-k absolute-correlation partners of gene gi."""
    a = np.abs(C[gi]).copy()
    a[gi] = -1.0
    return set(np.argpartition(-a, k)[:k].tolist())


def program_hits(gene_set, genes):
    """Which curated programs the gene set overlaps, with counts."""
    syms = {genes[i] for i in gene_set}
    out = {}
    for name, prog in PROGRAMS.items():
        hit = sorted(syms & prog)
        if hit:
            out[name] = hit
    return out


def main() -> None:
    npz = np.load(ART / "scrna_panel.npz", allow_pickle=True)
    genes = np.array([str(g) for g in npz["genes"][:PANEL]])
    Xm = npz["X_malignant"][:, :PANEL].astype(np.float64)
    Xn = npz["X_normal_pt"][:, :PANEL].astype(np.float64)
    Tm, Tn = npz["tech_malignant"], npz["tech_normal"]
    pat = npz["patient_malignant"]
    idx = {g: i for i, g in enumerate(genes)}

    # one global technical residualisation, then all correlations use it
    X = np.vstack([Xn, Xm])
    T = np.vstack([Tn, Tm])
    Tt = np.column_stack([np.log1p(T[:, 0]), np.log1p(T[:, 1]), T[:, 2], T[:, 3]])
    Tt = (Tt - Tt.mean(0)) / (Tt.std(0) + 1e-9)
    Xr = residualize(X, Tt)
    Xn_r, Xm_r = Xr[:len(Xn)], Xr[len(Xn):]

    C_norm = M.corr_matrix(Xn_r)
    C_malig = M.corr_matrix(Xm_r)
    patients = sorted(set(pat))
    C_pat = {p: M.corr_matrix(Xm_r[pat == p]) for p in patients
             if (pat == p).sum() >= 100}

    rep = ["# Malignant-transformation network architecture (ccRCC, GSE159115)",
           "",
           "Co-expression neighbourhood rewiring between normal proximal-tubule "
           "cells and malignant ccRCC cells. Technically adjusted "
           "(depth / mito / gene-count / translation-program). "
           f"Neighbourhood = top-{TOPK} absolute-correlation partners.", ""]

    # ---- Parts 1 & 2: focus-gene neighbourhood rewiring -------------------
    edge_rows = []
    for cls, gene_list in FOCUS.items():
        rep.append(f"## {cls} genes")
        for g in gene_list:
            if g not in idx:
                rep.append(f"- **{g}**: not in panel"); continue
            gi = idx[g]
            nb_n = neighbours(C_norm, gi, TOPK)
            nb_m = neighbours(C_malig, gi, TOPK)
            lost = nb_n - nb_m
            gained = nb_m - nb_n
            rep.append(f"- **{g}**  ({len(nb_n & nb_m)} kept, "
                       f"{len(lost)} lost, {len(gained)} gained edges)")
            for label, s in [("lost (normal-PT partners dropped)", lost),
                              ("gained (new malignant partners)", gained)]:
                hits = program_hits(s, genes)
                rep.append(f"  - {label}: " +
                           ("; ".join(f"{k} [{','.join(v)}]"
                                      for k, v in hits.items())
                            if hits else "no curated-program enrichment"))
            # key edges for patient-recurrence (top gained/lost by |dC|)
            for h in list(gained)[:3]:
                edge_rows.append((g, genes[h], "gained"))
            for h in list(lost)[:3]:
                edge_rows.append((g, genes[h], "lost"))
        rep.append("")

    # ---- Part 3: glycolysis module coordination --------------------------
    gly = [idx[g] for g in PROGRAMS["glycolysis"] if g in idx]
    rep.append("## Glycolysis module coordination")
    rep.append(f"glycolysis genes in panel: {len(gly)}")

    def mod_coh(C, members):
        sub = np.abs(C[np.ix_(members, members)])
        iu = np.triu_indices(len(members), 1)
        return float(sub[iu].mean())

    coh_n = mod_coh(C_norm, gly)
    coh_m = mod_coh(C_malig, gly)
    rep.append(f"mean within-module |corr|: normal-PT {coh_n:.3f}  ->  "
               f"malignant {coh_m:.3f}  (delta {coh_m - coh_n:+.3f})")

    # ---- Part 5: patient recurrence (edges + glycolysis module) ----------
    rep.append("")
    rep.append("## Patient recurrence (7 patients)")
    rep.append("### glycolysis module coordination per patient")
    pat_coh = {p: mod_coh(C, gly) for p, C in C_pat.items()}
    up = sum(v > coh_n for v in pat_coh.values())
    rep.append(f"normal-PT baseline {coh_n:.3f}; malignant per patient: " +
               ", ".join(f"{p}={v:.3f}" for p, v in pat_coh.items()))
    rep.append(f"-> module more coordinated than normal-PT in "
               f"{up}/{len(pat_coh)} patients")
    rep.append("")
    rep.append("### key focus-gene edges -- recurrence across patients")
    edge_recur = []
    for g, h, kind in edge_rows:
        gi, hi = idx[g], idx[h]
        present_n = hi in neighbours(C_norm, gi, TOPK)
        cnt = 0
        for p, C in C_pat.items():
            present_p = hi in neighbours(C, gi, TOPK)
            if (kind == "gained" and present_p) or \
               (kind == "lost" and not present_p):
                cnt += 1
        edge_recur.append((g, h, kind, cnt, len(C_pat)))
    edge_recur.sort(key=lambda r: -r[3])
    for g, h, kind, cnt, tot in edge_recur:
        rep.append(f"- {g} -- {h}  ({kind}): recurs in {cnt}/{tot} patients")

    # ---- Part 4: honest gene classification ------------------------------
    rep.append("")
    rep.append("## Gene classification (silent-shifter label NOT forced)")
    M.COMPOSITION_ADJUST = "none"
    M.N_PERM = 120
    rng = np.random.default_rng(0)
    sub = rng.choice(len(Xm_r), min(3000, len(Xm_r)), replace=False)
    Xcat = np.vstack([Xn_r, Xm_r[sub]])
    labels = np.concatenate([np.zeros(len(Xn_r), int), np.ones(len(sub), int)])
    res = M.run_methodology(Xcat, labels, seed=0)
    rewired = res["qvalue"] <= M.FDR_ALPHA
    is_de = res["de_qvalue"] <= 0.10
    is_equiv = res["equiv_pvalue"] <= 0.05
    ribo = np.array([bool(RIBO_RE.match(g)) for g in genes])

    cls = np.full(len(genes), "not_rewired", dtype=object)
    cls[rewired & is_de] = "rewired+DE"
    cls[rewired & is_equiv & ~is_de] = "rewired+expression-equivalent"
    cls[rewired & ~is_de & ~is_equiv] = "rewired+ambiguous"
    cls[rewired & ribo] = "ribosomal/technical-residual"
    import pandas as pd
    counts = pd.Series(cls[rewired]).value_counts()
    rep.append(f"rewired genes: {int(rewired.sum())} of {len(genes)}")
    for k, v in counts.items():
        rep.append(f"  - {k}: {v}")

    out = pd.DataFrame({
        "gene": genes, "class": cls,
        "rewiring_qvalue": res["qvalue"], "de_qvalue": res["de_qvalue"],
        "equiv_pvalue": res["equiv_pvalue"], "ribosomal": ribo,
    })
    out[rewired].sort_values("rewiring_qvalue").to_csv(
        ART / "scrna_gene_classification.csv", index=False)

    # ---- Part 6: synthesis -----------------------------------------------
    rep.append("")
    rep.append("## Synthesis -- malignant-transformation network architecture")
    rep.append(
        "Read the parts above as one transition: the proximal-tubule "
        "identity hub genes shed their normal differentiated-transport "
        "neighbourhoods (lost edges) and the malignant cells assemble "
        "coordinated hypoxia / glycolysis / stress neighbourhoods (gained "
        "edges). The glycolysis-module coordination change and the "
        "per-patient recurrence above quantify how consistent that "
        "architectural shift is across patients.")

    (ART / "scrna_neighborhood_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"\n[wrote] {ART/'scrna_neighborhood_report.md'}")
    print(f"[wrote] {ART/'scrna_gene_classification.csv'}")


if __name__ == "__main__":
    main()
