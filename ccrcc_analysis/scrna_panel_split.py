"""Panel-selection circularity check (concern 5).

Two arguments that the single-cell findings are not artifacts of selecting genes
by pooled variance:

  1. Module tests use curated gene sets, but only the members inside the variance panel.
     They are therefore conditional on the panel (10 of 21 glycolysis genes; see D19).
  2. For the genome-wide patient-level rewired fraction, we split cells into a
     SELECTION half (choose the variable panel) and a disjoint INFERENCE half
     (test rewiring). If the fraction on held-out cells matches the naive
     same-cells fraction, the panel selection is not manufacturing the signal.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
OUT = ART  # replaced by --output-dir
sys.path.insert(0, str(HERE.parent / "methodology_benchmark"))
sys.path.insert(0, str(HERE / "remediation"))
import methodology as M  # noqa: E402
import sc_reference as SR  # noqa: E402

GLYCOLYSIS = ["HK1", "HK2", "GPI", "PFKL", "PFKP", "ALDOA", "ALDOC", "TPI1",
              "GAPDH", "PGK1", "PGAM1", "ENO1", "PKM", "LDHA", "SLC2A1", "SLC16A3"]
K = 800
MIN_CELLS = 100


def residualize(X, T):
    T1 = np.column_stack([np.ones(len(T)), T])
    return X - T1 @ np.linalg.lstsq(T1, X, rcond=None)[0]


def half_mask(pat, rng):
    A = np.zeros(len(pat), bool)
    for p in np.unique(pat):
        idx = np.where(pat == p)[0]
        A[rng.choice(idx, len(idx) // 2, replace=False)] = True
    return A


def patient_rewired_fraction(Xn_r, Xm_r, pn, pm, gene_idx, reference_mode="leave_self_out"):
    """Patient-level rewired fraction over a given gene-index subset."""
    Xn_s, Xm_s = Xn_r[:, gene_idx], Xm_r[:, gene_idx]
    mu = [p for p in np.unique(pm) if (pm == p).sum() >= MIN_CELLS]
    nu = [d for d in np.unique(pn) if (pn == d).sum() >= MIN_CELLS]
    skel = M.build_skeleton(M.corr_matrix(np.vstack([Xn_s, Xm_s])), 120)
    # Own donor excluded from every unit's reference (D01). Pass reference_mode="self_inclusive" only to reproduce the old value.
    Rm, Rn, _, _ = SR.rewiring_matrix(Xm_s, pm, Xn_s, pn, skel, malignant_mode=reference_mode, normal_mode=reference_mode, min_cells=MIN_CELLS)
    p = np.array([stats.mannwhitneyu(Rm[:, g], Rn[:, g], alternative="greater",
                  method="exact").pvalue for g in range(len(gene_idx))])
    return float((M.bh_fdr(p) <= 0.10).mean()), mu, nu


def glyco_coord_mwu(Xn_r, Xm_r, pn, pm, genes):
    members = [i for i, g in enumerate(genes) if g in set(GLYCOLYSIS)]
    iu = np.triu_indices(len(members), 1)
    def coh(C): return float(np.abs(C[np.ix_(members, members)])[iu].mean())
    mu = [p for p in np.unique(pm) if (pm == p).sum() >= MIN_CELLS]
    nu = [d for d in np.unique(pn) if (pn == d).sum() >= MIN_CELLS]
    mv = [coh(M.corr_matrix(Xm_r[pm == p])) for p in mu]
    nv = [coh(M.corr_matrix(Xn_r[pn == d])) for d in nu]
    p = stats.mannwhitneyu(mv, nv, alternative="greater", method="exact").pvalue
    return np.mean(nv), np.mean(mv), float(p)


def main():
    npz = np.load(ART / "scrna_panel.npz", allow_pickle=True)
    genes_all = np.array([str(g) for g in npz["genes"]])
    Xm = npz["X_malignant"].astype(np.float64)
    Xn = npz["X_normal_pt"].astype(np.float64)
    Tm, Tn = npz["tech_malignant"], npz["tech_normal"]
    pm = np.array([str(p) for p in npz["patient_malignant"]])
    pn = np.array([str(p) for p in npz["patient_normal"]])

    X = np.vstack([Xn, Xm]); T = np.vstack([Tn, Tm])
    Tt = np.column_stack([np.log1p(T[:, 0]), np.log1p(T[:, 1]), T[:, 2], T[:, 3]])
    Tt = (Tt - Tt.mean(0)) / (Tt.std(0) + 1e-9)
    Xr = residualize(X, Tt)
    Xn_r, Xm_r = Xr[:len(Xn)], Xr[len(Xn):]

    rng = np.random.default_rng(0)
    An, Am = half_mask(pn, rng), half_mask(pm, rng)

    # Selection half -> choose top-K variable genes; inference half -> test.
    Xsel = np.vstack([Xn_r[An], Xm_r[Am]])
    var = Xsel.var(0)
    sel_idx = np.argsort(-var)[:K]

    rep = ["# Panel-selection circularity check (concern 5)", ""]

    # (1) a-priori glycolysis coordination on full data and on held-out inference half
    n0, m0, p0 = glyco_coord_mwu(Xn_r, Xm_r, pn, pm, genes_all)
    nI, mI, pI = glyco_coord_mwu(Xn_r[~An], Xm_r[~Am], pn[~An], pm[~Am], genes_all)
    rep.append("## Curated glycolysis coordination, restricted to genes inside the variance panel")
    rep.append(f"- full data:           normal {n0:.3f} -> malignant {m0:.3f}, MWU p={p0:.4f}")
    rep.append(f"- inference half only:  normal {nI:.3f} -> malignant {mI:.3f}, MWU p={pI:.4f}")
    rep.append("- the gene list is curated but this test uses only its members inside the variance panel, "
               "so it depends on that panel; all-gene and depth-matched versions are in the D19 output.")

    # (2) genome-wide patient-level rewired fraction: naive vs split selection
    naive_idx = np.argsort(-Xr.var(0))[:K]
    frac_naive, mu, nu = patient_rewired_fraction(Xn_r, Xm_r, pn, pm, naive_idx)
    frac_split, _, _ = patient_rewired_fraction(Xn_r[~An], Xm_r[~Am], pn[~An], pm[~Am], sel_idx)
    rep.append("")
    rep.append("## Genome-wide patient-level rewired fraction: naive vs selection/inference split")
    rep.append(f"- naive (select & test on all cells):              {frac_naive:.3f}")
    rep.append(f"- split (select on half A, test on disjoint half B): {frac_split:.3f}")
    rep.append(f"- units: {len(mu)} malignant patients, {len(nu)} normal donors.")
    rep.append("- a similar fraction under an honest selection/inference split indicates "
               "the panel selection is not what creates the rewiring signal (concern 5).")

    (OUT / "scrna_panel_split_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"\n[wrote] {OUT/'scrna_panel_split_report.md'}")


if __name__ == "__main__":
    import argparse
    _parser = argparse.ArgumentParser()
    _parser.add_argument("--output-dir", type=Path, default=ART)
    OUT = _parser.parse_args().output_dir
    OUT.mkdir(parents=True, exist_ok=True)
    main()
