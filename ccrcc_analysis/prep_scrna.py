"""
prep_scrna.py  --  build the single-cell analysis matrices (GSE159115, Bi et al.)
=================================================================================

Real single-cell ccRCC data. This is the route the bulk work could not take:
co-expression is computed WITHIN a pure cell population, so there is no cell
mixture and therefore no composition confound to adjust away.

It assembles two cell populations from the 10x data + the GEO annotations:
  * malignant   -- "Tumor"-annotated cells from the ccRCC samples (7 patients)
  * normal_pt   -- "PT-A" proximal-tubule cells from the normal-kidney samples
                   (proximal tubule is the cell of origin of ccRCC)

The downstream question is the co-expression network rewiring of malignant
transformation: which genes are rewired between the normal-PT and malignant
networks while their expression level is unchanged (single-cell silent
shifters).

Input  (downloaded by ccrcc_data/fetch_scrna_ccrcc.py):
    ccrcc_data/scrna/GSE159115/h5/*.h5            10x v2 filtered matrices
    ccrcc_data/scrna/GSE159115/GSE159115_ccRCC_anno.csv.gz
    ccrcc_data/scrna/GSE159115/GSE159115_normal_anno.csv.gz
Output:
    ccrcc_analysis/artifacts/scrna_panel.npz
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import h5py

HERE = Path(__file__).resolve().parent
SCRNA = HERE.parent / "ccrcc_data" / "scrna" / "GSE159115"
ART = HERE / "artifacts"

PANEL_SIZE = 1500
MIN_DETECT_FRAC = 0.10        # gene must be detected in >=10% of cells (each group)


def read_10x_h5(path: Path):
    """Read a CellRanger v2 filtered_gene_bc_matrices h5 -> (cells x genes CSR,
    barcodes, gene symbols)."""
    with h5py.File(path, "r") as f:
        g = f[list(f.keys())[0]]                       # genome group
        mat = sp.csc_matrix(
            (g["data"][:], g["indices"][:], g["indptr"][:]),
            shape=tuple(g["shape"][:]))                # genes x cells
        barcodes = [b.decode() for b in g["barcodes"][:]]
        symbols = np.array([s.decode() for s in g["gene_names"][:]])
    return mat.T.tocsr(), barcodes, symbols            # cells x genes


def sample_id(h5name: str) -> str:
    """'GSM4819725_SI_18854_filtered_..._h5.h5' -> 'SI_18854'."""
    return h5name.split("_filtered")[0].split("_", 1)[1]


def load_anno(fname: str) -> pd.DataFrame:
    with gzip.open(SCRNA / fname, "rt") as fh:
        return pd.read_csv(fh)


def main() -> None:
    ART.mkdir(parents=True, exist_ok=True)

    ccrcc = load_anno("GSE159115_ccRCC_anno.csv.gz")
    normal = load_anno("GSE159115_normal_anno.csv.gz")
    # cell -> (group, patient, total_UMI, no_genes, pct_MT)
    # the technical covariates are kept so the analysis can regress out the
    # per-cell library-size / depth confound.
    want = {}
    for df, grp in [(ccrcc[ccrcc["anno"] == "Tumor"], "malignant"),
                    (normal[normal["anno"] == "PT-A"], "normal_pt")]:
        for _, r in df.iterrows():
            want[r["cell"]] = (grp, r["patient"], float(r["total_UMI"]),
                               float(r["no_genes"]), float(r["pct_MT"]))
    print(f"[prep] target cells: malignant={sum(v[0]=='malignant' for v in want.values())}"
          f"  normal_pt={sum(v[0]=='normal_pt' for v in want.values())}")

    h5_files = sorted((SCRNA / "h5").glob("*.h5"))
    rows, groups, patients, tech, symbols0 = [], [], [], [], None
    for h5 in h5_files:
        sid = sample_id(h5.name)
        X, barcodes, symbols = read_10x_h5(h5)
        if symbols0 is None:
            symbols0 = symbols
        keep_idx, keep_grp, keep_pat, keep_tech = [], [], [], []
        for i, bc in enumerate(barcodes):
            cid = f"{sid}_{bc}"
            if cid in want:
                keep_idx.append(i)
                keep_grp.append(want[cid][0])
                keep_pat.append(want[cid][1])
                keep_tech.append(want[cid][2:5])       # total_UMI, no_genes, pct_MT
        if keep_idx:
            rows.append(X[keep_idx])
            groups += keep_grp
            patients += keep_pat
            tech += keep_tech
            print(f"[prep]   {sid}: kept {len(keep_idx)} cells")

    X = sp.vstack(rows).tocsr().astype(np.float32)     # cells x genes (counts)
    groups = np.array(groups)
    patients = np.array(patients)
    tech = np.array(tech, dtype=np.float64)            # (cells, 3)
    print(f"[prep] assembled {X.shape[0]} cells x {X.shape[1]} genes")

    # library-size normalise (counts per 10k) then log1p
    lib = np.asarray(X.sum(axis=1)).ravel()
    lib[lib == 0] = 1.0
    X = X.multiply(1e4 / lib[:, None]).tocsr()
    X.data = np.log1p(X.data)

    # per-cell translation-program score: mean expression over ribosomal-protein
    # genes (the global translation/cell-state axis). Saved as a 4th technical
    # covariate so the analysis can regress it out.
    ribo_mask = np.array([bool(re.match(r"^(RPL|RPS|MRPL|MRPS)\d", str(s)))
                          for s in symbols0])
    ribo = np.asarray(X[:, ribo_mask].mean(axis=1)).ravel()
    tech = np.column_stack([tech, ribo])               # (cells, 4)
    print(f"[prep] translation score from {int(ribo_mask.sum())} ribosomal genes")

    malig = groups == "malignant"
    norm = groups == "normal_pt"
    # gene panel: detected in >=MIN_DETECT_FRAC of cells in BOTH groups
    det_m = np.asarray((X[malig] > 0).mean(axis=0)).ravel()
    det_n = np.asarray((X[norm] > 0).mean(axis=0)).ravel()
    eligible = (det_m >= MIN_DETECT_FRAC) & (det_n >= MIN_DETECT_FRAC)
    # variance computed on the sparse matrix (avoids densifying 33k genes)
    mean = np.asarray(X.mean(axis=0)).ravel()
    meansq = np.asarray(X.multiply(X).mean(axis=0)).ravel()
    var = meansq - mean ** 2
    var[~eligible] = -1.0
    panel = np.argsort(var)[::-1][:PANEL_SIZE]
    print(f"[prep] panel: {len(panel)} genes (eligible {int(eligible.sum())})")

    Xp = X[:, panel].toarray()
    np.savez_compressed(
        ART / "scrna_panel.npz",
        X_malignant=Xp[malig],
        X_normal_pt=Xp[norm],
        patient_malignant=patients[malig],
        patient_normal=patients[norm],
        tech_malignant=tech[malig],          # total_UMI, no_genes, pct_MT
        tech_normal=tech[norm],
        genes=symbols0[panel],
    )
    print(f"[prep] wrote {ART/'scrna_panel.npz'}")
    print(f"[prep] malignant {malig.sum()} cells from "
          f"{len(set(patients[malig]))} patients; normal_pt {norm.sum()} cells")


if __name__ == "__main__":
    main()
