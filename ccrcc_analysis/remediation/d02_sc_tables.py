"""D02: donor-by-cell-type pseudobulk tables from GSE159115 raw counts (single-cell data only).

Writes linear CP10K means and detection fractions per donor and annotated cell type. This module
reads only GSE159115 files. It never opens TCGA, CPTAC, outcome, or PT-score tables.
    .venv/bin/python ccrcc_analysis/remediation/d02_sc_tables.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import SCRNA, outdir, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import sc_raw  # noqa: E402

OUT = outdir("d02_scrna_tables")


def main():
    annotation = sc_raw.load_annotations()
    annotation = annotation[~annotation.anno.isin(["ua", "unknown"])].reset_index(drop=True)
    counts, aligned, symbols = sc_raw.load_counts(annotation)
    norm = sc_raw.cp10k(counts)
    detected = (counts > 0).astype(np.float64)
    keys = aligned[["dataset", "patient", "anno"]].astype(str).agg("|".join, axis=1).to_numpy()
    unique = sorted(set(keys))
    means = np.zeros((len(unique), counts.shape[1]), np.float32)
    fracs = np.zeros((len(unique), counts.shape[1]), np.float32)
    meta = []
    for row, key in enumerate(unique):
        idx = np.flatnonzero(keys == key)
        means[row] = np.asarray(norm[idx].mean(axis=0)).ravel()
        fracs[row] = np.asarray(detected[idx].mean(axis=0)).ravel()
        dataset, patient, anno = key.split("|")
        meta.append(dict(group=key, dataset=dataset, patient=patient, anno=anno, cells=len(idx),
                         median_umi=float(np.median(aligned.total_UMI.to_numpy()[idx]))))
    pd.DataFrame(meta).to_csv(OUT / "pseudobulk_meta.csv", index=False)
    np.savez_compressed(OUT / "pseudobulk_cp10k.npz", groups=np.array(unique), genes=symbols,
                        mean_cp10k=means, detect_frac=fracs)
    write_readme(OUT, ".venv/bin/python ccrcc_analysis/remediation/d02_sc_tables.py", "none (deterministic)",
                 [SCRNA / "GSE159115_normal_anno.csv.gz", SCRNA / "GSE159115_ccRCC_anno.csv.gz",
                  SCRNA / "GSE159115_RAW.tar"],
                 purpose="Donor by cell type mean CP10K and detection fraction; input to D02 gene selection, "
                         "the single-cell PT analysis, and the NNLS reference.",
                 notes="Cells annotated ua or unknown are excluded. chRCC sample SS_2016 is not used.")
    print(pd.DataFrame(meta).groupby(["dataset", "anno"]).agg(donors=("patient", "nunique"), cells=("cells", "sum")).to_string())


if __name__ == "__main__":
    main()
