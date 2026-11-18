"""Whole-transcriptome TCGA-KIRC and CPTAC access for the remediation, with a local cache.

The TCGA loader keeps the repository's rule of first symbol occurrence and one tumor per patient,
so module scores match the frozen labels exactly (checked in tests/test_remediation.py).
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, CPTAC, OUT_ROOT, TCGA  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

CACHE = OUT_ROOT / "_cache"


def _store(path, frame):
    CACHE.mkdir(parents=True, exist_ok=True)
    (CACHE / ".gitignore").write_text("*\n")
    np.savez_compressed(path, X=frame.to_numpy(np.float32), samples=frame.index.to_numpy(str),
                        genes=frame.columns.to_numpy(str))


def _restore(path):
    data = np.load(path, allow_pickle=False)
    return pd.DataFrame(data["X"], index=data["samples"], columns=data["genes"])


def tcga_log2_all() -> pd.DataFrame:
    """Samples by symbols, log2(TPM+1) as distributed, tumors and normals in samples.csv."""
    path = CACHE / "tcga_log2tpm.npz"
    if path.exists():
        return _restore(path)
    pm = pd.read_csv(TCGA / "gencode.v36.annotation.gtf.gene.probemap", sep="\t")
    ens2sym = dict(zip(pm["id"].str.split(".").str[0], pm["gene"]))
    frame = pd.read_csv(TCGA / "TCGA-KIRC.star_tpm.tsv.gz", sep="\t", index_col=0)
    frame.index = [g.split(".")[0] for g in frame.index]
    frame = frame[frame.index.isin(ens2sym)]
    frame.index = [ens2sym[e] for e in frame.index]
    frame = frame[~frame.index.duplicated(keep="first")]
    expr = frame.T
    meta = pd.read_csv(ART / "samples.csv")
    expr = expr.loc[[b for b in expr.index if b in set(meta.barcode)]]
    _store(path, expr)
    return expr.astype(np.float32)


def tcga_split():
    """Return (tumors indexed by patient, normals indexed by barcode), both log2(TPM+1)."""
    expr = tcga_log2_all()
    meta = pd.read_csv(ART / "samples.csv").set_index("barcode")
    tumor = expr.loc[[b for b in expr.index if meta.loc[b, "sample_type"] == "tumor"]].copy()
    tumor["patient"] = ["-".join(b.split("-")[:3]) for b in tumor.index]
    tumor = tumor.drop_duplicates("patient").set_index("patient")
    normal = expr.loc[[b for b in expr.index if meta.loc[b, "sample_type"] == "normal"]].copy()
    return tumor, normal


def cptac_all() -> pd.DataFrame:
    path = CACHE / "cptac_rna.npz"
    if path.exists():
        return _restore(path)
    frame = pd.read_csv(CPTAC / "transcriptomics.csv", index_col=0, low_memory=False)
    frame = frame.loc[~frame.index.astype(str).isin(["Database_ID", "Patient_ID"])]
    frame = frame.apply(pd.to_numeric, errors="coerce")
    frame = frame.loc[:, ~frame.columns.duplicated()]
    _store(path, frame)
    return frame.astype(np.float32)


def cptac_split():
    """Return (tumors, normals) with `.N` rows as normals, in the file's scale."""
    frame = cptac_all()
    names = frame.index.astype(str)
    return frame.loc[~names.str.endswith(".N")], frame.loc[names.str.endswith(".N")]
