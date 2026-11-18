"""Shared CPTAC assay loader: tumor samples only, before any normalization.

The transcriptomics file is linear (per-sample totals near 5e5). TCGA module scores are built from
log2(TPM+1), so RNA is rescaled to per-sample totals of 1e6 and logged here. Before this fix every CPTAC RNA
module z-scored the linear values (defect D30 in research_review/09_statistical_remediation).
"""
from pathlib import Path
import numpy as np
import pandas as pd

CPTAC = Path(__file__).resolve().parents[1] / "ccrcc_data" / "cptac_ccrcc"


def tumor_rows(frame):
    names = frame.index.astype(str)
    result = frame.loc[~names.str.endswith(".N") & ~names.isin(["Database_ID", "Patient_ID"])].copy()
    if not result.index.is_unique:
        raise ValueError("Duplicate CPTAC tumor sample identifiers")
    return result.apply(pd.to_numeric, errors="coerce")


def rna_totals(path):
    """Per-sample totals over every RNA column of the file."""
    whole = pd.read_csv(path, index_col=0, low_memory=False)
    whole = whole.loc[~whole.index.astype(str).isin(["Database_ID", "Patient_ID"])]
    return whole.apply(pd.to_numeric, errors="coerce").sum(axis=1)


def load_omic(filename, genes, root=CPTAC, rna_scale="log2_tpm"):
    path = Path(root) / filename
    columns = pd.read_csv(path, nrows=0).columns
    present = [gene for gene in genes if gene in columns]
    frame = pd.read_csv(path, usecols=[columns[0]] + present, index_col=0)
    result = tumor_rows(frame)
    if filename.startswith("transcriptomics") and rna_scale == "log2_tpm":
        totals = rna_totals(path).reindex(result.index)
        result = np.log2(result.div(totals, axis=0) * 1e6 + 1)
    elif rna_scale not in ("log2_tpm", "linear"):
        raise ValueError(f"Unknown RNA scale: {rna_scale}")
    return result, present
