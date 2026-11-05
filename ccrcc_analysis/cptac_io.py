"""Shared CPTAC assay loader: tumor samples only, before any normalization."""
from pathlib import Path
import pandas as pd

CPTAC = Path(__file__).resolve().parents[1] / "ccrcc_data" / "cptac_ccrcc"


def tumor_rows(frame):
    names = frame.index.astype(str)
    result = frame.loc[~names.str.endswith(".N") & ~names.isin(["Database_ID", "Patient_ID"])].copy()
    if not result.index.is_unique:
        raise ValueError("Duplicate CPTAC tumor sample identifiers")
    return result.apply(pd.to_numeric, errors="coerce")


def load_omic(filename, genes, root=CPTAC):
    columns = pd.read_csv(Path(root) / filename, nrows=0).columns
    present = [gene for gene in genes if gene in columns]
    frame = pd.read_csv(Path(root) / filename, usecols=[columns[0]] + present, index_col=0)
    return tumor_rows(frame), present
