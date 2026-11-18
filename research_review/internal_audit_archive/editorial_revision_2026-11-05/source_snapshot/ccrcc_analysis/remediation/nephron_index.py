"""Non-PT nephron index and linear-scale mixing helpers (defect D02)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, sha256  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

FROZEN = OUT_ROOT / "d02a_nephron_index" / "frozen_nephron_genes.json"
FROZEN_SHA256 = "3bd106cae29be42b9e1af2fb60429c378dfe924e24e02569e2abfa69a4a9aa3d"


def frozen_genes() -> dict:
    digest = sha256(FROZEN)
    if digest != FROZEN_SHA256:
        raise ValueError(f"Frozen nephron list changed: {digest}")
    return json.loads(FROZEN.read_text())["genes"]


def all_frozen_genes() -> list[str]:
    return sorted({g for genes in frozen_genes().values() for g in genes})


def load_cohort(name: str) -> dict:
    """Linear TPM and log2(TPM+1) for tumors and adjacent normals.

    TCGA is distributed as log2(TPM+1). The CPTAC file is linear with per-sample totals near 500,000,
    so it is rescaled to totals of 1e6 before logging. The rescale uses all columns.
    """
    import bulk_io as B
    if name == "TCGA":
        tumor_log, normal_log = B.tcga_split()
        tumor_tpm = np.power(2.0, tumor_log.astype(np.float64)) - 1
        normal_tpm = np.power(2.0, normal_log.astype(np.float64)) - 1
    elif name == "CPTAC":
        tumor_raw, normal_raw = B.cptac_split()
        tumor_tpm = tumor_raw.astype(np.float64).div(tumor_raw.sum(axis=1), axis=0) * 1e6
        normal_tpm = normal_raw.astype(np.float64).div(normal_raw.sum(axis=1), axis=0) * 1e6
        tumor_log, normal_log = np.log2(tumor_tpm + 1), np.log2(normal_tpm + 1)
    else:
        raise ValueError(name)
    return dict(name=name, tumor_tpm=tumor_tpm, normal_tpm=normal_tpm, tumor_log=tumor_log, normal_log=normal_log)


def z_index(log_values: pd.DataFrame, genes, reference: pd.DataFrame | None = None) -> pd.Series:
    """Mean of per-gene z-scores; means and SDs come from `reference` (by default the input)."""
    reference = log_values if reference is None else reference
    mean, sd = reference[genes].mean(0), reference[genes].std(0) + 1e-9
    return ((log_values[genes] - mean) / sd).mean(axis=1)


def anchors(tumor_tpm: pd.DataFrame, normal_tpm: pd.DataFrame, genes, background_quantile=0.05):
    normal = normal_tpm[genes].median(0)
    background = tumor_tpm[genes].quantile(background_quantile)
    return normal, np.minimum(background, normal * 0.5)


def f_hat_median(tpm: pd.DataFrame, normal: pd.Series, background: pd.Series) -> pd.Series:
    ratio = (tpm[normal.index] - background).clip(lower=0).div(normal - background)
    return ratio.median(axis=1)


def f_hat_pooled(tpm: pd.DataFrame, normal: pd.Series, background: pd.Series) -> pd.Series:
    excess = (tpm[normal.index] - background).clip(lower=0).sum(axis=1)
    return excess / (normal - background).sum()


def mix(tumor_values: np.ndarray, normal_values: np.ndarray, fraction) -> np.ndarray:
    """Linear-scale mixture: fraction of normal plus the remainder of tumor."""
    return fraction * normal_values + (1 - fraction) * tumor_values


def subtract_benign(tpm: pd.DataFrame, normal: pd.Series, fraction: pd.Series) -> pd.DataFrame:
    """Linear-scale removal of a benign fraction, bounded at zero, renormalized to the tumor remainder."""
    cols = normal.index
    frac = fraction.reindex(tpm.index).clip(0, 0.95).to_numpy()[:, None]
    corrected = (tpm[cols].to_numpy() - frac * normal.to_numpy()[None, :]) / (1 - frac)
    return pd.DataFrame(np.clip(corrected, 0, None), index=tpm.index, columns=cols)


def cortical_normals(normal_tpm: pd.DataFrame) -> pd.Index:
    """Post hoc anchor: normals with DCT signal and no tumor marker. PT genes do not enter the rule."""
    return normal_tpm.index[(normal_tpm["SLC12A3"] >= 100) & (normal_tpm["CA9"] < 20)]


def f_consensus(tpm: pd.DataFrame, normal: pd.Series, background: pd.Series, segments: dict) -> pd.Series:
    """Median across segments of the median gene ratio within each segment."""
    ratio = (tpm[normal.index] - background).clip(lower=0).div(normal - background)
    per_segment = pd.DataFrame({name: ratio[genes].median(axis=1) for name, genes in segments.items()})
    return per_segment.median(axis=1)


def phenotype_flag(tpm: pd.DataFrame) -> pd.Series:
    """Tumor-labelled samples lacking both ccRCC-high HIF targets."""
    return (tpm["CA9"] < 20) & (tpm["NDUFA4L2"] < 100)
