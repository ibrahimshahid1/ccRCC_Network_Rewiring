"""Versioned input contracts shared by extraction, training and evaluation."""
from __future__ import annotations

import hashlib
import os
from pathlib import Path
import numpy as np

FROZEN_LABEL_SHA256 = "c4d705b7295fa1704f6fcdea12a7b2ee3debc0d5fe433dff200c034dd3f4bc15"


def file_sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_labels(path):
    actual = file_sha256(path)
    if actual != FROZEN_LABEL_SHA256:
        raise ValueError(f"Frozen v1 label hash changed: {actual}")
    return actual


def validate_bag(path, row=None, expected_dim=1024):
    """Read every value. Legacy bags are usable but their missing provenance stays explicit."""
    import h5py
    with h5py.File(path, "r") as bag:
        if not {"emb", "coords"} <= set(bag):
            raise ValueError(f"{path}: missing emb/coords")
        emb, coords = bag["emb"][:], bag["coords"][:]
        attrs = dict(bag.attrs)
    if emb.ndim != 2 or not len(emb) or emb.shape[1] != expected_dim:
        raise ValueError(f"{path}: invalid embedding shape {emb.shape}")
    if emb.dtype != np.float32 or not np.isfinite(emb).all():
        raise ValueError(f"{path}: embeddings must be finite float32")
    if coords.shape != (len(emb), 2) or not np.issubdtype(coords.dtype, np.integer):
        raise ValueError(f"{path}: invalid coordinate shape/type")
    if (coords < 0).any() or len(np.unique(coords, axis=0)) != len(coords):
        raise ValueError(f"{path}: negative or duplicate coordinates")
    if np.all(emb == 0, axis=1).any() or float(emb.std()) == 0:
        raise ValueError(f"{path}: empty/constant feature vectors")
    if row is not None:
        for key in ("file_id", "file_name"):
            if str(attrs.get(key, "")) != str(getattr(row, key)):
                raise ValueError(f"{path}: {key} disagrees with manifest")
    mpp = float(attrs.get("mpp", np.nan))
    if not np.isfinite(mpp) or not 0.1 <= mpp <= 1.0:
        raise ValueError(f"{path}: invalid MPP {mpp}")
    missing = [key for key in ("encoder_revision", "weights_sha256", "manifest_sha256",
                               "input_md5", "qc_version", "environment_json")
               if not attrs.get(key)]
    return emb, coords, attrs, missing


def fsync_file(path):
    with open(path, "rb") as stream:
        os.fsync(stream.fileno())


def atomic_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + f".{os.getpid()}.tmp")
    try:
        with temp.open("x", encoding="utf-8") as stream:
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temp, path)
    finally:
        temp.unlink(missing_ok=True)
