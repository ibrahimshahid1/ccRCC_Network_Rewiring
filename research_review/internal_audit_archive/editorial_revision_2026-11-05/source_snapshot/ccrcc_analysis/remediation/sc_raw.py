"""Raw GSE159115 count access with the published cell annotations."""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import SCRNA  # noqa: E402

import h5py  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402


def read_10x_h5(path):
    with h5py.File(path, "r") as handle:
        group = handle[list(handle.keys())[0]]
        matrix = sp.csc_matrix((group["data"][:], group["indices"][:], group["indptr"][:]),
                               shape=tuple(group["shape"][:]))
        barcodes = [b.decode() for b in group["barcodes"][:]]
        symbols = np.array([s.decode() for s in group["gene_names"][:]])
    return matrix.T.tocsr(), barcodes, symbols


def sample_id(name: str) -> str:
    return name.split("_filtered")[0].split("_", 1)[1]


def load_annotations() -> pd.DataFrame:
    frames = []
    for dataset in ("normal", "ccRCC"):
        frame = pd.read_csv(SCRNA / f"GSE159115_{dataset}_anno.csv.gz")
        frame["dataset"] = dataset
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def load_counts(annotation: pd.DataFrame):
    """Return (csr cells x genes, annotation aligned to rows, symbols) for the requested cells."""
    wanted = {cell: i for i, cell in enumerate(annotation["cell"])}
    rows, order, symbols0 = [], [], None
    for path in sorted((SCRNA / "h5").glob("*.h5")):
        sid = sample_id(path.name)
        counts, barcodes, symbols = read_10x_h5(path)
        if symbols0 is None:
            symbols0 = symbols
        elif not np.array_equal(symbols0, symbols):
            raise ValueError("Gene order differs between samples")
        keep = [(i, wanted[f"{sid}_{bc}"]) for i, bc in enumerate(barcodes) if f"{sid}_{bc}" in wanted]
        if keep:
            rows.append(counts[[k[0] for k in keep]])
            order.extend(k[1] for k in keep)
    matrix = sp.vstack(rows).tocsr().astype(np.float64)
    aligned = annotation.iloc[order].reset_index(drop=True)
    return matrix, aligned, symbols0


def cp10k(counts) -> sp.csr_matrix:
    lib = np.asarray(counts.sum(axis=1)).ravel()
    lib[lib == 0] = 1.0
    return sp.diags(1e4 / lib).dot(counts).tocsr()


def thin_counts(counts, depth, rng):
    """Binomially thin each cell to about `depth` total counts; cells below depth are unchanged."""
    lib = np.asarray(counts.sum(axis=1)).ravel()
    prob = np.minimum(1.0, depth / np.maximum(lib, 1.0))
    coo = counts.tocoo()
    data = rng.binomial(coo.data.astype(np.int64), prob[coo.row])
    thinned = sp.csr_matrix((data.astype(np.float64), (coo.row, coo.col)), shape=counts.shape)
    thinned.eliminate_zeros()
    return thinned


RIBO = re.compile(r"^(RPL|RPS|MRPL|MRPS)\d")


def ribosomal_mask(symbols) -> np.ndarray:
    return np.array([bool(RIBO.match(str(s))) for s in symbols])
