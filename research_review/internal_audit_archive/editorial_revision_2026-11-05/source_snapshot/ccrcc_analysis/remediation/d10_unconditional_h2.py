"""D04, D10: delta C with the image model refit inside every site bootstrap (ridge), so the interval includes image-model estimation.
    OMP_NUM_THREADS=1 .venv/bin/python ccrcc_analysis/remediation/d10_unconditional_h2.py --workers 3
"""
from __future__ import annotations

import argparse
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import XPS, outdir  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from lifelines.utils import concordance_index  # noqa: E402

import fast_ridge as FR  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
OUT = outdir("d04_h2_nested")
COV = ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"]
REPLICATES = 400
CONTRASTS = [("ridge image PT beyond clinical+ABSOLUTE", "img", "base"), ("RNA PT beyond clinical+ABSOLUTE", "rna", "base"), ("ridge image PT beyond RNA PT", "both", "rna"), ("RNA PT beyond ridge image PT", "both", "img")]
TERMS = {"base": [], "rna": ["rna_pt"], "img": ["img_pt"], "both": ["rna_pt", "img_pt"]}


def load():
    cache = np.load(XPS / "input_audit" / "mean_embeddings.npz", allow_pickle=False)
    X, patients = cache["X"].astype(np.float64), cache["patients"].astype(str)
    oof = pd.read_csv(XPS / "oof_abmil.csv", index_col=0).loc[patients]
    return X, oof


def replicate(seed):
    X, table = DATA
    rng = np.random.default_rng(seed)
    y = table["rna_pt_identity_no_fbp1"].to_numpy(float)
    groups = table.tss.to_numpy(str)
    sites = np.unique(groups)
    drawn = rng.choice(sites, len(sites))
    unique = np.unique(drawn)
    out_sites = np.setdiff1d(sites, unique)
    if len(unique) < 5 or not len(out_sites):
        return None
    rows = np.concatenate([np.flatnonzero(groups == s) for s in drawn])
    oob = np.flatnonzero(np.isin(groups, out_sites))
    Xb, yb, gb = X[rows], y[rows], groups[rows]
    while True:
        fold_of = {s: int(f) for s, f in zip(unique, rng.integers(0, 5, len(unique)))}
        if len(set(fold_of.values())) == 5:
            break
    fold = np.array([fold_of[g] for g in gb])
    score = np.full(len(rows), np.nan)
    for value in range(5):
        train, test = np.flatnonzero(fold != value), np.flatnonzero(fold == value)
        if len(np.unique(gb[train])) < 2:
            return None
        idx, pred = FR.OuterFold(Xb, train, test, gb).predict(yb[:, None])
        score[idx] = pred[:, 0]
    all_rows = np.arange(len(rows))
    # Final model on the drawn sites scores the out-of-bag sites.
    final = FR.OuterFold(np.vstack([Xb, X[oob]]), all_rows, np.arange(len(rows), len(rows) + len(oob)), np.r_[gb, groups[oob]])
    _, oob_pred = final.predict(np.r_[yb, y[oob]][:, None])
    train_frame = table.iloc[rows][COV + ["os_time", "os_event"]].copy()
    train_frame["img_pt"], train_frame["rna_pt"] = score, yb
    test_frame = table.iloc[oob][COV + ["os_time", "os_event"]].copy()
    test_frame["img_pt"], test_frame["rna_pt"] = oob_pred[:, 0], y[oob]
    train_frame = train_frame.dropna()
    train_frame = train_frame[train_frame.os_time > 0]
    test_frame = test_frame.dropna()
    test_frame = test_frame[test_frame.os_time > 0]
    if test_frame.os_event.sum() < 10 or train_frame.os_event.sum() < 30:
        return None
    for column in ("img_pt", "rna_pt", "age", "purity_absolute"):
        mean, sd = train_frame[column].mean(), train_frame[column].std(ddof=0)
        train_frame[column], test_frame[column] = (train_frame[column] - mean) / sd, (test_frame[column] - mean) / sd
    c = {}
    try:
        for name, terms in TERMS.items():
            model = CoxPHFitter().fit(train_frame[COV + terms + ["os_time", "os_event"]], "os_time", "os_event")
            c[name] = concordance_index(test_frame.os_time, -model.predict_partial_hazard(test_frame), test_frame.os_event)
    except Exception:
        return None
    return {label: c[full] - c[reduced] for label, full, reduced in CONTRASTS}


def init():
    global DATA
    DATA = load()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    from multiprocessing import get_context
    with get_context("fork").Pool(args.workers, initializer=init) as pool:
        results = [r for r in pool.imap_unordered(replicate, [SEED + 300000 + i for i in range(REPLICATES)], chunksize=4) if r]
    frame = pd.DataFrame(results)
    frame.to_csv(OUT / "delta_c_unconditional_replicates.csv", index=False)
    rows = [dict(contrast=c, resamples=len(frame), delta_c_mean=float(frame[c].mean()), ci_lo=float(frame[c].quantile(.025)), ci_hi=float(frame[c].quantile(.975))) for c in frame.columns]
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "delta_c_unconditional.csv", index=False)
    print(table.round(4).to_string())


if __name__ == "__main__":
    main()
