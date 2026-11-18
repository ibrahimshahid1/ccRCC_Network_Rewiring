"""D09, D10, D11: empirical null through the whole ridge pipeline, leave-one-site-out, site-split resampling.
    OMP_NUM_THREADS=1 .venv/bin/python ccrcc_analysis/remediation/d09_d11_ridge.py --workers 4
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import XPS, outdir, upsert_claims, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.linear_model import Ridge  # noqa: E402

import fast_ridge as FR  # noqa: E402
from cv import splits_from_assignments  # noqa: E402

SEED = 20261105
OUT = outdir("d09_d11_ridge")
SCRIPT = Path(__file__)
NULL_PERMS = 10000
CHUNK = 200
SPLIT_RESAMPLES = 400
BOOT_RESAMPLES = 800


def load():
    cache = np.load(XPS / "input_audit" / "mean_embeddings.npz", allow_pickle=False)
    X = cache["X"].astype(np.float64)
    patients = cache["patients"].astype(str)
    oof = pd.read_csv(XPS / "oof_ridge.csv", index_col=0)
    table = oof.loc[patients]
    y = table["rna_pt_identity_no_fbp1"].to_numpy(float)
    groups = table["tss"].to_numpy(str)
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
    splits = splits_from_assignments(patients, assignments)
    return X, y, patients, groups, splits, table


def within_site_permutation(y, groups, rng):
    out = y.copy()
    for site in np.unique(groups):
        idx = np.flatnonzero(groups == site)
        out[idx] = y[rng.permutation(idx)]
    return out


def run_null(folds, y, groups, rng, kind):
    n_repeats = 5
    ens, single, single_mean = [], [], []
    done = 0
    while done < NULL_PERMS:
        size = min(CHUNK, NULL_PERMS - done)
        if kind == "all":
            Y = np.column_stack([y[rng.permutation(len(y))] for _ in range(size)])
        else:
            Y = np.column_stack([within_site_permutation(y, groups, rng) for _ in range(size)])
        oof = FR.oof_matrix(folds, Y, n_repeats)
        ens.append(FR.spearman_columns(Y, oof.mean(0)))
        per_repeat = np.array([FR.spearman_columns(Y, oof[r]) for r in range(n_repeats)])
        single_mean.append(per_repeat.mean(0))
        single.append(per_repeat[0])
        done += size
    return np.concatenate(ens), np.concatenate(single_mean), np.concatenate(single)


def random_site_partition(sites, sizes, rng, n_folds=5):
    """Uniform random assignment of sites to folds with no empty fold, unlike the size-sorted greedy rule."""
    while True:
        fold = rng.integers(0, n_folds, len(sites))
        if len(np.unique(fold)) == n_folds:
            return {s: int(f) for s, f in zip(sites, fold)}


def split_replicate(args):
    X, y, groups, seed, bootstrap = args
    rng = np.random.default_rng(seed)
    sites = np.unique(groups)
    if bootstrap:
        drawn = rng.choice(sites, len(sites), replace=True)
        index = np.concatenate([np.flatnonzero(groups == s) for s in drawn])
        unique_drawn = np.unique(drawn)
        if len(unique_drawn) < 5:
            return np.nan, np.nan
    else:
        index = np.arange(len(y))
        unique_drawn = sites
    Xb, yb, gb = X[index], y[index], groups[index]
    assign = random_site_partition(unique_drawn, None, rng)
    fold = np.array([assign[g] for g in gb])
    pred = np.full(len(yb), np.nan)
    for value in range(5):
        train, test = np.flatnonzero(fold != value), np.flatnonzero(fold == value)
        if len(np.unique(gb[train])) < 2:
            return np.nan, np.nan
        outer = FR.OuterFold(Xb, train, test, gb)
        idx, p = outer.predict(yb[:, None])
        pred[idx] = p[:, 0]
    return float(stats.spearmanr(yb, pred).statistic), float(1 - ((yb - pred) ** 2).sum() / ((yb - yb.mean()) ** 2).sum())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    started = time.time()
    X, y, patients, groups, splits, table = load()
    folds = FR.build_folds(X, splits, groups)
    print(f"folds ready {time.time()-started:.0f}s", flush=True)
    rng = np.random.default_rng(SEED)

    # Equivalence with the saved sklearn run.
    oof = FR.oof_matrix(folds, y[:, None], 5)[:, :, 0]
    fast_ensemble = oof.mean(0)
    saved = table["img_pt_identity_no_fbp1"].to_numpy(float)
    equivalence = dict(pearson_with_saved=float(np.corrcoef(saved, fast_ensemble)[0, 1]), max_abs_diff=float(np.abs(saved - fast_ensemble).max()),
                       rho_fast=float(stats.spearmanr(y, fast_ensemble).statistic), rho_saved=float(stats.spearmanr(y, saved).statistic))
    print(equivalence, flush=True)
    per_repeat = [float(stats.spearmanr(y, oof[r]).statistic) for r in range(5)]
    pd.DataFrame({"patient": patients, "fast_ridge_ensemble": fast_ensemble, "saved_ridge": saved, "y": y}).to_csv(OUT / "fast_ridge_oof.csv", index=False)

    # Empirical null with inner alpha selection repeated for every permutation.
    records = {}
    for kind in ("all", "within_site"):
        t0 = time.time()
        ens, single_mean, single = run_null(folds, y, groups, rng, kind)
        records[kind] = ens
        np.savez_compressed(OUT / f"null_{kind}.npz", ensemble=ens, single_repeat_mean=single_mean, single_repeat0=single)
        print(f"null {kind}: {time.time()-t0:.0f}s mean {ens.mean():.4f} sd {ens.std():.4f}", flush=True)
    null_rows = []
    observed_ens = equivalence["rho_fast"]
    observed_single = float(np.mean(per_repeat))
    mil = pd.read_csv(XPS / "oof_abmil.csv", index_col=0).loc[patients]
    observed_mil = float(stats.spearmanr(y, mil["img_pt_identity_no_fbp1"]).statistic)
    for kind in ("all", "within_site"):
        data = np.load(OUT / f"null_{kind}.npz")
        for name, values, observed in (("ensemble of 5 repeats", data["ensemble"], observed_ens), ("mean of single repeats", data["single_repeat_mean"], observed_single)):
            null_rows.append(dict(permutation=kind, statistic=name, n_perm=len(values), null_mean=float(values.mean()), null_sd=float(values.std()),
                                  q025=float(np.percentile(values, 2.5)), q975=float(np.percentile(values, 97.5)), max=float(values.max()),
                                  observed=observed, z=float((observed - values.mean()) / values.std()),
                                  p_empirical=float((1 + (values >= observed).sum()) / (len(values) + 1)),
                                  saved_mil_null_rho_percentile=float((values <= -0.111).mean())))
    nulls = pd.DataFrame(null_rows)
    nulls.to_csv(OUT / "empirical_null_summary.csv", index=False)

    # Leave one site out for sites with at least 20 patients. Training keeps the small sites.
    loso_rows, loso_pred = [], pd.Series(np.nan, index=patients)
    for site, size in pd.Series(groups).value_counts().items():
        if size < 20:
            continue
        test = np.flatnonzero(groups == site)
        train = np.flatnonzero(groups != site)
        outer = FR.OuterFold(X, train, test, groups)
        idx, pred = outer.predict(y[:, None])
        pred = pred[:, 0]
        loso_pred.iloc[idx] = pred
        boot = []
        boot_rng = np.random.default_rng(SEED + size)
        for _ in range(2000):
            i = boot_rng.integers(0, len(idx), len(idx))
            boot.append(stats.spearmanr(y[idx][i], pred[i]).statistic)
        loso_rows.append(dict(site=site, n=int(size), spearman=float(stats.spearmanr(y[idx], pred).statistic),
                              ci_lo=float(np.nanpercentile(boot, 2.5)), ci_hi=float(np.nanpercentile(boot, 97.5)),
                              r2=float(1 - ((y[idx] - pred) ** 2).sum() / ((y[idx] - y[idx].mean()) ** 2).sum())))
    loso = pd.DataFrame(loso_rows)
    keep = loso_pred.notna().to_numpy()
    pooled = float(stats.spearmanr(y[keep], loso_pred.to_numpy()[keep]).statistic)
    loso.to_csv(OUT / "leave_one_site_out.csv", index=False)
    print(loso.round(3).to_string(), "pooled", pooled, flush=True)

    # Site-split resampling. Repeated random partitions, and a site bootstrap with complete refit.
    from multiprocessing import get_context
    t0 = time.time()
    ctx = get_context("fork")
    with ctx.Pool(args.workers) as pool:
        split_args = [(X, y, groups, SEED + 100000 + i, False) for i in range(SPLIT_RESAMPLES)]
        split_results = np.array(pool.map(split_replicate, split_args, chunksize=5))
        print(f"split resampling {time.time()-t0:.0f}s", flush=True)
        boot_args = [(X, y, groups, SEED + 200000 + i, True) for i in range(BOOT_RESAMPLES)]
        boot_results = np.array(pool.map(split_replicate, boot_args, chunksize=5))
    print(f"bootstrap {time.time()-t0:.0f}s", flush=True)
    np.savez_compressed(OUT / "site_split_resampling.npz", split=split_results, bootstrap=boot_results)
    finite = boot_results[np.isfinite(boot_results[:, 0])]
    summary = dict(equivalence=equivalence, per_repeat_rho=per_repeat, mean_single_repeat_rho=observed_single, ensemble_rho=observed_ens,
                   observed_mil_ensemble_rho=observed_mil, loso_pooled_rho=pooled,
                   random_partition=dict(n=len(split_results), rho_mean=float(split_results[:, 0].mean()), rho_sd=float(split_results[:, 0].std()),
                                         q025=float(np.percentile(split_results[:, 0], 2.5)), q975=float(np.percentile(split_results[:, 0], 97.5)),
                                         r2_mean=float(split_results[:, 1].mean())),
                   site_bootstrap_refit=dict(n=len(finite), rho_mean=float(finite[:, 0].mean()), rho_median=float(np.median(finite[:, 0])),
                                             q025=float(np.percentile(finite[:, 0], 2.5)), q975=float(np.percentile(finite[:, 0], 97.5)),
                                             r2_q025=float(np.percentile(finite[:, 1], 2.5)), r2_q975=float(np.percentile(finite[:, 1], 97.5))))
    (OUT / "ridge_summary.json").write_text(json.dumps(summary, indent=1))
    write_readme(OUT, "OMP_NUM_THREADS=1 .venv/bin/python ccrcc_analysis/remediation/d09_d11_ridge.py --workers 4", SEED,
                 [XPS / "input_audit" / "mean_embeddings.npz", XPS / "cv_assignments.csv", XPS / "oof_ridge.csv"],
                 purpose="Permutation null through the whole ridge pipeline including inner alpha selection, leave-one-site-out, repeated site splits, site bootstrap with refit.",
                 notes="Exact dual solver instead of the saved run's lsqr; equivalence with the saved OOF is recorded in ridge_summary.json.")
    print(nulls.round(4).T.to_string())
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
