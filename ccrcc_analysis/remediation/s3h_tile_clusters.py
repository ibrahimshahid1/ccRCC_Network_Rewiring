"""S3 secondary analysis: fold-safe tile-cluster morphology vectors. In no label. Spec: SPEC_2026-11-05_S3.md, Part D.

K-means (K=32) is fit in each training fold of repeat 0 on 100 tiles per training slide. Cluster shares for all slides come from centers
fit without the test fold. Tile embeddings are read one file at a time, so memory stays low. Checkpoints per fold.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3h_tile_clusters.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s3_common as C  # noqa: E402
import h5py  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.cluster import MiniBatchKMeans  # noqa: E402

import fast_ridge as FR  # noqa: E402
import modules as mod  # noqa: E402
from common import REPO, XPS, write_readme  # noqa: E402
from cv import splits_from_assignments  # noqa: E402

OUT = C.OUT / "h_tile_clusters"
OUT.mkdir(parents=True, exist_ok=True)
EMB = REPO / "data" / "embeddings"
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
K = 32
TILES_FIT = 100
N_RP = 500
FOLDS_REPEAT0 = 5


def read_tiles(patient):
    with h5py.File(EMB / f"{patient}.h5", "r") as handle:
        return handle["emb"][:].astype(np.float32)


def shares_for_fold(k, patients, train):
    path = OUT / f"shares_fold{k}.npz"
    if path.exists():
        return np.load(path)["shares"]
    rng = np.random.default_rng(C.SEED + 5000 + k)
    sampled = []
    for i in train:
        tiles = read_tiles(patients[i])
        sampled.append(tiles[rng.choice(len(tiles), min(TILES_FIT, len(tiles)), replace=False)])
    sampled = np.concatenate(sampled)
    model = MiniBatchKMeans(n_clusters=K, batch_size=4096, n_init=3, random_state=C.SEED + k, max_iter=100).fit(sampled)
    del sampled
    shares = np.zeros((len(patients), K), np.float32)
    for i, patient in enumerate(patients):
        labels = model.predict(read_tiles(patient))
        shares[i] = np.bincount(labels, minlength=K) / len(labels)
    np.savez_compressed(path, shares=shares, centers=model.cluster_centers_.astype(np.float32))
    return shares


def predict_repeat0(fold_models, splits, Y, pt):
    pred = np.full(Y.shape, np.nan)
    for fold, (train, test) in zip(fold_models, splits):
        index, values = fold.predict(C.fold_residuals(Y, pt, train))
        pred[index] = values
    return pred


def main():
    C.check_frozen()
    started = time.time()
    sets, _ = C.gene_sets()
    all_declared = sorted({g for v in sets.values() for g in v})
    cache = np.load(XPS / "input_audit" / "mean_embeddings.npz", allow_pickle=False)
    patients = cache["patients"].astype(str)
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
    sites = assignments.drop_duplicates("patient").set_index("patient").loc[patients, "tss"].to_numpy(str)
    splits = splits_from_assignments(patients, assignments)[:FOLDS_REPEAT0]
    fold_models = []
    for k, (train, test) in enumerate(splits):
        shares = shares_for_fold(k, patients, train)
        if set(train) & set(test):
            raise ValueError("Train and test overlap")
        if set(sites[train]) & set(sites[test]):
            raise ValueError("A site is on both sides of a fold")
        fold_models.append(FR.OuterFold(shares.astype(np.float64), train, test, sites))
        print("fold", k, round(time.time() - started), flush=True)
    tcga = C.load_tcga().subset(patients)
    expr = tcga.expr
    rna_pt, _ = C.module(expr, PT)
    stored = np.load(C.OUT / "d_morphology" / "observed_predictions.npz", allow_pickle=False)
    if list(stored["patients"].astype(str)) != list(patients):
        raise ValueError("Patient order differs")
    image_pt = stored["image_pt"]
    # PT recovery from cluster shares, for context.
    pt_pred = np.full(len(patients), np.nan)
    for fold, (train, test) in zip(fold_models, splits):
        index, values = fold.predict(rna_pt[:, None])
        pt_pred[index] = values[:, 0]
    pt_rho = float(stats.spearmanr(rna_pt, pt_pred).statistic)
    # Pooled PT recovery mixes per-fold training means, which matter when alpha sits at the top of the grid. Residual targets have no such offset.
    X_mean = cache["X"].astype(np.float64)
    by_fold = []
    for k, (fold, (train, test)) in enumerate(zip(fold_models, splits)):
        index, values = fold.predict(rna_pt[:, None])
        reference = FR.OuterFold(X_mean, train, test, sites)
        _, mean_values = reference.predict(rna_pt[:, None])
        by_fold.append(dict(fold=k, n_test=len(test), alpha_cluster=float(fold.choose_alpha(rna_pt[:, None])[0]), alpha_mean_embedding=float(reference.choose_alpha(rna_pt[:, None])[0]), rho_cluster_shares=float(stats.spearmanr(rna_pt[test], values[:, 0]).statistic), rho_mean_embedding=float(stats.spearmanr(rna_pt[test], mean_values[:, 0]).statistic)))
    by_fold = pd.DataFrame(by_fold)
    by_fold.to_csv(OUT / "pt_recovery_by_fold.csv", index=False)
    print(by_fold.round(3).to_string(), flush=True)
    outcome_genes = sorted(set(mod.MYELOID_INFLAMMATION) | set(mod.IMMUNE) | set(mod.STROMAL) | set(mod.T_EFFECTOR) | set(mod.IMMOTION_MYELOID) | set(mod.JAVELIN26))
    pool = C.Pool(expr, C.pool_genes(tcga, all_declared, outcome_genes))
    rows = []
    for j, name in enumerate(C.SEVEN):
        values, used = C.score(expr, sets[name], tcga.floor)
        pred = predict_repeat0(fold_models, splits, values[:, None], rna_pt)[:, 0]
        t1, t2 = C.partial_spearman(values, pred, [rna_pt])[0], C.partial_spearman(values, pred, [rna_pt, image_pt])[0]
        rng = np.random.default_rng(C.SEED + 5500 + j)
        S, tol, _ = C.matched_pt(pool, pool.target_deciles(expr, used), rna_pt, float(np.corrcoef(values, rna_pt)[0, 1]), N_RP, rng)
        R = pool.scores(S)
        pred_r = predict_repeat0(fold_models, splits, R, rna_pt)
        r1 = C.partial_spearman(R, pred_r, [rna_pt])
        r2 = C.partial_spearman(R, pred_r, [rna_pt, image_pt])
        rows.append(dict(score=name, T1=float(t1), T2=float(t2), RP_sets=len(S), RP_median_T1=float(np.nanmedian(r1)), RP_q975_T1=float(np.nanpercentile(r1, 97.5)), percentile_RP_T1=C.percentile_of(t1, r1), RP_median_T2=float(np.nanmedian(r2)), RP_q975_T2=float(np.nanpercentile(r2, 97.5)), percentile_RP_T2=C.percentile_of(t2, r2)))
        print(rows[-1], flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "tile_cluster_scores.csv", index=False)
    (OUT / "tile_cluster_summary.json").write_text(json.dumps(dict(k=K, tiles_fit_per_slide=TILES_FIT, repeats_used=1, patients=len(patients), pt_recovery_rho_pooled=pt_rho, pt_recovery_rho_mean_of_folds=float(by_fold.rho_cluster_shares.mean()), pt_recovery_rho_mean_of_folds_mean_embedding=float(by_fold.rho_mean_embedding.mean())), indent=1))
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3h_tile_clusters.py", C.SEED, [C.SPEC, C.GENE_SETS, XPS / "cv_assignments.csv"],
                 purpose="Secondary analysis of Part D: fold-safe tile-cluster shares. In no label.",
                 notes="Centers fit on training slides of repeat 0 only. Clusters have no assigned histological meaning. The check that train and test share no patient or site is in the code.")
    pd.set_option("display.width", 220, "display.max_columns", 30)
    print("PT recovery", pt_rho); print(table.round(3).to_string()); print("total", round(time.time() - started), flush=True)


if __name__ == "__main__":
    main()
