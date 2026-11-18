"""S3 Part D: morphology limb on mean embeddings. Spec: results/remediation_2026-11-05/hypoxia/SPEC_2026-11-05_S3.md.

Target: score residualized on RCS(RNA PT) inside each training fold. Ridge with alpha chosen inside the training set, whole-site folds.
Random scores, permutations and shuffled labels go through the identical procedure. Writes checkpoints; a rerun resumes.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3c_morphology.py
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s3_common as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import fast_ridge as FR  # noqa: E402
import modules as mod  # noqa: E402
from common import ART, OUT_ROOT, XPS, write_readme  # noqa: E402
from cv import splits_from_assignments  # noqa: E402

OUT = C.OUT / "d_morphology"
OUT.mkdir(parents=True, exist_ok=True)
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
N_REPEATS = 5
CHUNK = 100
PERMS = 2000
N_RP_PRIMARY, N_RP_SECONDARY, N_RPC = 2000, 1000, 500
N_SHUFFLE = 200
BOOT = 2000
BOOT_EXCESS = 1000


def predict_residuals(folds, splits, Y, pt):
    """Ensemble out-of-fold prediction of the residual of each column of Y on RCS(pt), fit inside each training fold."""
    n, P = Y.shape
    n_folds = len(folds) // N_REPEATS
    out = np.full((N_REPEATS, n, P), np.nan)
    for k, (fold, (train, test)) in enumerate(zip(folds, splits)):
        res = C.fold_residuals(Y, pt, train)
        index, pred = fold.predict(res)
        out[k // n_folds, index] = pred
    return out.mean(0)


def statistics(Y, pred, rna_pt, image_pt):
    """T1 and T2 for each column."""
    return C.partial_spearman(Y, pred, [rna_pt]), C.partial_spearman(Y, pred, [rna_pt, image_pt])


def run_targets(folds, splits, Y, rna_pt, image_pt, label, path=None, start_rows=None):
    """Chunked pipeline. Returns T1, T2, predictions. Resumes from `path` if it exists."""
    P = Y.shape[1]
    T1, T2 = np.full(P, np.nan), np.full(P, np.nan)
    done = 0
    if path is not None and Path(path).exists():
        stored = np.load(path)
        T1[: len(stored["T1"])] = stored["T1"]
        T2[: len(stored["T2"])] = stored["T2"]
        done = len(stored["T1"])
    t0 = time.time()
    while done < P:
        end = min(P, done + CHUNK)
        pred = predict_residuals(folds, splits, Y[:, done:end], rna_pt)
        a, b = statistics(Y[:, done:end], pred, rna_pt, image_pt)
        T1[done:end], T2[done:end] = a, b
        done = end
        if path is not None:
            np.savez_compressed(path, T1=T1[:done], T2=T2[:done])
        if done % (CHUNK * 5) == 0:
            print(label, done, P, round(time.time() - t0), flush=True)
    return T1, T2


def main():
    parser = argparse.ArgumentParser()
    parser.parse_args()
    C.check_frozen()
    started = time.time()
    sets, _ = C.gene_sets()
    all_declared = sorted({g for v in sets.values() for g in v})
    cache = np.load(XPS / "input_audit" / "mean_embeddings.npz", allow_pickle=False)
    X = cache["X"].astype(np.float64)
    patients = cache["patients"].astype(str)
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
    sites = assignments.drop_duplicates("patient").set_index("patient").loc[patients, "tss"].to_numpy(str)
    splits = splits_from_assignments(patients, assignments)
    folds = FR.build_folds(X, splits, sites)
    print("folds", round(time.time() - started), flush=True)
    tcga = C.load_tcga().subset(patients)
    expr = tcga.expr
    rna_pt, _ = C.module(expr, PT)
    # Out-of-fold ridge image PT on the same folds. Compared with the saved run below.
    image_oof = FR.oof_matrix(folds, rna_pt[:, None], N_REPEATS).mean(0)[:, 0]
    saved = pd.read_csv(OUT_ROOT / "d09_d11_ridge" / "fast_ridge_oof.csv", index_col=0).loc[patients, "fast_ridge_ensemble"].to_numpy(float)
    print("image PT rho", stats.spearmanr(rna_pt, image_oof).statistic, "vs saved", np.corrcoef(image_oof, saved)[0, 1], flush=True)
    outcome_genes = sorted(set(mod.MYELOID_INFLAMMATION) | set(mod.IMMUNE) | set(mod.STROMAL) | set(mod.T_EFFECTOR) | set(mod.IMMOTION_MYELOID) | set(mod.JAVELIN26))
    pool = C.Pool(expr, C.pool_genes(tcga, all_declared, outcome_genes))
    surv = tcga.cov
    # Observed scores.
    observed, used_map = {}, {}
    for name in C.SEVEN:
        observed[name], used_map[name] = C.score(expr, sets[name], tcga.floor)
    Y_obs = np.column_stack([observed[n] for n in C.SEVEN])
    pred_obs = predict_residuals(folds, splits, Y_obs, rna_pt)
    np.savez_compressed(OUT / "observed_predictions.npz", pred=pred_obs, names=np.array(C.SEVEN), patients=patients, image_pt=image_oof, rna_pt=rna_pt, scores=Y_obs)
    T1_obs, T2_obs = statistics(Y_obs, pred_obs, rna_pt, image_oof)
    print("observed", dict(zip(C.SEVEN, np.round(T1_obs, 3))), dict(zip(C.SEVEN, np.round(T2_obs, 3))), round(time.time() - started), flush=True)
    # Starting points: direct recovery with no residualization.
    direct = FR.oof_matrix(folds, Y_obs, N_REPEATS).mean(0)
    direct_rho = [float(stats.spearmanr(Y_obs[:, j], direct[:, j]).statistic) for j in range(Y_obs.shape[1])]

    blocks = C.block_labels(rna_pt, sites, 5)
    rows, reference_rows = [], []
    labels_t2_random = {}
    knots = C.rcs_knots(rna_pt)
    D_pt = C.design(C.rcs_basis(rna_pt, knots))
    for j, name in enumerate(C.SEVEN):
        y = Y_obs[:, j]
        rng = np.random.default_rng(C.SEED + 3000 + j)
        fitted = y - C.residual_matrix(y[:, None], D_pt)[:, 0]
        residual = y - fitted
        # Permutation through the whole pipeline.
        perm_path = OUT / f"perm_{name}.npz"
        Y_perm = np.column_stack([fitted + C.permute_within(residual, blocks, rng) for _ in range(PERMS)])
        P1, P2 = run_targets(folds, splits, Y_perm, rna_pt, image_oof, f"perm {name}", perm_path)
        del Y_perm
        # R-P random scores.
        target = float(np.corrcoef(y, rna_pt)[0, 1])
        deciles = pool.target_deciles(expr, used_map[name])
        wanted = N_RP_PRIMARY if name == C.PRIMARY else N_RP_SECONDARY
        set_path = OUT / f"sets_{name}_RP.npz"
        if set_path.exists():
            S = C.load_sets(set_path)
            tol, attempts = None, None
        else:
            S, tol, attempts = C.matched_pt(pool, deciles, rna_pt, target, wanted, rng)
            C.save_sets(set_path, S)
        R = pool.scores(S)
        rp_path = OUT / f"rp_{name}.npz"
        R1, R2 = run_targets(folds, splits, R, rna_pt, image_oof, f"RP {name}", rp_path)
        row = dict(score=name, n=len(y), genes_used=len(used_map[name]), r_with_pt=target, direct_recovery_rho=direct_rho[j], T1=float(T1_obs[j]), T2=float(T2_obs[j]),
                   perm_mean_T1=float(np.nanmean(P1)), perm_q975_T1=float(np.nanpercentile(P1, 97.5)), perm_p_T1=float((1 + np.nansum(P1 >= T1_obs[j])) / (PERMS + 1)),
                   perm_mean_T2=float(np.nanmean(P2)), perm_q975_T2=float(np.nanpercentile(P2, 97.5)), perm_p_T2=float((1 + np.nansum(P2 >= T2_obs[j])) / (PERMS + 1)),
                   RP_sets=len(S), RP_tolerance=tol, RP_median_T1=float(np.nanmedian(R1)), RP_q975_T1=float(np.nanpercentile(R1, 97.5)), percentile_RP_T1=C.percentile_of(T1_obs[j], R1), RP_median_T2=float(np.nanmedian(R2)), RP_q975_T2=float(np.nanpercentile(R2, 97.5)), percentile_RP_T2=C.percentile_of(T2_obs[j], R2))
        # Site-cluster intervals on fixed predictions.
        boot_rng = np.random.default_rng(C.SEED + 3500 + j)
        unique, index = C.cluster_index(sites)
        draws_a, draws_b = np.empty(BOOT), np.empty(BOOT)
        for b in range(BOOT):
            i = C.cluster_draw(unique, index, boot_rng)
            a_, b_ = statistics(y[i], pred_obs[i, j], rna_pt[i], image_oof[i])
            draws_a[b], draws_b[b] = a_[0], b_[0]
        row.update(T1_lo=float(np.nanpercentile(draws_a, 2.5)), T1_hi=float(np.nanpercentile(draws_a, 97.5)), T2_lo=float(np.nanpercentile(draws_b, 2.5)), T2_hi=float(np.nanpercentile(draws_b, 97.5)))
        # Excess of T2 over the R-P median with 200 sets, predictions held fixed.
        take = boot_rng.choice(len(S), min(200, len(S)), replace=False)
        pred_rand = predict_residuals(folds, splits, R[:, take], rna_pt)
        excess = np.empty(BOOT_EXCESS)
        for b in range(BOOT_EXCESS):
            i = C.cluster_draw(unique, index, boot_rng)
            observed_b = C.partial_spearman(y[i], pred_obs[i, j], [rna_pt[i], image_oof[i]])[0]
            random_b = C.partial_spearman(R[i][:, take], pred_rand[i], [rna_pt[i], image_oof[i]])
            excess[b] = observed_b - np.nanmedian(random_b)
        row.update(excess_T2=float(T2_obs[j] - np.nanmedian(R2)), excess_T2_lo=float(np.nanpercentile(excess, 2.5)), excess_T2_hi=float(np.nanpercentile(excess, 97.5)))
        # Flagged excluded on the same predictions, descriptive.
        keep = ~tcga.flag.to_numpy()
        row["T2_flagged_excluded"] = float(C.partial_spearman(y[keep], pred_obs[keep, j], [rna_pt[keep], image_oof[keep]])[0])
        # T3: composition covariates, genes of the score removed from the modules.
        imm, _ = C.module(expr, mod.IMMUNE, set(sets[name]))
        stro, _ = C.module(expr, mod.STROMAL, set(sets[name]))
        purity = surv["purity_absolute"].to_numpy(float)
        nephron = tcga.nephron.to_numpy(float)
        mask = np.isfinite(purity) & np.isfinite(nephron)
        t3 = C.partial_spearman(y[mask], pred_obs[mask, j], [rna_pt[mask], image_oof[mask], purity[mask], imm[mask], stro[mask], nephron[mask]])[0]
        draws_c = np.empty(BOOT)
        m_idx = np.flatnonzero(mask)
        unique3, index3 = C.cluster_index(sites[m_idx])
        for b in range(BOOT):
            i = m_idx[C.cluster_draw(unique3, index3, boot_rng)]
            draws_c[b] = C.partial_spearman(y[i], pred_obs[i, j], [rna_pt[i], image_oof[i], purity[i], imm[i], stro[i], nephron[i]])[0]
        row.update(T3=float(t3), T3_lo=float(np.nanpercentile(draws_c, 2.5)), T3_hi=float(np.nanpercentile(draws_c, 97.5)), n_T3=int(mask.sum()))
        rows.append(row)
        pd.DataFrame(rows).to_csv(OUT / "morphology_checkpoint.csv", index=False)
        print(name, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()}, round(time.time() - started), flush=True)
    table = pd.DataFrame(rows)
    table["q_T1"] = C.bh(table.perm_p_T1.to_numpy())
    table["q_T2"] = C.bh(table.perm_p_T2.to_numpy())
    table.to_csv(OUT / "morphology_scores.csv", index=False)

    # Shuffled labels through the pipeline for the primary score.
    rng = np.random.default_rng(C.SEED + 3900)
    y = Y_obs[:, 0]
    shuffle_rows = {}
    for kind in ("all", "within site"):
        if kind == "all":
            Y_s = np.column_stack([y[rng.permutation(len(y))] for _ in range(N_SHUFFLE)])
        else:
            Y_s = np.column_stack([C.permute_within(y, pd.factorize(sites)[0], rng) for _ in range(N_SHUFFLE)])
        S1, S2 = run_targets(folds, splits, Y_s, rna_pt, image_oof, f"shuffle {kind}")
        shuffle_rows[kind] = dict(mean_T1=float(np.nanmean(S1)), sd_T1=float(np.nanstd(S1)), mean_T2=float(np.nanmean(S2)), sd_T2=float(np.nanstd(S2)), q975_T2=float(np.nanpercentile(S2, 97.5)))
    validity = all(v["mean_T2"] <= 0.05 for v in shuffle_rows.values())

    # R-PC for three scores.
    coherent = []
    for j, name in enumerate(C.SEVEN):
        if name not in (C.PRIMARY, "hif_target", "buffa_metagene"):
            continue
        y = Y_obs[:, j]
        rng = np.random.default_rng(C.SEED + 4100 + j)
        target = float(np.corrcoef(y, rna_pt)[0, 1])
        target_coh = C.coherence(y, len(used_map[name]))
        deciles = pool.target_deciles(expr, used_map[name])
        set_path = OUT / f"sets_{name}_RPC.npz"
        if set_path.exists():
            S = C.load_sets(set_path)
        else:
            S, _, attempts = C.matched_pt(pool, deciles, rna_pt, target, N_RPC, rng, target_coherence=target_coh)
            C.save_sets(set_path, S)
            print("RPC sets", name, len(S), "attempts", attempts, round(time.time() - started), flush=True)
        if not S:
            coherent.append(dict(score=name, RPC_sets=0, target_coherence=target_coh))
            continue
        R = pool.scores(S)
        R1, R2 = run_targets(folds, splits, R, rna_pt, image_oof, f"RPC {name}", OUT / f"rpc_{name}.npz")
        coherent.append(dict(score=name, RPC_sets=len(S), target_coherence=target_coh, RPC_median_T1=float(np.nanmedian(R1)), RPC_q975_T1=float(np.nanpercentile(R1, 97.5)), percentile_RPC_T1=C.percentile_of(T1_obs[j], R1), RPC_median_T2=float(np.nanmedian(R2)), RPC_q975_T2=float(np.nanpercentile(R2, 97.5)), percentile_RPC_T2=C.percentile_of(T2_obs[j], R2)))
    coherent = pd.DataFrame(coherent)
    coherent.to_csv(OUT / "morphology_coherent_reference.csv", index=False)

    row = table[table.score == C.PRIMARY].iloc[0]
    label = C.morphology_label(validity, row.T1, row.T2, row.percentile_RP_T1, row.percentile_RP_T2, row.q_T1, row.q_T2, row.excess_T2_hi)
    others = {r.score: C.morphology_label(validity, r.T1, r.T2, r.percentile_RP_T1, r.percentile_RP_T2, r.q_T1, r.q_T2, r.excess_T2_hi) for r in table.itertuples()}
    decision = dict(primary_score=C.PRIMARY, label=label, labels_all_scores=others, validity_ok=validity, shuffled_label=shuffle_rows, image_pt_rho=float(stats.spearmanr(rna_pt, image_oof).statistic), image_pt_pearson_with_saved=float(np.corrcoef(image_oof, saved)[0, 1]), direct_recovery=dict(zip(C.SEVEN, direct_rho)),
                    beyond_coherent_T2=bool(coherent.loc[coherent.score == C.PRIMARY, "percentile_RPC_T2"].iloc[0] >= 97.5) if "percentile_RPC_T2" in coherent else False)
    (OUT / "morphology_decision.json").write_text(json.dumps(decision, indent=1))
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3c_morphology.py", C.SEED,
                 [C.SPEC, C.GENE_SETS, XPS / "input_audit" / "mean_embeddings.npz", XPS / "cv_assignments.csv", ART / "survival_full_table.csv"],
                 purpose="Part D of SPEC_2026-11-05_S3.md: ridge recovery of the score residualized on RNA PT inside each training fold, with permutation, matched random and shuffled-label controls.",
                 notes="Whole-pipeline controls refit alpha for every target. z-scores use all 510 image patients; stage 1 D25 measured a fold-safe label difference of 0.0002 in rho. MIL was not refit.")
    pd.set_option("display.width", 260, "display.max_columns", 60)
    print(table.round(3).T.to_string()); print(coherent.round(3).T.to_string()); print(json.dumps(decision, indent=1)); print("total", round(time.time() - started), flush=True)


if __name__ == "__main__":
    main()
