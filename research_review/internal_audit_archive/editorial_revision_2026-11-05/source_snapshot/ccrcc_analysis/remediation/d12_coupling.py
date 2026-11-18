"""D12: coupling from independently trained image predictors plus negative-control pairs.
    OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d12_coupling.py
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, XPS, outdir, upsert_claims, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import bulk_io as B  # noqa: E402
import fast_ridge as FR  # noqa: E402
import modules as mod  # noqa: E402
from cv import splits_from_assignments  # noqa: E402

SEED = 20261105
OUT = outdir("d12_coupling")
SCRIPT = Path(__file__)
FITS = OUT_ROOT / "d09_d11_mil_refits" / "fits"


def main():
    cache = np.load(XPS / "input_audit" / "mean_embeddings.npz", allow_pickle=False)
    X = cache["X"].astype(np.float64)
    patients = cache["patients"].astype(str)
    labels = pd.read_csv(XPS.parents[1] / "pt_morphology_labels.csv", index_col=0).loc[patients]
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
    groups = assignments.drop_duplicates("patient").set_index("patient").loc[patients, "tss"].to_numpy(str)
    splits = splits_from_assignments(patients, assignments)
    folds = FR.build_folds(X, splits, groups)
    rng = np.random.default_rng(SEED)

    targets = {"pt": "pt_identity_no_fbp1", "fao": "fatty_acid_oxidation", "myeloid": "myeloid_inflammation", "emt": "emt",
               "hif": "hif_target", "vegf": "vegf_ligand_hypoxia"}
    Y = labels[list(targets.values())].to_numpy(float)
    shuffled = labels["fatty_acid_oxidation"].to_numpy(float).copy()
    for site in np.unique(groups):
        idx = np.flatnonzero(groups == site)
        shuffled[idx] = shuffled[rng.permutation(idx)]
    Y = np.column_stack([Y, shuffled])
    names = list(targets) + ["fao_shuffled"]
    oof = FR.oof_matrix(folds, Y, 5).mean(0)
    rows = []
    for j, name in enumerate(names):
        rows.append(dict(target=name, rho_recovery=float(stats.spearmanr(Y[:, j], oof[:, j]).statistic)))
    recovery = pd.DataFrame(rows)
    recovery.to_csv(OUT / "ridge_independent_recovery.csv", index=False)

    multi = pd.read_csv(XPS / "oof_abmil-multi.csv", index_col=0).loc[patients]
    pair_rows = []
    def pair(a, b):
        ia, ib = names.index(a), names.index(b)
        rna = float(np.corrcoef(Y[:, ia], Y[:, ib])[0, 1])
        ridge = float(np.corrcoef(oof[:, ia], oof[:, ib])[0, 1])
        boot = []
        boot_rng = np.random.default_rng(SEED + 1)
        unique = np.unique(groups)
        index = {s: np.flatnonzero(groups == s) for s in unique}
        for _ in range(1000):
            i = np.concatenate([index[s] for s in boot_rng.choice(unique, len(unique))])
            boot.append(np.corrcoef(oof[i, ia], oof[i, ib])[0, 1] - np.corrcoef(Y[i, ia], Y[i, ib])[0, 1])
        lo, hi = np.percentile(boot, [2.5, 97.5])
        row = dict(pair=f"{a}~{b}", rna_r=rna, ridge_independent_r=ridge, difference_lo=float(lo), difference_hi=float(hi))
        ca, cb = targets.get(a), targets.get(b)
        if ca and cb and f"img_{ca}" in multi and f"img_{cb}" in multi:
            row["mil_shared_trunk_r"] = float(np.corrcoef(multi[f"img_{ca}"], multi[f"img_{cb}"])[0, 1])
        return row
    for partner in ("fao", "myeloid", "emt", "hif", "vegf", "fao_shuffled"):
        pair_rows.append(pair("pt", partner))
    pairs = pd.DataFrame(pair_rows)

    # Random gene-set controls on full TCGA expression.
    tumor, _ = B.tcga_split()
    tumor = tumor.loc[patients]
    means = tumor.mean(0)
    excluded = set(mod.PT_IDENTITY) | set(mod.FATTY_ACID_OXIDATION)
    pool = [g for g in tumor.columns if means[g] >= 1 and g not in excluded and not g.startswith(("MT-", "RPL", "RPS"))]
    pool = sorted(set(pool))
    n_sets = 2000
    scores = []
    for s in range(n_sets):
        genes = rng.choice(pool, 10, replace=False)
        sub = tumor[list(genes)].to_numpy(float)
        sub = (sub - sub.mean(0)) / (sub.std(0) + 1e-9)
        scores.append(sub.mean(1))
    Yr = np.column_stack(scores)
    oof_random = FR.oof_matrix(folds, Yr, 5).mean(0)
    pt_y, pt_hat = Y[:, 0], oof[:, 0]
    random_rows = []
    for s in range(n_sets):
        random_rows.append(dict(set=s, rna_r_with_pt=float(np.corrcoef(pt_y, Yr[:, s])[0, 1]), image_r_with_pt=float(np.corrcoef(pt_hat, oof_random[:, s])[0, 1]),
                                recovery_rho=float(stats.spearmanr(Yr[:, s], oof_random[:, s]).statistic)))
    random_table = pd.DataFrame(random_rows)
    random_table.to_csv(OUT / "random_gene_set_controls.csv", index=False)
    slope, intercept, r_value, _, stderr = stats.linregress(random_table.rna_r_with_pt, random_table.image_r_with_pt)
    uncoupled = random_table[random_table.rna_r_with_pt.abs() < 0.1]
    # Attenuation-free expectation: r_image predicted from r_RNA at the same recovery is read from the calibration line.
    pairs["calibration_predicted_image_r"] = intercept + slope * pairs.rna_r
    summary = dict(n_sets=n_sets, calibration_slope=float(slope), calibration_intercept=float(intercept), calibration_r=float(r_value),
                   n_uncoupled_pairs=len(uncoupled), uncoupled_median_abs_image_r=float(uncoupled.image_r_with_pt.abs().median()),
                   uncoupled_p90_abs_image_r=float(uncoupled.image_r_with_pt.abs().quantile(.9)),
                   uncoupled_median_recovery=float(uncoupled.recovery_rho.median()))

    # Independently trained MIL heads, if the refits have finished.
    mil_rows = []
    heads = {}
    for name in ("pt", "fao", "myeloid", "emt", "faoshuffled"):
        files = sorted(FITS.glob(f"head_{name}_fit*.csv"))
        if len(files) == 10:
            frames = pd.concat([pd.read_csv(f) for f in files]).groupby("patient").y.mean()
            heads[name] = frames.loc[patients].to_numpy(float)
    if "pt" in heads:
        rna = {"pt": Y[:, 0], "fao": Y[:, 1], "myeloid": Y[:, 2], "emt": Y[:, 3]}
        shuffled_labels = FITS / "head_faoshuffled_labels.csv"
        if shuffled_labels.exists():
            rna["faoshuffled"] = pd.read_csv(shuffled_labels, index_col=0).loc[patients, "y"].to_numpy(float)
        for name, values in heads.items():
            mil_rows.append(dict(head=name, recovery_rho=float(stats.spearmanr(rna[name], values).statistic), rna_r_with_pt=float(np.corrcoef(rna["pt"], rna[name])[0, 1]),
                                 independent_mil_r_with_pt=float(np.corrcoef(heads["pt"], values)[0, 1])))
        pd.DataFrame(mil_rows).to_csv(OUT / "mil_independent_heads.csv", index=False)
        summary["independent_mil"] = mil_rows
    pairs.to_csv(OUT / "coupling_pairs.csv", index=False)
    (OUT / "d12_summary.json").write_text(json.dumps(summary, indent=1))
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d12_coupling.py", SEED,
                 [XPS / "input_audit" / "mean_embeddings.npz", XPS / "cv_assignments.csv", XPS / "oof_abmil-multi.csv", XPS.parents[1] / "pt_morphology_labels.csv"],
                 purpose="Coupling of independently trained image predictors with negative-control pairs. Spec: SPEC_2026-11-05_D12.md.",
                 notes="MIL heads: executed training source, single output, 10 fits, from d09_d11_mil_refits/fits.")
    pd.set_option("display.width", 200)
    print(recovery.round(3).to_string())
    print(pairs.round(3).to_string())
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
