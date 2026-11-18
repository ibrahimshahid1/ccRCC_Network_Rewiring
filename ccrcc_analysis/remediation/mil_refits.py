"""D09, D10, D11, D12: MIL refits using the executed training source, with checkpoints per fit.

Source: results/.../provenance/executed_train_mil.py, SHA-256 d9120f0b..., the bytes recorded in every oof_*.json.
This is not HEAD's hne_pipeline/train_mil.py, whose fit function is the same but whose integrity checks differ.
Device: CPU, as in the saved run. Every finished fit is written to its own CSV, so a restart skips it.
    .venv/bin/python ccrcc_analysis/remediation/mil_refits.py --threads 4
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, REPO, XPS, outdir, sha256  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

EXECUTED = XPS / "provenance" / "executed_train_mil.py"
EXECUTED_SHA = "d9120f0b7cf1e3ee28848c421741d8fea5e624d7c63a6fb5595b35201a0f0276"
OUT = outdir("d09_d11_mil_refits")
FITS = OUT / "fits"
FITS.mkdir(exist_ok=True)
LOG = OUT / "progress.log"


def log(message):
    line = f"{time.strftime('%H:%M:%S')} {message}"
    print(line, flush=True)
    with open(LOG, "a") as handle:
        handle.write(line + "\n")


def load_executed():
    if sha256(EXECUTED) != EXECUTED_SHA:
        raise SystemExit("Executed source hash mismatch")
    spec = importlib.util.spec_from_file_location("executed_train_mil", EXECUTED)
    module = importlib.util.module_from_spec(spec)
    sys.modules["executed_train_mil"] = module
    spec.loader.exec_module(module)
    return module


def fit_once(T, name, bags, Y, train, test, seed, groups, patients, columns):
    path = FITS / f"{name}.csv"
    if path.exists():
        return
    started = time.time()
    preds, best_epoch = T.fit_abmil(bags, Y, train, test, "cpu", seed, groups=groups, checkpoint=None)
    frame = pd.DataFrame(preds, columns=columns)
    frame.insert(0, "patient", patients[test])
    frame["best_epoch"] = best_epoch
    tmp = path.with_suffix(".tmp")
    frame.to_csv(tmp, index=False)
    tmp.replace(path)
    log(f"{name} best_epoch={best_epoch} {time.time() - started:.0f}s")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--stages", default="repro,seeds,loso,perm,heads")
    args = parser.parse_args()
    import torch
    torch.set_num_threads(args.threads)
    T = load_executed()
    C = T.C
    log(f"constants HIDDEN={C.HIDDEN} ATTN={C.ATTN_DIM} DROPOUT={C.DROPOUT} LR={C.LR} WD={C.WEIGHT_DECAY} EPOCHS={C.EPOCHS} PATIENCE={C.PATIENCE} BATCH={C.TRAIN_BATCH} BAG={C.BAG_TILES} DRAWS={C.TEST_DRAWS} VAL={C.VAL_FRAC} SEED={C.SEED}")
    labels = pd.read_csv(C.LABELS_CSV, index_col=0)
    covariates = pd.read_csv(XPS / "analysis_covariates.csv", index_col=0)
    table = labels.join(covariates, how="inner")
    manifest = pd.read_csv(C.MANIFEST_CSV)
    patients = manifest.patient.to_numpy()
    groups = table.loc[patients, "tss"].to_numpy(str)
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
    from cv import splits_from_assignments
    splits = splits_from_assignments(patients, assignments)
    started = time.time()
    C.EMB_DIR = REPO / "data" / "embeddings"
    bags = T.load_bags(patients)
    log(f"bags loaded in {time.time() - started:.0f}s, {len(bags)} patients")
    Y2 = table.loc[patients, [C.PRIMARY_LABEL, "purity_absolute"]].to_numpy(float)
    stages = set(args.stages.split(","))

    if "repro" in stages:
        train, test = splits[0]
        fit_once(T, "repro_fold0", bags, Y2, train, test, C.SEED + 0, groups, patients, ["pt", "purity"])
        saved = pd.read_csv(XPS / "fold_predictions_abmil.csv")
        saved = saved[(saved["repeat"] == 0) & (saved["fold"] == 0)].set_index("patient")
        mine = pd.read_csv(FITS / "repro_fold0.csv").set_index("patient")
        diff = (saved.loc[mine.index, C.PRIMARY_LABEL] - mine.pt).abs()
        rho = float(np.corrcoef(saved.loc[mine.index, C.PRIMARY_LABEL], mine.pt)[0, 1])
        log(f"repro fold0: max abs diff {diff.max():.6f}, mean {diff.mean():.6f}, Pearson {rho:.6f}")
        (OUT / "repro_check.json").write_text(json.dumps(dict(max_abs_diff=float(diff.max()), mean_abs_diff=float(diff.mean()), pearson=rho), indent=1))

    if "seeds" in stages:
        # Same folds, new seeds: initialization, tile draws, dropout. 25 fits per replicate.
        for replicate in range(1, 7):
            for k, (train, test) in enumerate(splits):
                fit_once(T, f"seed{replicate}_fit{k:02d}", bags, Y2, train, test, C.SEED + k + 1000 * replicate, groups, patients, ["pt", "purity"])

    if "loso" in stages:
        for site in ("BP", "B0", "CJ", "A3", "CZ", "B8", "AK"):
            test = np.flatnonzero(groups == site)
            train = np.flatnonzero(groups != site)
            for replicate in range(3):
                fit_once(T, f"loso_{site}_rep{replicate}", bags, Y2, train, test, C.SEED + 7000 + replicate, groups, patients, ["pt", "purity"])

    if "perm" in stages:
        # Whole-pipeline shuffled labels, repeat-0 folds only, ten permutation seeds. Rows move together, as in the saved run.
        for perm in range(1, 11):
            Yp = Y2[np.random.default_rng(5000 + perm).permutation(len(patients))]
            for k, (train, test) in enumerate(splits[:5]):
                fit_once(T, f"perm{perm}_fit{k}", bags, Yp, train, test, C.SEED + k + 200 * perm, groups, patients, ["pt", "purity"])
            Y_true = pd.DataFrame(Yp, index=patients, columns=["pt", "purity"])
            Y_true.to_csv(FITS / f"perm{perm}_labels.csv")

    if "heads" in stages:
        # D12: independently trained single-output heads, two repeats (10 fits each), plus a shuffled negative control.
        targets = {"pt": C.PRIMARY_LABEL, "fao": "fatty_acid_oxidation", "myeloid": "myeloid_inflammation", "emt": "emt"}
        for name, column in targets.items():
            Y1 = table.loc[patients, [column]].to_numpy(float)
            for k, (train, test) in enumerate(splits[:10]):
                fit_once(T, f"head_{name}_fit{k:02d}", bags, Y1, train, test, C.SEED + k + 300, groups, patients, ["y"])
        rng = np.random.default_rng(6000)
        site_perm = np.arange(len(patients))
        for site in np.unique(groups):
            idx = np.flatnonzero(groups == site)
            site_perm[idx] = rng.permutation(idx)
        Y1 = table.loc[patients, ["fatty_acid_oxidation"]].to_numpy(float)[site_perm]
        pd.DataFrame(Y1, index=patients, columns=["y"]).to_csv(FITS / "head_faoshuffled_labels.csv")
        for k, (train, test) in enumerate(splits[:10]):
            fit_once(T, f"head_faoshuffled_fit{k:02d}", bags, Y1, train, test, C.SEED + k + 300, groups, patients, ["y"])
    log("done")


if __name__ == "__main__":
    main()
