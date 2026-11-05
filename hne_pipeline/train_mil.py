"""Stage 04: gated-attention MIL over frozen tile bags, strict site-separated CV.

Only a small attention head is trained. Every patient gets out-of-fold predictions, which
evaluate.py uses. This script deliberately prints no performance on real labels.

    python hne_pipeline/train_mil.py --model abmil --permute 0   # permuted-label null, run first
    python hne_pipeline/train_mil.py --model abmil               # primary: PT head + purity head
    python hne_pipeline/train_mil.py --model ridge               # mean-pool ridge comparator
    python hne_pipeline/train_mil.py --model abmil-multi         # secondary: six heads, H3 only

Each run writes RUNS_DIR/oof_<model>[_perm<seed>].csv.
Bags come from stage 03: EMB_DIR/<patient>.h5 with dataset 'emb' shape [n_tiles, D].
"""
from __future__ import annotations
import argparse
import copy
import json
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import config as C  # noqa: E402
from contracts import atomic_text, file_sha256, validate_bag, verify_labels
from cv import (patient_cv_splits, assert_no_leakage, assignment_table,
                splits_from_assignments, inner_holdout)

try:
    import torch
    import torch.nn as nn
    HAVE_TORCH = True
except Exception:
    HAVE_TORCH = False

PURITY = "purity_absolute"
# The first target of every set is the primary label: early stopping watches it.
TARGETS = {"abmil": [C.PRIMARY_LABEL, PURITY],
           "ridge": [C.PRIMARY_LABEL, PURITY],
           "abmil-multi": list(C.LABELS)}


def grade_residual(y, covars, train_idx):
    """Leakage-safe: fit y ~ [1, covars] on TRAIN only, return residual for ALL samples."""
    X = np.column_stack([np.ones(len(y)), np.asarray(covars, float)])
    beta = np.linalg.lstsq(X[train_idx], np.asarray(y, float)[train_idx], rcond=None)[0]
    return np.asarray(y, float) - X @ beta


def sample_tiles(bag, rng, n=C.BAG_TILES):
    """A fresh random tile sample; bags at or below n are used whole."""
    if len(bag) <= n:
        return bag
    return bag[rng.choice(len(bag), n, replace=False)]


if HAVE_TORCH:
    class GatedABMIL(nn.Module):
        """Ilse et al. 2018 gated attention MIL, multi-output regression head."""
        def __init__(self, in_dim, n_out, hidden=C.HIDDEN, attn=C.ATTN_DIM, p=C.DROPOUT):
            super().__init__()
            self.trunk = nn.Sequential(nn.Linear(in_dim, hidden), nn.ReLU(), nn.Dropout(p))
            self.V = nn.Linear(hidden, attn)
            self.U = nn.Linear(hidden, attn)
            self.w = nn.Linear(attn, 1)
            self.head = nn.Linear(hidden, n_out)

        def forward(self, x, mask=None):            # x: [n_tiles,D] or [patients,n_tiles,D]
            h = self.trunk(x)
            logits = self.w(torch.tanh(self.V(h)) * torch.sigmoid(self.U(h)))
            if mask is not None:
                logits = logits.masked_fill(~mask[..., None], -torch.inf)
            a = torch.softmax(logits, dim=-2)
            z = (a * h).sum(-2)
            return self.head(z), a.squeeze(-1)


def masked_mse(pred, target):
    """Mean squared error over the targets this patient actually has (purity can be missing)."""
    present = torch.isfinite(target)
    if not present.any():
        raise ValueError("Batch has no observed targets")
    return ((pred[present] - target[present]) ** 2).mean()


def fit_abmil(bags, Y, train, test, device, seed, groups=None, checkpoint=None):
    """Train on `train` with early stopping on an inner split. Returns (test preds, best epoch)."""
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    if groups is None:
        groups = np.arange(len(Y))  # synthetic tests only; real runs supply original TSS
    inner, val = inner_holdout(train, groups, C.VAL_FRAC, seed)
    mean, sd = np.nanmean(Y[inner], 0), np.nanstd(Y[inner], 0) + 1e-9   # inner training set only
    if not np.isfinite(mean).all() or not np.isfinite(Y[:, 0]).all():
        raise ValueError("Missing primary labels or completely missing auxiliary training target")
    Z = (Y - mean) / sd

    def tensor(array):
        return torch.as_tensor(array, dtype=torch.float32, device=device)

    def batch(indices, random):
        selected = [sample_tiles(bags[i], random) for i in indices]
        length = max(map(len, selected))
        values = np.zeros((len(indices), length, bags[0].shape[1]), np.float32)
        mask = np.zeros((len(indices), length), bool)
        for j, bag in enumerate(selected):
            values[j, :len(bag)] = bag
            mask[j, :len(bag)] = True
        return tensor(values), torch.as_tensor(mask, device=device)

    model = GatedABMIL(bags[0].shape[1], Y.shape[1]).to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=C.LR, weight_decay=C.WEIGHT_DECAY)
    best_loss, best_state, best_epoch = np.inf, None, 0
    for epoch in range(C.EPOCHS):
        model.train()
        ordered = rng.permutation(inner)
        for start in range(0, len(ordered), C.TRAIN_BATCH):
            indices = ordered[start:start + C.TRAIN_BATCH]
            optimizer.zero_grad()
            x, mask = batch(indices, rng)
            pred, _ = model(x, mask)
            masked_mse(pred, tensor(Z[indices])).backward()
            optimizer.step()
        model.eval()
        val_rng = np.random.default_rng(seed + 1)       # same tiles every epoch
        with torch.no_grad():
            errors = []
            for start in range(0, len(val), C.TRAIN_BATCH):
                indices = val[start:start + C.TRAIN_BATCH]
                x, mask = batch(indices, val_rng)
                errors.extend((model(x, mask)[0][:, 0].cpu().numpy() - Z[indices, 0]) ** 2)
            val_loss = float(np.mean(errors))
        if val_loss < best_loss:
            best_loss, best_epoch = val_loss, epoch
            best_state = copy.deepcopy({k: v.cpu() for k, v in model.state_dict().items()})
        elif epoch - best_epoch >= C.PATIENCE:
            break
    if best_state is None:
        raise ValueError("Training produced no finite validation checkpoint")
    model.load_state_dict(best_state)
    if checkpoint is not None:
        torch.save(dict(state_dict=best_state, target_mean=mean, target_sd=sd,
                        best_epoch=best_epoch, inner_train=inner, inner_val=val,
                        seed=seed), checkpoint)
    model.eval()
    test_rng = np.random.default_rng(seed + 2)
    preds = np.zeros((len(test), Y.shape[1]))
    with torch.no_grad():
        for row, i in enumerate(test):
            for _ in range(C.TEST_DRAWS):
                preds[row] += model(tensor(sample_tiles(bags[i], test_rng)))[0].cpu().numpy()
    return preds / C.TEST_DRAWS * sd + mean, best_epoch


def fit_ridge(bags, Y, train, test, device, seed, groups=None, checkpoint=None):
    """Mean-pooled embeddings plus ridge, alpha chosen by internal CV on the training fold."""
    from sklearn.linear_model import Ridge
    from sklearn.model_selection import GridSearchCV, GroupKFold
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    X = bags if isinstance(bags, np.ndarray) and bags.ndim == 2 else np.stack([bag.mean(0) for bag in bags])
    groups = np.arange(len(Y)) if groups is None else np.asarray(groups)
    preds = np.zeros((len(test), Y.shape[1]))
    for j in range(Y.shape[1]):
        usable = train[np.isfinite(Y[train, j])]
        inner = GroupKFold(n_splits=min(3, len(np.unique(groups[usable]))))
        model = GridSearchCV(make_pipeline(StandardScaler(), Ridge(solver="lsqr")),
                             {"ridge__alpha": np.logspace(0, 6, 7)}, cv=inner,
                             scoring="neg_mean_squared_error", error_score="raise")
        preds[:, j] = model.fit(X[usable], Y[usable, j], groups=groups[usable]).predict(X[test])
    return preds, -1


def load_table():
    verify_labels(C.LABELS_CSV)
    labels = pd.read_csv(C.LABELS_CSV, index_col=0)
    covariates = pd.read_csv(C.COVARIATES_CSV, index_col=0)
    if not labels.index.is_unique or not covariates.index.is_unique:
        raise ValueError("Duplicate patient join keys")
    return labels.join(covariates, how="inner", validate="one_to_one")


def load_bags(patients, records=None, inventory=None):
    import h5py
    bags = []
    for patient in patients:
        path = C.EMB_DIR / f"{patient}.h5"
        emb, _, _, _ = validate_bag(path, None if records is None else records[patient])
        if inventory is not None and file_sha256(path) != inventory.loc[patient,"sha256"]:
            raise ValueError(f"Bag changed after input audit: {patient}")
        bags.append(emb)
    return bags


def run(model_name, permute=None, mean_cache=None):
    assert HAVE_TORCH, "torch is required"
    C.RUNS_DIR.mkdir(parents=True, exist_ok=True)
    spec_path = C.RUNS_DIR / "analysis_spec.json"
    if not spec_path.exists():
        raise ValueError("Create a dated analysis_spec.json before fitting; do not claim retrospective choices were preregistered")
    spec = json.loads(spec_path.read_text())
    if spec["covariates_sha256"] != file_sha256(C.COVARIATES_CSV):
        raise ValueError("Covariates changed after the run specification was frozen")
    if spec["cv_sha256"] != file_sha256(C.RUNS_DIR / "cv_assignments.csv"):
        raise ValueError("CV assignments changed after the run specification was frozen")
    execution_sources = {path.name:file_sha256(path) for path in
        [Path(__file__), HERE / "config.py", HERE / "cv.py", HERE / "contracts.py"]}
    execution_training = dict(hidden=C.HIDDEN,attention=C.ATTN_DIM,dropout=C.DROPOUT,
        lr=C.LR,weight_decay=C.WEIGHT_DECAY,epochs=C.EPOCHS,patience=C.PATIENCE,
        batch=C.TRAIN_BATCH,bag_tiles=C.BAG_TILES,test_draws=C.TEST_DRAWS,val_fraction=C.VAL_FRAC)
    if "training" in spec and execution_training != spec["training"]:
        raise ValueError("Training settings differ from the frozen analysis specification")
    table = load_table()
    manifest = pd.read_csv(C.MANIFEST_CSV)
    audit_path = C.RUNS_DIR / "input_audit/embedding_audit.json"
    audited = json.loads(audit_path.read_text())
    if (audited["manifest_sha256"] != file_sha256(C.MANIFEST_CSV)
            or Path(audited["bags_dir"]).resolve() != C.EMB_DIR.resolve()):
        raise ValueError("Audit belongs to different bags or a different manifest")
    inventory = pd.read_csv(C.RUNS_DIR / "input_audit/bag_inventory.csv").set_index("patient")
    records = {row.patient:row for row in manifest.itertuples()}
    if manifest.patient.duplicated().any():
        raise ValueError("Frozen run requires one selected slide per patient")
    patients = manifest.patient.tolist()
    if not set(patients) <= set(table.index) or any(not (C.EMB_DIR / f"{p}.h5").exists() for p in patients):
        raise ValueError("Incomplete bag or clinical cohort; refusing silent patient exclusion")
    groups = table.loc[patients, "tss"].to_numpy(str)
    targets = TARGETS[model_name]
    Y = table.loc[patients, targets].to_numpy(float)
    if permute is not None:   # rows stay together, so label correlations survive the shuffle
        Y = Y[np.random.default_rng(1000 + permute).permutation(len(patients))]
    device = "cpu" if model_name == "ridge" else C.best_device()
    print(f"[start] {model_name}, permute={permute}, {len(patients)} patients, device {device}",
          flush=True)
    started = time.time()
    if model_name == "ridge" and mean_cache is not None:
        if audited.get("mean_embeddings_sha256") != file_sha256(mean_cache):
            raise ValueError("Mean embeddings cache does not match the audit; prepare a new audited run")
        with np.load(mean_cache) as cache:
            if list(cache["patients"]) != patients:
                raise ValueError("Mean embedding cache patient order mismatch")
            bags = cache["X"]
    else:
        bags = load_bags(patients, records, inventory)
    print(f"[bags] loaded in {time.time() - started:.0f} s", flush=True)

    fit = fit_ridge if model_name == "ridge" else fit_abmil
    split_path = C.RUNS_DIR / "cv_assignments.csv"
    if split_path.exists():
        assignments = pd.read_csv(split_path, dtype={"tss": str})
        splits = splits_from_assignments(patients, assignments)
        saved_groups = assignments.drop_duplicates("patient").set_index("patient").loc[patients, "tss"].to_numpy()
        if not np.array_equal(saved_groups, groups):
            raise ValueError("Site covariates changed after splits were frozen")
    else:
        splits = patient_cv_splits(patients, C.N_FOLDS, C.N_REPEATS, C.SEED, groups)
        assignments = assignment_table(patients, groups, splits, C.N_FOLDS)
        assignments.to_csv(split_path, index=False)
    assert_no_leakage(patients, splits, groups)
    totals = np.zeros((len(patients), len(targets)))
    counts = np.zeros(len(patients))
    suffix = "" if permute is None else f"_perm{permute}"
    path = C.RUNS_DIR / f"oof_{model_name}{suffix}.csv"
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite completed run {path}")
    fold_rows = []
    for k, (train, test) in enumerate(splits):
        fold_started = time.time()
        checkpoint = None
        if model_name != "ridge":
            checkpoints = C.RUNS_DIR / "checkpoints"
            checkpoints.mkdir(exist_ok=True)
            checkpoint = checkpoints / f"{model_name}{suffix}_fold{k}.pt"
        preds, best_epoch = fit(bags, Y, train, test, device, C.SEED + k,
                               groups=groups, checkpoint=checkpoint)
        totals[test] += preds
        counts[test] += 1
        fold_rows.extend(dict(patient=patients[i], repeat=k // C.N_FOLDS,
                              fold=k % C.N_FOLDS, **{target: float(preds[j, t])
                              for t, target in enumerate(targets)}) for j, i in enumerate(test))
        print(f"[fold {k + 1}/{len(splits)}] best epoch {best_epoch}, "
              f"{time.time() - fold_started:.0f} s", flush=True)
    if not np.all(counts == C.N_REPEATS):
        raise ValueError("OOF coverage differs from the frozen repeat count")
    oof = totals / counts[:, None]

    context = [c for c in C.CLINICAL + C.SURV + ["grade4", "stage4", "tss", "tss_group", PURITY]
               if c in table.columns]
    out = table.loc[patients, context].copy()
    for j, target in enumerate(targets):
        if target == PURITY:
            out["img_purity"] = oof[:, j]
            out[PURITY] = Y[:, j]
        else:
            out[f"img_{target}"] = oof[:, j]
            out[f"rna_{target}"] = Y[:, j]
    out.index.name = "patient"
    atomic_text(path, out.to_csv())
    pd.DataFrame(fold_rows).to_csv(C.RUNS_DIR / f"fold_predictions_{model_name}{suffix}.csv", index=False)
    metadata = dict(model=model_name, permute=permute, n_patients=len(patients),
                    n_folds=C.N_FOLDS, n_repeats=C.N_REPEATS, targets=targets,
                    device=device, epochs=C.EPOCHS, train_batch=C.TRAIN_BATCH,
                    label_sha256=verify_labels(C.LABELS_CSV),
                    manifest_sha256=file_sha256(C.MANIFEST_CSV),
                    covariates_sha256=file_sha256(C.COVARIATES_CSV),
                    cv_sha256=file_sha256(split_path), source_sha256=file_sha256(__file__),
                    execution_source_sha256=execution_sources, training=execution_training,
                    bag_inventory_sha256=file_sha256(C.RUNS_DIR / "input_audit/bag_inventory.csv"),
                    mean_cache_sha256=file_sha256(mean_cache) if mean_cache is not None else None,
                    elapsed_seconds=time.time()-started)
    atomic_text(path.with_suffix(".json"), json.dumps(metadata, indent=2) + "\n")
    print(f"[out] {path} ({len(patients)} patients, {time.time() - started:.0f} s total)",
          flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", choices=sorted(TARGETS), default="abmil")
    parser.add_argument("--permute", type=int, help="seed for a permuted-label null run")
    parser.add_argument("--run-dir", type=Path)
    parser.add_argument("--emb-dir", type=Path)
    parser.add_argument("--mean-cache", type=Path)
    args = parser.parse_args()
    if args.run_dir:
        C.RUNS_DIR = args.run_dir
    if args.emb_dir:
        C.EMB_DIR = args.emb_dir
    run(args.model, args.permute, args.mean_cache)


if __name__ == "__main__":
    main()
