"""Stage 04 — gated-attention MIL over foundation-model tile bags -> multi-output regression.

Trains ONLY a small attention head on frozen tile embeddings. Strict patient-level CV;
out-of-fold predictions for every patient feed evaluate.py. Pure functions (CV splitter,
grade_residual) are testable without torch.

Optional (config.ORTHOGONALIZE_TO_GRADE): add a 7th head trained to predict the PT axis'
component ORTHOGONAL to grade+stage (residual target, refit per train fold => leakage-safe).
This directly targets H2 — morphology that predicts PT beyond what grade already encodes.

Bag storage (from 03): EMB_DIR/<patient>.h5 with dataset 'emb' shape [n_tiles, D].
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import config as C  # noqa: E402

try:
    import torch
    import torch.nn as nn
    HAVE_TORCH = True
except Exception:
    HAVE_TORCH = False


# ----------------------- pure, testable helpers -----------------------
def patient_cv_splits(patient_ids, n_folds=C.N_FOLDS, n_repeats=C.N_REPEATS, seed=C.SEED):
    """Yield (train_idx, test_idx) with NO patient in both. Repeated K-fold over unique patients."""
    patient_ids = np.asarray(patient_ids)
    uniq = np.unique(patient_ids)
    rng = np.random.default_rng(seed)
    splits = []
    for _ in range(n_repeats):
        folds = np.array_split(rng.permutation(uniq), n_folds)
        for f in folds:
            test = np.isin(patient_ids, f)
            splits.append((np.where(~test)[0], np.where(test)[0]))
    return splits


def assert_no_leakage(patient_ids, splits):
    pid = np.asarray(patient_ids)
    for tr, te in splits:
        if set(pid[tr]) & set(pid[te]):
            raise AssertionError("patient leakage between train and test")
    return True


def grade_residual(y, covars, train_idx):
    """Leakage-safe: fit y ~ [1, covars] on TRAIN only, return residual for ALL samples."""
    X = np.column_stack([np.ones(len(y)), np.asarray(covars, float)])
    beta = np.linalg.lstsq(X[train_idx], np.asarray(y, float)[train_idx], rcond=None)[0]
    return np.asarray(y, float) - X @ beta


if HAVE_TORCH:
    class GatedABMIL(nn.Module):
        """Ilse et al. 2018 gated attention MIL, multi-output regression head."""
        def __init__(self, in_dim, n_out, hidden=C.HIDDEN, attn=C.ATTN_DIM, p=C.DROPOUT):
            super().__init__()
            self.trunk = nn.Sequential(nn.Linear(in_dim, hidden), nn.ReLU(), nn.Dropout(p))
            self.V = nn.Linear(hidden, attn); self.U = nn.Linear(hidden, attn)
            self.w = nn.Linear(attn, 1)
            self.head = nn.Linear(hidden, n_out)

        def forward(self, x):                       # x: [n_tiles, in_dim]
            h = self.trunk(x)
            a = torch.softmax(self.w(torch.tanh(self.V(h)) * torch.sigmoid(self.U(h))), dim=0)
            z = (a * h).sum(0, keepdim=True)
            return self.head(z).squeeze(0), a.squeeze(1)   # preds [n_out], attn [n]


def _load_bag(patient, max_tiles):
    import h5py
    with h5py.File(C.EMB_DIR / f"{patient}.h5", "r") as f:
        emb = f["emb"][:]
    if len(emb) > max_tiles:
        emb = emb[np.random.default_rng(0).choice(len(emb), max_tiles, replace=False)]
    return emb.astype(np.float32)


def run():
    assert HAVE_TORCH, "torch required to train (run on your GPU machine)"
    C.RUNS_DIR.mkdir(parents=True, exist_ok=True)
    lab = pd.read_csv(C.LABELS_CSV, index_col=0)
    man = pd.read_csv(C.MANIFEST_CSV)
    patients = [p for p in man["patient"].unique()
                if (C.EMB_DIR / f"{p}.h5").exists() and p in lab.index]
    Y = lab.loc[patients, C.LABELS].to_numpy(float)
    ortho = C.ORTHOGONALIZE_TO_GRADE
    out_cols = list(C.LABELS) + (["pt_resid"] if ortho else [])
    if ortho:
        cov = lab.loc[patients, ["grade_high", "stage_high"]].to_numpy(float)
        cov = np.where(np.isnan(cov), np.nanmean(cov, 0), cov)
        pt_i = C.LABELS.index(C.PRIMARY_LABEL)
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    oof = np.full((len(patients), len(out_cols)), np.nan); counts = np.zeros(len(patients))
    splits = patient_cv_splits(patients); assert_no_leakage(patients, splits)

    for k, (tr, te) in enumerate(splits):
        Yf = np.column_stack([Y, grade_residual(Y[:, pt_i], cov, tr)]) if ortho else Y
        mu, sd = Yf[tr].mean(0), Yf[tr].std(0) + 1e-9        # standardize on TRAIN only
        model = GatedABMIL(C.EMBED_DIM[C.ENCODER], len(out_cols)).to(dev)
        opt = torch.optim.Adam(model.parameters(), lr=C.LR, weight_decay=C.WEIGHT_DECAY)
        for ep in range(C.EPOCHS):
            model.train()
            for i in np.random.default_rng(ep).permutation(tr):
                x = torch.tensor(_load_bag(patients[i], C.MAX_TILES_TRAIN), device=dev)
                y = torch.tensor((Yf[i] - mu) / sd, dtype=torch.float32, device=dev)
                opt.zero_grad(); pred, _ = model(x)
                (((pred - y) ** 2).mean()).backward(); opt.step()
        model.eval()
        with torch.no_grad():
            for i in te:
                x = torch.tensor(_load_bag(patients[i], C.MAX_TILES), device=dev)
                p = model(x)[0].cpu().numpy() * sd + mu
                oof[i] = p if counts[i] == 0 else oof[i] + p
                counts[i] += 1
        print(f"[fold {k+1}/{len(splits)}] done")

    oof = oof / np.maximum(counts[:, None], 1)               # average across repeats
    out = pd.DataFrame(oof, index=patients, columns=[f"img_{c}" for c in out_cols])
    for l in C.LABELS:
        out[f"rna_{l}"] = lab.loc[patients, l].values
    for c in C.CLINICAL + C.SURV:
        if c in lab.columns:
            out[c] = lab.loc[patients, c].values
    out.index.name = "patient"
    out.to_csv(C.RUNS_DIR / "oof_predictions.csv")
    print(f"[out] {C.RUNS_DIR/'oof_predictions.csv'} ({len(patients)} patients, "
          f"{'with' if ortho else 'no'} grade-residual head)")


if __name__ == "__main__":
    run()
