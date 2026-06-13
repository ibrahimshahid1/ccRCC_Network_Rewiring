from __future__ import annotations

import numpy as np


def evaluate(
    result: dict,
    truth_mask: np.ndarray,
    alpha: float = 0.10,
) -> dict:
    """Score one method run against planted truth."""
    truth = np.asarray(truth_mask, dtype=bool)
    score = np.asarray(result["score"], dtype=float)
    qval = np.asarray(result["qvalue"], dtype=float)

    called = qval <= alpha
    tp = int(np.sum(called & truth))
    fp = int(np.sum(called & ~truth))
    fn = int(np.sum(~called & truth))
    tn = int(np.sum(~called & ~truth))

    n_pos = int(truth.sum())
    n_neg = int((~truth).sum())
    is_null = n_pos == 0

    sensitivity = tp / n_pos if n_pos else float("nan")
    # On null runs (n_pos == 0) this is the empirical false-positive rate.
    fpr = fp / n_neg if n_neg else float("nan")
    precision = tp / (tp + fp) if (tp + fp) else float("nan")
    fdr_observed = fp / (tp + fp) if (tp + fp) else 0.0

    auroc = _auroc(score, truth) if (n_pos and n_neg) else float("nan")

    return {
        "is_null": is_null,
        "n_called": tp + fp,
        "tp": tp, "fp": fp, "fn": fn, "tn": tn,
        "sensitivity": sensitivity,
        "fpr": fpr,
        "precision": precision,
        "fdr_observed": fdr_observed,
        "auroc": auroc,
    }


def _auroc(score: np.ndarray, truth: np.ndarray) -> float:
    """Area under the ROC curve via the Mann-Whitney U statistic (rank-based)."""
    order = np.argsort(score, kind="mergesort")
    ranks = np.empty(len(score), dtype=float)
    ranks[order] = np.arange(1, len(score) + 1)
    # average ranks for ties
    s_sorted = score[order]
    i = 0
    while i < len(s_sorted):
        j = i
        while j + 1 < len(s_sorted) and s_sorted[j + 1] == s_sorted[i]:
            j += 1
        if j > i:
            ranks[order[i:j + 1]] = (i + 1 + j + 1) / 2.0
        i = j + 1
    n_pos = int(truth.sum())
    n_neg = int((~truth).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    sum_pos = ranks[truth].sum()
    auc = (sum_pos - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)
    return float(auc)


def aggregate(scores: list[dict]) -> dict:
    """Mean +/- std of a list of per-run score dicts (ignoring NaNs)."""
    keys = ["sensitivity", "fpr", "precision", "fdr_observed", "auroc", "n_called"]
    out = {}
    for k in keys:
        vals = np.array([s[k] for s in scores], dtype=float)
        vals = vals[~np.isnan(vals)]
        if vals.size:
            out[f"{k}_mean"] = float(vals.mean())
            out[f"{k}_std"] = float(vals.std())
        else:
            out[f"{k}_mean"] = float("nan")
            out[f"{k}_std"] = float("nan")
    return out
