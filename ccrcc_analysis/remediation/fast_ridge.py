"""Exact-solver ridge pipeline equivalent to hne_pipeline/train_mil.py::fit_ridge, vectorized over many targets.

StandardScaler is fit inside each training set, and alpha is chosen per target by mean squared error across a
3-fold GroupKFold of that training set, over the same grid as the repository. The dual eigendecomposition is reused
across targets, so a permutation null costs little. The inner alpha choice is repeated for every permuted label.
"""
from __future__ import annotations

import numpy as np
from sklearn.model_selection import GroupKFold

ALPHAS = np.logspace(0, 6, 7)


class Partition:
    """Everything needed to predict a test set from a training set, for any y and any alpha."""

    def __init__(self, X, train, test):
        mean = X[train].mean(0)
        sd = X[train].std(0)
        sd[sd == 0] = 1.0
        Ztr = (X[train] - mean) / sd
        Zte = (X[test] - mean) / sd
        K = Ztr @ Ztr.T
        eigval, U = np.linalg.eigh(K)
        self.eigval = np.clip(eigval, 0, None)
        self.U = U
        self.A = (Zte @ Ztr.T) @ U
        self.train = train
        self.test = test

    def predict(self, Y, alpha_per_target):
        """Y: n_all x P. alpha_per_target: array of length P."""
        Ytr = Y[self.train]
        ybar = Ytr.mean(0)
        coef = self.U.T @ (Ytr - ybar)
        out = np.empty((len(self.test), Y.shape[1]))
        for alpha in np.unique(alpha_per_target):
            mask = alpha_per_target == alpha
            out[:, mask] = self.A @ (coef[:, mask] / (self.eigval[:, None] + alpha)) + ybar[mask]
        return out

    def predict_grid(self, Y):
        """Predictions for every alpha: returns len(ALPHAS) x m x P."""
        Ytr = Y[self.train]
        ybar = Ytr.mean(0)
        coef = self.U.T @ (Ytr - ybar)
        return [self.A @ (coef / (self.eigval[:, None] + alpha)) + ybar for alpha in ALPHAS]


class OuterFold:
    def __init__(self, X, train, test, groups):
        self.final = Partition(X, train, test)
        inner_groups = groups[train]
        n_splits = min(3, len(np.unique(inner_groups)))
        self.inner = []
        for tr, va in GroupKFold(n_splits=n_splits).split(np.zeros(len(train)), groups=inner_groups):
            self.inner.append(Partition(X, train[tr], train[va]))

    def choose_alpha(self, Y):
        errors = np.zeros((len(ALPHAS), Y.shape[1]))
        for partition in self.inner:
            grid = partition.predict_grid(Y)
            truth = Y[partition.test]
            for a, pred in enumerate(grid):
                errors[a] += ((pred - truth) ** 2).mean(0)
        return ALPHAS[np.argmin(errors / len(self.inner), axis=0)]

    def predict(self, Y):
        return self.final.test, self.final.predict(Y, self.choose_alpha(Y))


def build_folds(X, splits, groups):
    return [OuterFold(X, train, test, groups) for train, test in splits]


def oof_matrix(folds, Y, n_repeats):
    """Return per-repeat predictions: n_repeats x n x P. Each repeat holds the OOF prediction for each patient."""
    n, P = Y.shape
    n_folds = len(folds) // n_repeats
    out = np.full((n_repeats, n, P), np.nan)
    for k, fold in enumerate(folds):
        test, pred = fold.predict(Y)
        out[k // n_folds, test] = pred
    return out


def rank_columns(A):
    from scipy import stats
    return stats.rankdata(A, axis=0)


def spearman_columns(truth, pred):
    """Column-wise Spearman between n x P arrays."""
    a, b = rank_columns(truth), rank_columns(pred)
    a = a - a.mean(0)
    b = b - b.mean(0)
    return (a * b).sum(0) / np.sqrt((a ** 2).sum(0) * (b ** 2).sum(0))


def ridge_oof_masked(X, y, splits, groups, n_repeats=None):
    """One target with possible missing values: train on observed labels, predict every test patient."""
    y = np.asarray(y, float)
    observed = np.isfinite(y)
    total = np.zeros(len(y))
    count = np.zeros(len(y))
    for train, test in splits:
        usable = train[observed[train]]
        fold = OuterFold(X, usable, test, groups)
        Y = np.nan_to_num(y)[:, None]
        _, pred = fold.predict(Y)
        total[test] += pred[:, 0]
        count[test] += 1
    return total / count
