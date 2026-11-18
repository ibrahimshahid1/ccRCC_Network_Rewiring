"""Firth-penalized Cox regression (Breslow ties) with profile penalized-likelihood intervals (Heinze and Schemper)."""
from __future__ import annotations

import numpy as np
from scipy import optimize, stats


def _score_info(beta, X, time, event):
    order = np.argsort(-time, kind="mergesort")
    X, time, event = X[order], time[order], event[order]
    eta = X @ beta
    w = np.exp(eta - eta.max())
    p = X.shape[1]
    s0 = np.cumsum(w)
    s1 = np.cumsum(w[:, None] * X, axis=0)
    s2 = np.cumsum(w[:, None, None] * X[:, :, None] * X[:, None, :], axis=0)
    # Risk set for a tied time includes all subjects with that time, so take the last index of each tie.
    last = np.searchsorted(-time, -time, side="right") - 1
    ll = 0.0
    info = np.zeros((p, p))
    for i in np.flatnonzero(event > 0):
        j = last[i]
        ll += eta[i] - eta.max() - np.log(s0[j])
        mean = s1[j] / s0[j]
        info += s2[j] / s0[j] - np.outer(mean, mean)
    return ll, info


def penalized_loglik(beta, X, time, event):
    ll, info = _score_info(beta, X, time, event)
    sign, logdet = np.linalg.slogdet(info)
    if sign <= 0:
        return -np.inf
    return ll + 0.5 * logdet


def fit(X, time, event, start=None):
    X = np.asarray(X, float)
    time = np.asarray(time, float)
    event = np.asarray(event, float)
    start = np.zeros(X.shape[1]) if start is None else start
    result = optimize.minimize(lambda b: -penalized_loglik(b, X, time, event), start, method="BFGS", options=dict(gtol=1e-5, maxiter=500))
    return result.x, -result.fun


def profile_interval(X, time, event, index, level=0.95):
    beta, top = fit(X, time, event)
    cut = stats.chi2.ppf(level, 1) / 2

    def profile(value):
        rest = [i for i in range(X.shape[1]) if i != index]
        offset = X[:, index] * value

        def objective(b):
            full = np.zeros(X.shape[1])
            full[rest] = b
            full[index] = value
            return -penalized_loglik(full, X, time, event)
        res = optimize.minimize(objective, beta[rest], method="BFGS", options=dict(gtol=1e-4, maxiter=200))
        return -res.fun

    def gap(value):
        return top - profile(value) - cut

    lo_bracket, hi_bracket = beta[index] - 0.5, beta[index] + 0.5
    while gap(lo_bracket) < 0 and lo_bracket > beta[index] - 8:
        lo_bracket -= 0.5
    while gap(hi_bracket) < 0 and hi_bracket < beta[index] + 8:
        hi_bracket += 0.5
    lo = optimize.brentq(gap, lo_bracket, beta[index], xtol=1e-3)
    hi = optimize.brentq(gap, beta[index], hi_bracket, xtol=1e-3)
    return beta[index], lo, hi, beta
