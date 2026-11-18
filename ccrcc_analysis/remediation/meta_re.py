"""Inverse-variance meta-analysis: fixed effect, DerSimonian-Laird and REML tau squared, Hartung-Knapp intervals,
Q, generalized I squared, Q-profile tau squared interval, and Higgins prediction intervals.

metafor is not installed here, so the estimators are checked in ccrcc_analysis/tests against statsmodels
(DL and Hartung-Knapp) and against the REML estimating equation.
"""
from __future__ import annotations

import numpy as np
from scipy import optimize, stats


def _clean(y, v):
    y, v = np.asarray(y, float), np.asarray(v, float)
    if y.size != v.size or y.size < 2 or np.any(~np.isfinite(y)) or np.any(~np.isfinite(v)) or np.any(v <= 0):
        raise ValueError("Need at least 2 studies with finite effects and positive variances.")
    return y, v


def fixed_effect(y, v):
    y, v = _clean(y, v)
    w = 1.0 / v
    mu = float((w * y).sum() / w.sum())
    return mu, float(np.sqrt(1.0 / w.sum()))


def q_statistic(y, v):
    y, v = _clean(y, v)
    mu, _ = fixed_effect(y, v)
    q = float(((y - mu) ** 2 / v).sum())
    return q, y.size - 1, float(stats.chi2.sf(q, y.size - 1))


def tau2_dl(y, v):
    y, v = _clean(y, v)
    w = 1.0 / v
    q, df, _ = q_statistic(y, v)
    c = w.sum() - (w ** 2).sum() / w.sum()
    return float(max(0.0, (q - df) / c))


def _reml_loglik(tau2, y, v):
    w = 1.0 / (v + tau2)
    mu = (w * y).sum() / w.sum()
    return float(-0.5 * (np.log(v + tau2).sum() + np.log(w.sum()) + (w * (y - mu) ** 2).sum()))


def tau2_reml(y, v):
    """Restricted maximum likelihood by bounded search. Returns 0 when the likelihood is maximized at the boundary."""
    y, v = _clean(y, v)
    spread = max(float(np.var(y, ddof=1)), float(v.max())) * 50 + 1e-6
    grid = np.concatenate([[0.0], np.geomspace(1e-8, spread, 400)])
    values = np.array([_reml_loglik(t, y, v) for t in grid])
    best = int(np.argmax(values))
    if best == 0:
        return 0.0
    lo, hi = grid[best - 1], grid[min(best + 1, grid.size - 1)]
    result = optimize.minimize_scalar(lambda t: -_reml_loglik(t, y, v), bounds=(lo, hi), method="bounded", options=dict(xatol=1e-10))
    return float(max(0.0, result.x))


def i_squared(y, v, tau2):
    """Generalized I squared: tau2 / (tau2 + typical within-study variance), as in Higgins and Thompson (2002)."""
    y, v = _clean(y, v)
    w = 1.0 / v
    k = y.size
    typical = (k - 1) * w.sum() / (w.sum() ** 2 - (w ** 2).sum())
    return float(tau2 / (tau2 + typical))


def i_squared_q(y, v):
    """Q-based I squared of Higgins et al. (2003): max(0, (Q - df) / Q). It does not depend on the tau squared estimator.
    This is the definition the S2B reading thresholds cite. `i_squared` with a REML tau squared is a different quantity."""
    q, df, _ = q_statistic(y, v)
    return float(max(0.0, (q - df) / q)) if q > 0 else 0.0


def tau2_q_profile(y, v, level=0.95):
    """Q-profile interval for tau squared (Viechtbauer 2007)."""
    y, v = _clean(y, v)
    k = y.size

    def generalized_q(t):
        w = 1.0 / (v + t)
        mu = (w * y).sum() / w.sum()
        return float((w * (y - mu) ** 2).sum())

    upper_chi, lower_chi = stats.chi2.ppf(1 - (1 - level) / 2, k - 1), stats.chi2.ppf((1 - level) / 2, k - 1)
    limit = max(float(np.var(y, ddof=1)), float(v.max())) * 1e4 + 1.0
    lo = 0.0 if generalized_q(0.0) <= upper_chi else optimize.brentq(lambda t: generalized_q(t) - upper_chi, 0.0, limit)
    hi = 0.0 if generalized_q(0.0) <= lower_chi else optimize.brentq(lambda t: generalized_q(t) - lower_chi, 0.0, limit)
    return float(lo), float(hi)


def random_effects(y, v, method="REML", level=0.95):
    """Random-effects summary. `se_wald`, `ci_wald` use the usual variance; `se_hk`, `ci_hk` use Hartung-Knapp on k-1 df.
    `se_hk_trunc`, `ci_hk_trunc` floor the Hartung-Knapp multiplier at 1, so the interval is never narrower than a t interval on the
    usual variance (Knapp and Hartung 2003; Rover et al. 2015). `I2` is the tau2-based generalized value and `I2_q` the Q-based one.
    The prediction interval is mu +/- t(k-2) sqrt(tau2 + se_wald^2), Higgins et al. (2009), undefined for k below 3."""
    y, v = _clean(y, v)
    k = y.size
    tau2 = {"REML": tau2_reml, "DL": tau2_dl, "FE": lambda a, b: 0.0}[method](y, v)
    w = 1.0 / (v + tau2)
    mu = float((w * y).sum() / w.sum())
    se_wald = float(np.sqrt(1.0 / w.sum()))
    z = stats.norm.ppf(1 - (1 - level) / 2)
    q_hk = float((w * (y - mu) ** 2).sum() / (k - 1))
    se_hk = float(np.sqrt(q_hk / w.sum()))
    t_hk = stats.t.ppf(1 - (1 - level) / 2, k - 1)
    se_hk_trunc = float(np.sqrt(max(1.0, q_hk) / w.sum()))
    q, df, p_q = q_statistic(y, v)
    out = dict(k=k, method=method, mu=mu, se_wald=se_wald, ci_wald=(mu - z * se_wald, mu + z * se_wald), se_hk=se_hk, ci_hk=(mu - t_hk * se_hk, mu + t_hk * se_hk),
               hk_multiplier=q_hk, se_hk_trunc=se_hk_trunc, ci_hk_trunc=(mu - t_hk * se_hk_trunc, mu + t_hk * se_hk_trunc),
               tau2=float(tau2), tau=float(np.sqrt(tau2)), Q=q, Q_df=df, Q_p=p_q, I2=i_squared(y, v, tau2), I2_q=i_squared_q(y, v), weights=(w / w.sum()).tolist())
    out["tau2_ci"] = tau2_q_profile(y, v, level)
    if k >= 3:
        half = stats.t.ppf(1 - (1 - level) / 2, k - 2) * np.sqrt(tau2 + se_wald ** 2)
        out["pi"] = (mu - half, mu + half)
    else:
        out["pi"] = (float("nan"), float("nan"))
    return out


def fisher_z(r):
    return np.arctanh(np.asarray(r, float))


def spearman_z_var(n):
    """Fieller, Hartley and Pearson (1957) variance of Fisher z for a Spearman correlation."""
    return 1.06 / (np.asarray(n, float) - 3.0)


def inverse_fisher(z):
    return np.tanh(np.asarray(z, float))
