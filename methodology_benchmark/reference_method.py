"""
Reference network-rewiring method (baseline) + a DE contrast baseline.
======================================================================

This module provides the *baseline* methodology that the autoresearch harness
will later try to improve on. It is a fast, self-contained reimplementation of
the core idea behind the RRRM-2 Phase 2 / Phase 6 pipeline:

    shared top-k co-expression skeleton  ->  per-gene edge-sum rewiring
    statistic  ->  label-permutation null  ->  BH-FDR q-values.

The statistic matches ``METHODOLOGY.md`` Phase 6: an edge-sum node-rewiring
score, ``sum(abs(delta_edge))`` over the skeleton edges incident on each gene.
Calibration comes from permuting the condition labels, exactly as the repo's
``permutation_bootstrap`` module does.

It deliberately does NOT call the heavy multi-phase R/Python pipeline -- the
whole point of an autoresearch loop is fast iteration. A method here just maps
``(X, labels) -> per-gene score, pvalue, qvalue``. Any future variant
(node2vec embedding displacement, LIONESS single-sample networks, alternative
FDR schemes) can be registered into ``METHODS`` with the same signature and
scored by the same benchmark.

Every method returns a dict with keys: ``score``, ``pvalue``, ``qvalue``.
"""

from __future__ import annotations

import numpy as np


# --------------------------------------------------------------------------
# Small statistical helpers
# --------------------------------------------------------------------------

def corr_matrix(X: np.ndarray) -> np.ndarray:
    """Gene-by-gene Pearson correlation from a (samples x genes) matrix."""
    Xc = X - X.mean(axis=0, keepdims=True)
    sd = Xc.std(axis=0, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    Xs = Xc / sd
    C = (Xs.T @ Xs) / X.shape[0]
    np.clip(C, -1.0, 1.0, out=C)
    return C


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR q-values."""
    p = np.asarray(pvals, dtype=float)
    n = p.size
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    q_sorted = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n)
    q[order] = np.clip(q_sorted, 0.0, 1.0)
    return q


def build_skeleton(C: np.ndarray, topk: int) -> np.ndarray:
    """Shared top-k co-expression skeleton.

    For each gene keep its ``topk`` strongest absolute-correlation partners,
    then symmetrise by union. Returns a boolean (genes x genes) adjacency.
    """
    G = C.shape[0]
    topk = int(min(topk, G - 1))
    A = np.abs(C).copy()
    np.fill_diagonal(A, -1.0)
    nbr = np.argpartition(-A, topk, axis=1)[:, :topk]
    skel = np.zeros((G, G), dtype=bool)
    rows = np.repeat(np.arange(G), topk)
    skel[rows, nbr.ravel()] = True
    skel |= skel.T
    np.fill_diagonal(skel, False)
    return skel


# --------------------------------------------------------------------------
# Method 1 -- edge-sum node rewiring (the baseline being optimised)
# --------------------------------------------------------------------------

def _edge_sum_stat(X: np.ndarray, labels: np.ndarray, skel: np.ndarray) -> np.ndarray:
    """Per-gene edge-sum rewiring statistic: sum |C_A - C_B| over skeleton edges."""
    A = labels == 0
    B = labels == 1
    CA = corr_matrix(X[A])
    CB = corr_matrix(X[B])
    delta = np.abs(CA - CB)
    delta[~skel] = 0.0
    return delta.sum(axis=1)


def node_rewiring(
    X: np.ndarray,
    labels: np.ndarray,
    topk: int = 30,
    n_perm: int = 150,
    seed: int = 0,
) -> dict:
    """Baseline edge-sum node-rewiring test with label-permutation FDR.

    The skeleton is built once from the pooled (label-independent) correlation
    matrix, so it is identical for the observed split and every permutation --
    permuting labels therefore tests *rewiring* and nothing else.
    """
    rng = np.random.default_rng(seed)
    C_all = corr_matrix(X)
    skel = build_skeleton(C_all, topk)

    obs = _edge_sum_stat(X, labels, skel)

    G = X.shape[1]
    ge = np.zeros(G, dtype=int)          # count of perms with stat >= observed
    for _ in range(n_perm):
        perm = rng.permutation(labels)
        null = _edge_sum_stat(X, perm, skel)
        ge += null >= obs

    # One-sided empirical p-value (the statistic is non-negative; bigger = more
    # rewired). The +1 is the standard add-one correction.
    pval = (1 + ge) / (1 + n_perm)
    qval = bh_fdr(pval)
    return {"score": obs, "pvalue": pval, "qvalue": qval}


# --------------------------------------------------------------------------
# Method 2 -- differential expression (negative-control contrast)
# --------------------------------------------------------------------------

def differential_expression(
    X: np.ndarray,
    labels: np.ndarray,
    **_ignored,
) -> dict:
    """Per-gene Welch t-test of mean expression between conditions.

    Included as a *contrast*: the synthetic data is DE-null, so a correct
    benchmark should show this method finding essentially nothing. If DE picks
    up the planted modules, the simulator is leaking mean shifts and the
    rewiring signal is not cleanly isolated.
    """
    A = X[labels == 0]
    B = X[labels == 1]
    nA, nB = A.shape[0], B.shape[0]
    mA, mB = A.mean(0), B.mean(0)
    vA, vB = A.var(0, ddof=1), B.var(0, ddof=1)
    se = np.sqrt(vA / nA + vB / nB)
    se[se == 0] = 1e-12
    t = (mA - mB) / se
    # Welch-Satterthwaite df
    df = (vA / nA + vB / nB) ** 2 / (
        (vA / nA) ** 2 / (nA - 1) + (vB / nB) ** 2 / (nB - 1)
    )
    from scipy import stats

    pval = 2.0 * stats.t.sf(np.abs(t), df)
    qval = bh_fdr(pval)
    return {"score": np.abs(t), "pvalue": pval, "qvalue": qval}


# --------------------------------------------------------------------------
# Registry -- the benchmark scores anything registered here
# --------------------------------------------------------------------------

METHODS = {
    "node_rewiring": node_rewiring,           # the baseline to be optimised
    "differential_expression": differential_expression,  # DE-null contrast
}


if __name__ == "__main__":
    from simulate import simulate

    d = simulate(n_per_bin=60, seed=0)
    res = node_rewiring(d.X, d.labels, topk=30, n_perm=200, seed=0)
    truth = d.truth_mask
    called = res["qvalue"] <= 0.1
    print(f"rewired genes planted : {truth.sum()}")
    print(f"called at FDR 0.10    : {called.sum()}")
    print(f"  true positives      : {(called & truth).sum()}")
    print(f"  false positives     : {(called & ~truth).sum()}")
