from __future__ import annotations

import numpy as np


# Statistical helpers.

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
    """Build a symmetric top-k co-expression skeleton."""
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


# Edge-sum node-rewiring baseline.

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
    """Run edge-sum rewiring with a label-permutation null."""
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

    # One-sided empirical p-value with the standard add-one correction.
    pval = (1 + ge) / (1 + n_perm)
    qval = bh_fdr(pval)
    return {"score": obs, "pvalue": pval, "qvalue": qval}


# Differential-expression comparison.

def differential_expression(
    X: np.ndarray,
    labels: np.ndarray,
    **_ignored,
) -> dict:
    """Run per-gene Welch tests between conditions."""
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


# Methods scored by the sample-size benchmark.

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
