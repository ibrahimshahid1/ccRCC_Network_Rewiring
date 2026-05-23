"""
methodology.py  --  THE SINGLE AGENT-EDITABLE FILE
==================================================

This is the analogue of ``train.py`` in Karpathy's autoresearch repo. The
autoresearch loop edits *this file and only this file*, trying to raise the
``benchmark_score`` reported by ``benchmark.py`` while keeping the calibration
gates green.

It implements a **silent-shifter detector**: it finds genes whose co-expression
network neighbourhood is rewired between two conditions but whose mean
expression is NOT differentially expressed. That is the analysis we will run on
real ccRCC data (TCGA KIRC / CPTAC) to ask which genes rewire with tumour
aggressiveness without showing up in a standard differential-expression scan.

Pipeline (everything here is fair game to change):
    [optional] center expression within each condition
    -> pooled correlation -> shared top-k skeleton
    -> per-condition correlation ([optional] Fisher-z stabilised)
    -> per-gene edge-sum rewiring statistic  sum|C_A - C_B| over skeleton edges
    -> label-permutation null -> BH-FDR rewiring q-values
    -> Welch differential-expression q-values
    -> SILENT SHIFTER = rewired (q <= FDR_ALPHA) AND not DE (de_q > DE_ALPHA)

What the loop MAY do: change the knobs below, change the statistic, change the
skeleton, change the permutation/FDR scheme, add a LIONESS single-sample or
node2vec embedding layer, etc.
What the loop MUST NOT do: edit benchmark.py, simulate.py, or score.py; weaken
a calibration gate; or tune anything against real data.
"""

from __future__ import annotations

import numpy as np
from scipy import stats

# ==========================================================================
# KNOBS  --  the autoresearch loop tunes these (and the code below)
# ==========================================================================
TOPK = 30                     # skeleton neighbours kept per gene
N_PERM = 150                  # label permutations for the rewiring null
USE_FISHER_Z = True           # Fisher-z stabilise correlations before differencing
CENTER_WITHIN_CONDITION = False  # subtract each condition's gene means first
FDR_ALPHA = 0.10              # rewiring BH-FDR threshold for a "rewired" call
DE_ALPHA = 0.10               # a gene with DE q <= this is too "loud" to be silent


# --------------------------------------------------------------------------
# Helpers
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


def fisher_z(C: np.ndarray) -> np.ndarray:
    """Variance-stabilising Fisher z-transform of a correlation matrix."""
    return np.arctanh(np.clip(C, -0.999999, 0.999999))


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
    """Shared top-k co-expression skeleton (boolean adjacency, union-symmetric)."""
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


def _maybe_center(X: np.ndarray, labels: np.ndarray) -> np.ndarray:
    """Optionally remove each condition's per-gene mean (kills DE confounding)."""
    if not CENTER_WITHIN_CONDITION:
        return X
    Xc = X.copy()
    for c in np.unique(labels):
        m = labels == c
        Xc[m] = Xc[m] - Xc[m].mean(axis=0, keepdims=True)
    return Xc


def differential_expression(X: np.ndarray, labels: np.ndarray) -> np.ndarray:
    """Welch t-test per gene; returns BH-FDR q-values of the DE p-values."""
    A, B = X[labels == 0], X[labels == 1]
    nA, nB = A.shape[0], B.shape[0]
    mA, mB = A.mean(0), B.mean(0)
    vA, vB = A.var(0, ddof=1), B.var(0, ddof=1)
    se = np.sqrt(vA / nA + vB / nB)
    se[se == 0] = 1e-12
    t = (mA - mB) / se
    df = (vA / nA + vB / nB) ** 2 / (
        (vA / nA) ** 2 / (nA - 1) + (vB / nB) ** 2 / (nB - 1)
    )
    p = 2.0 * stats.t.sf(np.abs(t), df)
    return bh_fdr(p)


# --------------------------------------------------------------------------
# The rewiring statistic
# --------------------------------------------------------------------------

def _rewiring_stat(X: np.ndarray, labels: np.ndarray, skel: np.ndarray) -> np.ndarray:
    """Per-gene edge-sum rewiring statistic: sum |C_A - C_B| over skeleton edges."""
    CA = corr_matrix(X[labels == 0])
    CB = corr_matrix(X[labels == 1])
    if USE_FISHER_Z:
        CA, CB = fisher_z(CA), fisher_z(CB)
    delta = np.abs(CA - CB)
    delta[~skel] = 0.0
    return delta.sum(axis=1)


# --------------------------------------------------------------------------
# Main entry point  --  benchmark.py and run_benchmark.py call this
# --------------------------------------------------------------------------

def run_methodology(X: np.ndarray, labels: np.ndarray, seed: int = 0) -> dict:
    """Detect silent shifters in a two-condition expression matrix.

    Returns a dict with per-gene arrays:
      ``score``       rewiring statistic (higher = more rewired)
      ``pvalue``      permutation p-value for rewiring
      ``qvalue``      BH-FDR q-value for rewiring
      ``de_qvalue``   BH-FDR q-value for differential expression
      ``call``        bool, True = called a SILENT SHIFTER
    plus ``knobs`` for logging.
    """
    rng = np.random.default_rng(seed)
    Xc = _maybe_center(X, labels)

    # Shared skeleton from the pooled (label-independent) correlation matrix.
    skel = build_skeleton(corr_matrix(Xc), TOPK)

    obs = _rewiring_stat(Xc, labels, skel)

    # Label-permutation null with a POOLED null distribution. We keep the full
    # null matrix, standardise each gene's statistic by its own permutation
    # mean/sd, then pool every gene's permuted z-scores into one null. This
    # gives p-value resolution ~1/(N_PERM*G) instead of ~1/N_PERM, so genuinely
    # rewired genes can survive BH-FDR -- a per-gene empirical p floor of
    # 1/(N_PERM+1) otherwise makes FDR significance unreachable over a panel of
    # hundreds of genes.
    G = X.shape[1]
    null = np.empty((N_PERM, G))
    for i in range(N_PERM):
        perm = rng.permutation(labels)
        null[i] = _rewiring_stat(Xc, perm, skel)
    mu = null.mean(axis=0)
    sd = null.std(axis=0)
    sd[sd == 0] = 1.0
    z_obs = (obs - mu) / sd
    pooled = np.sort(((null - mu) / sd).ravel())
    n_pool = pooled.size
    ge = n_pool - np.searchsorted(pooled, z_obs, side="left")
    pval = (1 + ge) / (1 + n_pool)
    qval = bh_fdr(pval)

    # Differential expression -- on the ORIGINAL (un-centered) matrix.
    de_q = differential_expression(X, labels)

    # Silent shifter = significantly rewired AND not differentially expressed.
    call = (qval <= FDR_ALPHA) & (de_q > DE_ALPHA)

    return {
        "score": obs,
        "pvalue": pval,
        "qvalue": qval,
        "de_qvalue": de_q,
        "call": call,
        "knobs": {
            "TOPK": TOPK, "N_PERM": N_PERM, "USE_FISHER_Z": USE_FISHER_Z,
            "CENTER_WITHIN_CONDITION": CENTER_WITHIN_CONDITION,
            "FDR_ALPHA": FDR_ALPHA, "DE_ALPHA": DE_ALPHA,
        },
    }


if __name__ == "__main__":
    from simulate import simulate

    d = simulate(n_per_bin=80, seed=0)
    res = run_methodology(d.X, d.labels, seed=0)
    call = res["call"]
    print(f"knobs: {res['knobs']}")
    print(f"planted rewired (silent shifters) : {d.truth_mask.sum()}")
    print(f"planted DE-confounders            : {d.de_mask.sum()}")
    print(f"silent-shifter calls              : {call.sum()}")
    print(f"  true positives (rewired)        : {(call & d.truth_mask).sum()}")
    print(f"  false: background genes         : "
          f"{(call & ~d.truth_mask & ~d.de_mask).sum()}")
    print(f"  false: DE-confounders mis-called : {(call & d.de_mask).sum()}")
