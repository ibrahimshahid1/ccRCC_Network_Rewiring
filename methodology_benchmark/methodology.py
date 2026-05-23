"""
methodology.py  --  THE SINGLE AGENT-EDITABLE FILE
==================================================

This is the analogue of ``train.py`` in Karpathy's autoresearch repo. The
autoresearch loop edits *this file and only this file*, trying to raise the
``benchmark_score`` reported by ``benchmark.py`` while keeping the calibration
gates green.

It implements a **silent-shifter detector**: genes whose co-expression network
neighbourhood is rewired between two conditions but whose mean expression is
NOT differentially expressed. That is the analysis we will run on real ccRCC
data (TCGA KIRC / CPTAC) to ask which genes rewire with tumour aggressiveness
without showing up in a standard differential-expression scan.

Three rewiring statistics are implemented, selected by the ``STATISTIC`` knob.
All three feed the same shared machinery: shared skeleton -> per-gene rewiring
score -> label-permutation null -> pooled BH-FDR -> DE filter.

  * ``edge_sum``  -- per-gene sum |C_A - C_B| over skeleton edges
                     (METHODOLOGY.md Phase 6 edge-sum node rewiring).
  * ``lioness``   -- LIONESS single-sample networks aggregated to per-gene node
                     strength, then a between-condition node-strength contrast
                     (METHODOLOGY.md Phase 2 LIONESS layer).
  * ``spectral``  -- node2vec-family: each condition's network is embedded
                     (spectral embedding, the matrix-factorisation that node2vec
                     approximates), the embeddings are Procrustes-aligned, and
                     the per-gene displacement is the rewiring score
                     (METHODOLOGY.md Phase 3 node2vec + Procrustes layer).

What the loop MAY do: change the knobs, change a statistic, change the
skeleton, change the permutation/FDR scheme, combine statistics, etc.
What the loop MUST NOT do: edit benchmark.py, simulate.py, or score.py; weaken
a gate; or tune anything against real data.
"""

from __future__ import annotations

import numpy as np
from scipy import stats

# ==========================================================================
# KNOBS  --  the autoresearch loop tunes these (and the code below)
# ==========================================================================
STATISTIC = "edge_sum"        # "edge_sum" | "lioness" | "spectral"
SKELETON = "pooled"           # "pooled" | "condition_union"
TOPK = 120                    # skeleton neighbours kept per gene
N_PERM = 150                  # label permutations for the rewiring null
                              #   NOTE: "spectral" recomputes embeddings every
                              #   permutation -- use a smaller N_PERM (~30-50)
                              #   for that statistic.
EMBED_DIM = 16                # embedding dimension for STATISTIC="spectral"
USE_FISHER_Z = True           # Fisher-z stabilise correlations before differencing
CENTER_WITHIN_CONDITION = False  # subtract each condition's gene means first
FDR_ALPHA = 0.10              # rewiring BH-FDR threshold for a "rewired" call
DE_ALPHA = 0.10               # a gene with DE q <= this is too "loud" to be silent


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------

def standardize(X: np.ndarray) -> np.ndarray:
    """Z-score each gene (column) over all samples."""
    Xc = X - X.mean(axis=0, keepdims=True)
    sd = Xc.std(axis=0, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    return Xc / sd


def corr_matrix(X: np.ndarray) -> np.ndarray:
    """Gene-by-gene Pearson correlation from a (samples x genes) matrix."""
    Xs = standardize(X)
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


def make_skeleton(X: np.ndarray, labels: np.ndarray) -> np.ndarray:
    """Build the shared skeleton (held fixed across permutations).

    "pooled"          -- top-k from the pooled correlation matrix.
    "condition_union" -- union of each condition's own top-k. A rewired edge
                         that is strong in only one condition has a diluted
                         *pooled* correlation and can miss a pooled top-k cut;
                         the per-condition union keeps it.
    """
    if SKELETON == "pooled":
        return build_skeleton(corr_matrix(X), TOPK)
    if SKELETON == "condition_union":
        sA = build_skeleton(corr_matrix(X[labels == 0]), TOPK)
        sB = build_skeleton(corr_matrix(X[labels == 1]), TOPK)
        return sA | sB
    raise ValueError(f"unknown SKELETON: {SKELETON!r}")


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


def _condition_corrs(X, labels, skel):
    """Per-condition correlation matrices (optionally Fisher-z), masked to skel."""
    CA = corr_matrix(X[labels == 0])
    CB = corr_matrix(X[labels == 1])
    if USE_FISHER_Z:
        CA, CB = fisher_z(CA), fisher_z(CB)
    return CA, CB


# --------------------------------------------------------------------------
# Statistic 1 -- edge-sum node rewiring  (Phase 6)
# --------------------------------------------------------------------------

def _edge_sum_stat(X, labels, skel) -> np.ndarray:
    """Per-gene edge-sum rewiring statistic: sum |C_A - C_B| over skeleton edges."""
    CA, CB = _condition_corrs(X, labels, skel)
    delta = np.abs(CA - CB)
    delta[~skel] = 0.0
    return delta.sum(axis=1)


# --------------------------------------------------------------------------
# Statistic 2 -- LIONESS single-sample node strength  (Phase 2)
# --------------------------------------------------------------------------

def lioness_node_strength(X, skel) -> np.ndarray:
    """LIONESS single-sample networks aggregated to per-gene node strength.

    The LIONESS estimate of sample i's network is
        Q_i = n * C_all  -  (n - 1) * C_(-i)
    where C_(-i) is the correlation matrix with sample i left out (and
    re-standardised). Node strength of gene g in sample i is the sum of
    |Q_i[g,h]| over its skeleton edges. The returned (samples x genes) matrix
    does NOT depend on the condition labels, so permutation only re-splits it,
    which keeps the permutation null fast.
    """
    n, G = X.shape
    C_all = corr_matrix(X)
    idx = np.arange(n)
    S = np.empty((n, G))
    for i in range(n):
        C_i = corr_matrix(X[idx != i])
        Q = np.abs(n * C_all - (n - 1) * C_i)   # single-sample network
        Q[~skel] = 0.0
        S[i] = Q.sum(axis=1)
    return S


def _lioness_stat(node_strength, labels) -> np.ndarray:
    """Between-condition contrast of LIONESS node strength, per gene.

    Uses a plain |mean_A - mean_B|. A Welch t-statistic was tried and is worse:
    co-expression rewiring makes the node strength of a rewired gene
    heteroscedastic (high variance in the condition where its module is
    co-expressed), which inflates the t denominator and deflates exactly the
    genes we want to find. This contrast is weak but unbiased -- improving it
    is open work for the autoresearch loop.
    """
    A = node_strength[labels == 0]
    B = node_strength[labels == 1]
    return np.abs(A.mean(0) - B.mean(0))


# --------------------------------------------------------------------------
# Statistic 3 -- node2vec-family spectral embedding displacement  (Phase 3)
# --------------------------------------------------------------------------

def _spectral_embed(W, dim) -> np.ndarray:
    """Embed a weighted graph by its top eigenvectors of the normalised
    adjacency -- the matrix factorisation that node2vec approximates."""
    d = W.sum(axis=1)
    d[d == 0] = 1.0
    dinv = 1.0 / np.sqrt(d)
    Wn = dinv[:, None] * W * dinv[None, :]
    vals, vecs = np.linalg.eigh(Wn)            # ascending eigenvalues
    idx = np.argsort(np.abs(vals))[::-1][:dim]
    return vecs[:, idx] * np.sqrt(np.abs(vals[idx]))[None, :]


def _procrustes(E_ref, E_mov) -> np.ndarray:
    """Orthogonally align E_mov onto E_ref (rotation + reflection)."""
    U, _, Vt = np.linalg.svd(E_mov.T @ E_ref)
    return E_mov @ (U @ Vt)


def _spectral_stat(X, labels, skel, dim) -> np.ndarray:
    """Per-gene node2vec-style local-neighbourhood displacement between the two
    condition networks, after Procrustes alignment."""
    CA, CB = _condition_corrs(X, labels, skel)
    WA = np.abs(CA) * skel
    WB = np.abs(CB) * skel
    EA = _spectral_embed(WA, dim)
    EB = _procrustes(EA, _spectral_embed(WB, dim))
    return np.linalg.norm(EA - EB, axis=1)


# --------------------------------------------------------------------------
# Statistic dispatch
# --------------------------------------------------------------------------

def _compute_stat(X, labels, skel, precomp) -> np.ndarray:
    """Per-gene rewiring score for the selected STATISTIC and a label vector."""
    if STATISTIC == "edge_sum":
        return _edge_sum_stat(X, labels, skel)
    if STATISTIC == "lioness":
        return _lioness_stat(precomp["node_strength"], labels)
    if STATISTIC == "spectral":
        return _spectral_stat(X, labels, skel, EMBED_DIM)
    raise ValueError(f"unknown STATISTIC: {STATISTIC!r}")


# --------------------------------------------------------------------------
# Main entry point  --  benchmark.py and run_benchmark.py call this
# --------------------------------------------------------------------------

def run_methodology(X: np.ndarray, labels: np.ndarray, seed: int = 0) -> dict:
    """Detect silent shifters in a two-condition expression matrix.

    Returns per-gene arrays: ``score`` (rewiring statistic), ``pvalue`` and
    ``qvalue`` (rewiring FDR), ``de_qvalue`` (differential expression FDR),
    ``call`` (bool, True = SILENT SHIFTER), plus ``knobs`` for logging.
    """
    rng = np.random.default_rng(seed)
    Xc = _maybe_center(X, labels)

    # Shared skeleton (built once on the observed labels, then held fixed).
    skel = make_skeleton(Xc, labels)

    # Label-independent precomputation (keeps the lioness permutation fast).
    precomp = {}
    if STATISTIC == "lioness":
        precomp["node_strength"] = lioness_node_strength(Xc, skel)

    obs = _compute_stat(Xc, labels, skel, precomp)

    # Label-permutation null with a POOLED null distribution: standardise each
    # gene's statistic by its own permutation mean/sd, then pool every gene's
    # permuted z-scores into one null. This gives p-value resolution
    # ~1/(N_PERM*G) instead of ~1/N_PERM, so genuinely rewired genes can
    # survive BH-FDR.
    G = X.shape[1]
    null = np.empty((N_PERM, G))
    for i in range(N_PERM):
        perm = rng.permutation(labels)
        null[i] = _compute_stat(Xc, perm, skel, precomp)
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
            "STATISTIC": STATISTIC, "SKELETON": SKELETON,
            "TOPK": TOPK, "N_PERM": N_PERM,
            "EMBED_DIM": EMBED_DIM, "USE_FISHER_Z": USE_FISHER_Z,
            "CENTER_WITHIN_CONDITION": CENTER_WITHIN_CONDITION,
            "FDR_ALPHA": FDR_ALPHA, "DE_ALPHA": DE_ALPHA,
        },
    }


if __name__ == "__main__":
    from simulate import simulate

    d = simulate(n_per_bin=80, seed=0)
    for stat in ("edge_sum", "lioness", "spectral"):
        STATISTIC = stat
        np_save = N_PERM
        if stat == "spectral":
            N_PERM = 40
        res = run_methodology(d.X, d.labels, seed=0)
        call = res["call"]
        print(f"[{stat:9s}] calls={call.sum():3d}  "
              f"TP={(call & d.truth_mask).sum():3d}  "
              f"FP-bg={(call & ~d.truth_mask & ~d.de_mask).sum():3d}  "
              f"FP-de={(call & d.de_mask).sum():3d}")
        N_PERM = np_save
