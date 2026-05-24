"""
methodology.py  --  THE SINGLE AGENT-EDITABLE FILE
==================================================

Analogue of ``train.py`` in Karpathy's autoresearch repo. The autoresearch loop
edits this file (and only this file) to raise ``benchmark.py``'s
``benchmark_score`` while keeping the calibration gates green.

It detects SILENT SHIFTERS: genes whose co-expression network neighbourhood is
rewired between two conditions while their expression level is unchanged.

The silent-shifter definition is the redefined, rigorous one:

  rewired      -- the per-gene rewiring statistic is significant under a
                  label-permutation null (BH-FDR q <= FDR_ALPHA), computed
                  AFTER composition adjustment (see below);

  expression-  -- a two-one-sided-test (TOST) of equivalence POSITIVELY
  equivalent      establishes that the gene's expression change lies within a
                  fixed biological margin EQUIV_MARGIN (equivalence p <=
                  EQUIV_ALPHA). This replaces the old "DE test not significant"
                  filter, which was sample-size unstable (it accepted whatever
                  the DE test was too weak to catch). TOST is a positive claim
                  and is conservative -- not anti-conservative -- at small n.

Composition adjustment: bulk-tissue co-expression is confounded by differences
in cell-type mixture between groups (tumour purity, stromal/immune content).
``remove_components`` regresses out the leading sample-space components of the
pooled expression, which carry the mixture axis, so the rewiring statistic
reflects regulatory rewiring rather than a mixture artifact. The number of
components removed (N_COMPONENTS_REMOVED) is a knob the loop tunes against the
benchmark's composition gate.
"""

from __future__ import annotations

import numpy as np
from scipy import stats
from scipy.optimize import nnls

# ==========================================================================
# KNOBS  --  the autoresearch loop tunes these (and the code below)
# ==========================================================================
STATISTIC = "edge_sum"        # "edge_sum" | "lioness" | "spectral"
SKELETON = "pooled"           # "pooled" | "condition_union"
TOPK = 120                    # skeleton neighbours kept per gene
N_PERM = 150                  # label permutations for the rewiring null
EMBED_DIM = 16                # embedding dimension for STATISTIC="spectral"
USE_FISHER_Z = True           # Fisher-z stabilise correlations before differencing
CENTER_WITHIN_CONDITION = False  # subtract each condition's gene means first
COMPOSITION_ADJUST = "pca"    # "pca" | "proportions" | "deconvolve" | "bmind" | "none"
MALIGNANT_INDEX = 0           # which reference row is the compartment of interest
BMIND_SHRINKAGE = 1.0         # Bayesian prior strength for COMPOSITION_ADJUST="bmind"
N_COMPONENTS_REMOVED = 3      # leading components removed when COMPOSITION_ADJUST="pca"
FDR_ALPHA = 0.10              # rewiring BH-FDR threshold for a "rewired" call
EQUIV_MARGIN = 0.30           # expression-equivalence margin (log2 / SD units)
EQUIV_ALPHA = 0.05            # TOST significance for "expression-equivalent"


def get_knobs() -> dict:
    """Current knob values (for logging by benchmark.py)."""
    return {k: globals()[k] for k in (
        "STATISTIC", "SKELETON", "TOPK", "N_PERM", "EMBED_DIM", "USE_FISHER_Z",
        "CENTER_WITHIN_CONDITION", "COMPOSITION_ADJUST", "N_COMPONENTS_REMOVED",
        "BMIND_SHRINKAGE", "FDR_ALPHA", "EQUIV_MARGIN", "EQUIV_ALPHA")}


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------

def standardize(X: np.ndarray) -> np.ndarray:
    Xc = X - X.mean(axis=0, keepdims=True)
    sd = Xc.std(axis=0, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    return Xc / sd


def corr_matrix(X: np.ndarray) -> np.ndarray:
    Xs = standardize(X)
    C = (Xs.T @ Xs) / X.shape[0]
    np.clip(C, -1.0, 1.0, out=C)
    return C


def fisher_z(C: np.ndarray) -> np.ndarray:
    return np.arctanh(np.clip(C, -0.999999, 0.999999))


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = p.size
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    q_sorted = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n)
    q[order] = np.clip(q_sorted, 0.0, 1.0)
    return q


def build_skeleton(C: np.ndarray, topk: int) -> np.ndarray:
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
    """Shared skeleton, built once on the observed labels then held fixed."""
    if SKELETON == "pooled":
        return build_skeleton(corr_matrix(X), TOPK)
    if SKELETON == "condition_union":
        sA = build_skeleton(corr_matrix(X[labels == 0]), TOPK)
        sB = build_skeleton(corr_matrix(X[labels == 1]), TOPK)
        return sA | sB
    raise ValueError(f"unknown SKELETON: {SKELETON!r}")


def _maybe_center(X: np.ndarray, labels: np.ndarray) -> np.ndarray:
    if not CENTER_WITHIN_CONDITION:
        return X
    Xc = X.copy()
    for c in np.unique(labels):
        m = labels == c
        Xc[m] = Xc[m] - Xc[m].mean(axis=0, keepdims=True)
    return Xc


def remove_components(X: np.ndarray, k: int) -> np.ndarray:
    """Composition adjustment: regress out the top-k sample-space components.

    Bulk-tissue cell-mixture variation is a leading axis of expression
    covariation; projecting it out leaves a residual whose co-expression
    reflects within-state regulation rather than the mixture. Done on the
    pooled matrix (label-independent), so it does not bias the permutation
    null.
    """
    if k <= 0:
        return X
    Xc = X - X.mean(axis=0, keepdims=True)
    U, _, _ = np.linalg.svd(Xc, full_matrices=False)
    k = int(min(k, U.shape[1] - 1))
    proj = U[:, :k] @ (U[:, :k].T @ Xc)
    return Xc - proj


def estimate_proportions(X: np.ndarray, reference: np.ndarray) -> np.ndarray:
    """Per-sample cell-type proportions by non-negative least squares against a
    cell-type reference -- the deconvolution step (MuSiC/CIBERSORT in spirit)."""
    Rt = reference.T                                  # (genes, cell_types)
    P = np.zeros((X.shape[0], reference.shape[0]))
    for i in range(X.shape[0]):
        p, _ = nnls(Rt, X[i])
        s = p.sum()
        P[i] = p / s if s > 0 else np.full(reference.shape[0], 1.0 / len(p))
    return P


def adjust_composition(X: np.ndarray, reference) -> np.ndarray:
    """Composition control. Returns a mean-centred, composition-adjusted matrix.

    "pca"         -- regress out the top sample-space components (blind).
    "proportions" -- deconvolve per-sample cell-type proportions against the
                     reference, then regress those proportions out (removes the
                     linear composition axis).
    "deconvolve"  -- the deconvolution-anchored adjustment: estimate
                     proportions, subtract the non-target compartments'
                     contribution, and divide by the target-compartment
                     proportion to RECOVER the target (malignant) compartment's
                     expression. Rewiring is then detected within that
                     compartment, where there is no mixture left to confound it.
    "none"        -- centre only.
    """
    Xc = X - X.mean(axis=0, keepdims=True)
    if COMPOSITION_ADJUST == "none":
        return Xc
    if COMPOSITION_ADJUST == "pca" or reference is None:
        return remove_components(X, N_COMPONENTS_REMOVED)
    if COMPOSITION_ADJUST == "proportions":
        P = estimate_proportions(X, reference)
        Pc = P - P.mean(axis=0, keepdims=True)
        B, *_ = np.linalg.lstsq(Pc, Xc, rcond=None)
        return Xc - Pc @ B
    if COMPOSITION_ADJUST == "deconvolve":
        P = estimate_proportions(X, reference)
        others = [c for c in range(reference.shape[0]) if c != MALIGNANT_INDEX]
        nonmalig = P[:, others] @ reference[others]        # mixture contribution
        p_target = np.clip(P[:, MALIGNANT_INDEX:MALIGNANT_INDEX + 1], 0.05, None)
        recovered = (X - nonmalig) / p_target              # target compartment
        return recovered - recovered.mean(axis=0, keepdims=True)
    if COMPOSITION_ADJUST == "bmind":
        # bMIND-style high-resolution deconvolution. Closed-form linear-Gaussian
        # posterior mean for the target compartment: a prior centred on the
        # reference profile regularises the per-sample estimate, which is what
        # the naive "deconvolve" lacked. With prior e ~ N(mu, tau^2 I) and
        # noise sigma^2, the posterior weight on the bulk residual is
        #   w_i = p_target,i / (||p_i||^2 + lambda),  lambda = sigma^2 / tau^2.
        # lambda -> 0 recovers the (noise-amplifying) naive estimate; large
        # lambda shrinks the estimate to the reference. BMIND_SHRINKAGE is
        # lambda and is tuned by the loop.
        P = estimate_proportions(X, reference)
        resid = X - P @ reference                          # bulk minus prior mean
        pnorm2 = (P ** 2).sum(axis=1, keepdims=True)
        w = P[:, MALIGNANT_INDEX:MALIGNANT_INDEX + 1] / (pnorm2 + BMIND_SHRINKAGE)
        recovered = reference[MALIGNANT_INDEX][None, :] + w * resid
        return recovered - recovered.mean(axis=0, keepdims=True)
    raise ValueError(f"unknown COMPOSITION_ADJUST: {COMPOSITION_ADJUST!r}")


# --------------------------------------------------------------------------
# Expression-change tests (on the ORIGINAL expression)
# --------------------------------------------------------------------------

def _welch(X, labels):
    A, B = X[labels == 0], X[labels == 1]
    nA, nB = A.shape[0], B.shape[0]
    mA, mB = A.mean(0), B.mean(0)
    vA, vB = A.var(0, ddof=1), B.var(0, ddof=1)
    se = np.sqrt(vA / nA + vB / nB)
    se[se == 0] = 1e-12
    df = (vA / nA + vB / nB) ** 2 / (
        (vA / nA) ** 2 / (nA - 1) + (vB / nB) ** 2 / (nB - 1))
    return (mA - mB), se, df


def differential_expression(X, labels) -> np.ndarray:
    """BH-FDR q-values of a Welch DE test (reported for context)."""
    d, se, df = _welch(X, labels)
    p = 2.0 * stats.t.sf(np.abs(d / se), df)
    return bh_fdr(p)


def equivalence_pvalue(X, labels, margin) -> np.ndarray:
    """TOST equivalence p-value per gene.

    Tests whether the expression difference lies within +/- margin. A small
    value POSITIVELY establishes the gene is expression-equivalent. Unlike
    "DE test not significant", this is sample-size stable: more data makes the
    call more confident, and small n is conservative (will not declare
    equivalence without evidence).
    """
    d, se, df = _welch(X, labels)
    t_low = (d + margin) / se          # H0: d <= -margin
    t_high = (d - margin) / se         # H0: d >= +margin
    p_low = stats.t.sf(t_low, df)
    p_high = stats.t.cdf(t_high, df)
    return np.maximum(p_low, p_high)


# --------------------------------------------------------------------------
# Rewiring statistics
# --------------------------------------------------------------------------

def _condition_corrs(X, labels):
    CA = corr_matrix(X[labels == 0])
    CB = corr_matrix(X[labels == 1])
    if USE_FISHER_Z:
        CA, CB = fisher_z(CA), fisher_z(CB)
    return CA, CB


def _edge_sum_stat(X, labels, skel) -> np.ndarray:
    CA, CB = _condition_corrs(X, labels)
    delta = np.abs(CA - CB)
    delta[~skel] = 0.0
    return delta.sum(axis=1)


def lioness_node_strength(X, skel) -> np.ndarray:
    n, G = X.shape
    C_all = corr_matrix(X)
    idx = np.arange(n)
    S = np.empty((n, G))
    for i in range(n):
        C_i = corr_matrix(X[idx != i])
        Q = np.abs(n * C_all - (n - 1) * C_i)
        Q[~skel] = 0.0
        S[i] = Q.sum(axis=1)
    return S


def _lioness_stat(node_strength, labels) -> np.ndarray:
    A = node_strength[labels == 0]
    B = node_strength[labels == 1]
    return np.abs(A.mean(0) - B.mean(0))


def _spectral_embed(W, dim) -> np.ndarray:
    d = W.sum(axis=1)
    d[d == 0] = 1.0
    dinv = 1.0 / np.sqrt(d)
    Wn = dinv[:, None] * W * dinv[None, :]
    vals, vecs = np.linalg.eigh(Wn)
    idx = np.argsort(np.abs(vals))[::-1][:dim]
    return vecs[:, idx] * np.sqrt(np.abs(vals[idx]))[None, :]


def _procrustes(E_ref, E_mov) -> np.ndarray:
    U, _, Vt = np.linalg.svd(E_mov.T @ E_ref)
    return E_mov @ (U @ Vt)


def _spectral_stat(X, labels, skel, dim) -> np.ndarray:
    CA, CB = _condition_corrs(X, labels)
    EA = _spectral_embed(np.abs(CA) * skel, dim)
    EB = _procrustes(EA, _spectral_embed(np.abs(CB) * skel, dim))
    return np.linalg.norm(EA - EB, axis=1)


def _compute_stat(X, labels, skel, precomp) -> np.ndarray:
    if STATISTIC == "edge_sum":
        return _edge_sum_stat(X, labels, skel)
    if STATISTIC == "lioness":
        return _lioness_stat(precomp["node_strength"], labels)
    if STATISTIC == "spectral":
        return _spectral_stat(X, labels, skel, EMBED_DIM)
    raise ValueError(f"unknown STATISTIC: {STATISTIC!r}")


# --------------------------------------------------------------------------
# Main entry point
# --------------------------------------------------------------------------

def run_methodology(X: np.ndarray, labels: np.ndarray, seed: int = 0,
                    reference: np.ndarray | None = None) -> dict:
    """Detect silent shifters in a two-condition expression matrix.

    ``reference`` (cell_types x genes) enables the deconvolution-anchored
    composition adjustment (COMPOSITION_ADJUST="proportions"); on real data it
    is a single-cell-derived cell-type signature matrix. If absent, the blind
    PCA adjustment is used.
    """
    rng = np.random.default_rng(seed)

    # Composition adjustment is on the (label-independent) pooled matrix.
    Xc = _maybe_center(X, labels)
    Xadj = adjust_composition(Xc, reference)

    skel = make_skeleton(Xadj, labels)
    precomp = {}
    if STATISTIC == "lioness":
        precomp["node_strength"] = lioness_node_strength(Xadj, skel)

    obs = _compute_stat(Xadj, labels, skel, precomp)

    # Pooled permutation null for the rewiring statistic.
    G = X.shape[1]
    null = np.empty((N_PERM, G))
    for i in range(N_PERM):
        perm = rng.permutation(labels)
        null[i] = _compute_stat(Xadj, perm, skel, precomp)
    mu, sd = null.mean(0), null.std(0)
    sd[sd == 0] = 1.0
    z_obs = (obs - mu) / sd
    pooled = np.sort(((null - mu) / sd).ravel())
    ge = pooled.size - np.searchsorted(pooled, z_obs, side="left")
    pval = (1 + ge) / (1 + pooled.size)
    qval = bh_fdr(pval)

    # Expression-change tests on the ORIGINAL expression.
    de_q = differential_expression(X, labels)
    equiv_p = equivalence_pvalue(X, labels, EQUIV_MARGIN)

    # Silent shifter = significantly rewired AND positively expression-equivalent.
    call = (qval <= FDR_ALPHA) & (equiv_p <= EQUIV_ALPHA)

    return {
        "score": obs,
        "pvalue": pval,
        "qvalue": qval,
        "de_qvalue": de_q,
        "equiv_pvalue": equiv_p,
        "call": call,
        "knobs": get_knobs(),
    }


if __name__ == "__main__":
    from simulate import simulate

    d = simulate(n_per_bin=120, seed=0)
    res = run_methodology(d.X, d.labels, seed=0)
    call = res["call"]
    bg = ~d.truth_mask & ~d.de_mask & ~d.composition_mask
    print(f"knobs: {res['knobs']}")
    print(f"planted rewired={d.truth_mask.sum()}  de={d.de_mask.sum()}  "
          f"composition={d.composition_mask.sum()}")
    print(f"silent-shifter calls           : {call.sum()}")
    print(f"  true positives (rewired)     : {(call & d.truth_mask).sum()}")
    print(f"  false: background            : {(call & bg).sum()}")
    print(f"  false: DE-confounders        : {(call & d.de_mask).sum()}")
    print(f"  false: composition-confounders: {(call & d.composition_mask).sum()}")
