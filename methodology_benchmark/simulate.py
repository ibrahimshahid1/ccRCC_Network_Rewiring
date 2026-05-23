"""
Synthetic co-expression rewiring simulator.
===========================================

Generates two-condition gene-expression matrices with *planted* co-expression
rewiring, so that a network-rewiring method can be scored against known ground
truth.

Design goals
------------
1. **Rewiring, not differential expression.** Every gene has marginal mean 0
   and marginal variance 1 in *both* conditions. What changes for a rewired
   gene is only its *co-expression partners* -- i.e. its local network
   topology. This isolates exactly the signal the RRRM-2 Phase 2/3/6 network
   methodology claims to detect ("silent shifters": high rewiring, DE-null).

2. **Known truth.** The simulator returns the exact set of rewired gene
   indices, so sensitivity and false-positive rate are both measurable.

3. **A null variant.** With ``null=True`` no genes are rewired; the two
   conditions are draws from the *same* covariance. This is used to measure
   the empirical false-positive rate / calibration of a method.

Model
-----
Latent-factor expression model. For a sample in a given condition::

    x_g = bg_loading * F_bg[module(g)]  +  rw_load_g * F_rw  +  noise_g

* ``F_bg`` are background co-expression factors (shared by both conditions ->
  these genes are TRUE NEGATIVES, stable structure).
* ``F_rw`` is a rewiring factor. A gene only loads on it in the condition
  where its module is "co-expressed".
* ``noise_g`` private variance is set so total variance is exactly 1 in every
  condition (DE-null, equal-variance).

Two disjoint modules are planted:
* ``mod_A`` is co-expressed in condition A, decorrelated in condition B.
* ``mod_B`` is co-expressed in condition B, decorrelated in condition A.
Using one gained + one lost module keeps the global edge count balanced, so a
method cannot win by simply detecting "condition A has more edges".
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class SimConfig:
    """Parameters for one synthetic dataset."""

    n_per_bin: int = 20           # samples per condition (the key knob to sweep)
    n_genes: int = 600            # total genes in the panel
    n_bg_modules: int = 24        # number of background co-expression modules
    module_size: int = 30         # genes per planted rewired module
    bg_loading: float = 0.60      # loading of every gene on its background factor
    rewiring_strength: float = 0.65  # loading of a rewired gene on the rewire factor
    null: bool = False            # if True, plant no rewiring (for FPR / calibration)
    seed: int = 0


@dataclass
class SimData:
    """Output of one simulation."""

    X: np.ndarray                 # (2*n_per_bin, n_genes) expression matrix
    labels: np.ndarray            # (2*n_per_bin,) condition labels, 0 = A, 1 = B
    truth_mask: np.ndarray        # (n_genes,) bool, True for planted rewired genes
    rewired_genes: np.ndarray     # indices of planted rewired genes
    config: SimConfig = field(default_factory=SimConfig)


def _gen_condition(
    n: int,
    n_genes: int,
    bg_assign: np.ndarray,
    n_bg_modules: int,
    bg_loading: float,
    rw_members: np.ndarray,
    rw_loading: float,
    rng: np.random.Generator,
) -> np.ndarray:
    """Draw ``n`` samples for one condition.

    ``rw_members`` are the genes that load on this condition's rewire factor
    (i.e. the module that is co-expressed in this condition).
    """
    bg_factors = rng.standard_normal((n, n_bg_modules))      # (n, n_bg_modules)
    rw_factor = rng.standard_normal((n, 1))                  # (n, 1) one shared factor

    rw_load_vec = np.zeros(n_genes)
    rw_load_vec[rw_members] = rw_loading

    # Private variance keeps every gene's total variance at exactly 1.0.
    priv_var = 1.0 - bg_loading**2 - rw_load_vec**2
    if np.any(priv_var < 0):
        raise ValueError(
            "bg_loading**2 + rewiring_strength**2 must be < 1 "
            f"(got {bg_loading**2 + rw_loading**2:.3f})"
        )
    priv_sd = np.sqrt(priv_var)
    private = rng.standard_normal((n, n_genes))

    X = (
        bg_loading * bg_factors[:, bg_assign]
        + rw_load_vec[None, :] * rw_factor
        + priv_sd[None, :] * private
    )
    return X


def simulate(config: SimConfig | None = None, **overrides) -> SimData:
    """Generate one synthetic two-condition dataset.

    Parameters may be passed as a :class:`SimConfig` or as keyword overrides,
    e.g. ``simulate(n_per_bin=5, seed=3)``.
    """
    if config is None:
        config = SimConfig()
    if overrides:
        config = SimConfig(**{**config.__dict__, **overrides})

    rng = np.random.default_rng(config.seed)
    G = config.n_genes

    # Assign every gene to a background co-expression module.
    bg_assign = rng.integers(0, config.n_bg_modules, size=G)

    # Pick two disjoint planted modules.
    perm = rng.permutation(G)
    mod_A = perm[: config.module_size]                       # co-expressed in A
    mod_B = perm[config.module_size : 2 * config.module_size]  # co-expressed in B
    rewired = np.concatenate([mod_A, mod_B])

    rw = 0.0 if config.null else config.rewiring_strength
    if config.null:
        mod_A = np.array([], dtype=int)
        mod_B = np.array([], dtype=int)
        rewired = np.array([], dtype=int)

    XA = _gen_condition(
        config.n_per_bin, G, bg_assign, config.n_bg_modules,
        config.bg_loading, mod_A, rw, rng,
    )
    XB = _gen_condition(
        config.n_per_bin, G, bg_assign, config.n_bg_modules,
        config.bg_loading, mod_B, rw, rng,
    )

    X = np.vstack([XA, XB])
    labels = np.concatenate([
        np.zeros(config.n_per_bin, dtype=int),
        np.ones(config.n_per_bin, dtype=int),
    ])

    truth_mask = np.zeros(G, dtype=bool)
    truth_mask[rewired] = True

    return SimData(
        X=X,
        labels=labels,
        truth_mask=truth_mask,
        rewired_genes=np.sort(rewired),
        config=config,
    )


if __name__ == "__main__":
    # Quick self-check: rewired genes must NOT be differentially expressed.
    d = simulate(n_per_bin=200, seed=1)
    mean_diff = np.abs(d.X[d.labels == 0].mean(0) - d.X[d.labels == 1].mean(0))
    var_diff = np.abs(d.X[d.labels == 0].var(0) - d.X[d.labels == 1].var(0))
    print(f"genes={d.config.n_genes}  rewired={d.truth_mask.sum()}")
    print(f"max |mean(A) - mean(B)|  = {mean_diff.max():.4f}  (should be small)")
    print(f"max |var(A)  - var(B)|   = {var_diff.max():.4f}  (should be small)")
    print(f"rewired-gene mean |Dmean| = {mean_diff[d.truth_mask].mean():.4f}")
    print(f"other-gene   mean |Dmean| = {mean_diff[~d.truth_mask].mean():.4f}")
