"""
Synthetic co-expression rewiring simulator.
===========================================

Generates two-condition gene-expression matrices with *planted* co-expression
rewiring, so a network-rewiring method can be scored against known ground
truth. This is FROZEN harness code -- the autoresearch agent must not edit it.

Three classes of gene are planted:

1. **Rewired genes (the silent shifters -- TRUE POSITIVES).**
   Two disjoint modules. ``mod_A`` is co-expressed in condition A and
   decorrelated in B; ``mod_B`` is the reverse. Their marginal mean and
   variance are held EQUAL across conditions -- only their co-expression
   partners change. This is exactly the "silent shifter" definition from
   ``METHODOLOGY.md``: high rewiring, DE-null.

2. **DE-confounder genes (loud DE -- must NOT be called).**
   A set of genes with a real mean shift between conditions but identical
   co-expression structure. A correct *silent*-shifter detector must reject
   these: they are differentially expressed, not rewired. They make the
   benchmark test the "silent" half of the claim, not just the "shifter" half.

3. **Background genes (TRUE NEGATIVES.)** Stable structure, no mean shift.

A ``null=True`` mode plants no rewiring (DE-confounders still present), used to
measure the empirical false-positive rate / calibration of a method.

Expression model (latent factors), for a sample in a given condition::

    x_g = bg_loading * F_bg[module(g)]  +  rw_load_g * F_rw  +  noise_g
          ( + de_shift  if g is a DE-confounder and condition == B )

Private noise variance is set so every gene's variance is exactly 1 in every
condition (the rewiring signal is variance-preserving and mean-preserving).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class SimConfig:
    """Parameters for one synthetic dataset."""

    n_per_bin: int = 20            # samples per condition (the key knob to sweep)
    n_genes: int = 600             # total genes in the panel
    n_bg_modules: int = 24         # number of background co-expression modules
    module_size: int = 30          # genes per planted rewired module
    n_de_confounders: int = 40     # loud differentially-expressed (not rewired) genes
    de_shift: float = 0.70         # mean shift applied to DE-confounders (in SD units)
    bg_loading: float = 0.60       # loading of every gene on its background factor
    rewiring_strength: float = 0.65  # loading of a rewired gene on the rewire factor
    null: bool = False             # if True, plant no rewiring (for FPR / calibration)
    seed: int = 0


@dataclass
class SimData:
    """Output of one simulation."""

    X: np.ndarray                  # (2*n_per_bin, n_genes) expression matrix
    labels: np.ndarray             # (2*n_per_bin,) condition labels, 0 = A, 1 = B
    truth_mask: np.ndarray         # (n_genes,) bool, True for planted REWIRED genes
    de_mask: np.ndarray            # (n_genes,) bool, True for DE-confounder genes
    rewired_genes: np.ndarray      # indices of planted rewired genes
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
    """Draw ``n`` samples for one condition (before any DE shift is applied)."""
    bg_factors = rng.standard_normal((n, n_bg_modules))
    rw_factor = rng.standard_normal((n, 1))                  # one shared rewire factor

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

    return (
        bg_loading * bg_factors[:, bg_assign]
        + rw_load_vec[None, :] * rw_factor
        + priv_sd[None, :] * private
    )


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

    # Carve out disjoint gene roles from a single permutation.
    perm = rng.permutation(G)
    m = config.module_size
    mod_A = perm[:m]                                     # co-expressed in A
    mod_B = perm[m:2 * m]                                # co-expressed in B
    de_genes = perm[2 * m:2 * m + config.n_de_confounders]  # loud DE, not rewired
    rewired = np.concatenate([mod_A, mod_B])

    rw = 0.0 if config.null else config.rewiring_strength
    if config.null:
        mod_A = np.array([], dtype=int)
        mod_B = np.array([], dtype=int)
        rewired = np.array([], dtype=int)

    XA = _gen_condition(config.n_per_bin, G, bg_assign, config.n_bg_modules,
                        config.bg_loading, mod_A, rw, rng)
    XB = _gen_condition(config.n_per_bin, G, bg_assign, config.n_bg_modules,
                        config.bg_loading, mod_B, rw, rng)

    # Apply the DE confounder: a pure mean shift on condition B, no rewiring.
    XB[:, de_genes] += config.de_shift

    X = np.vstack([XA, XB])
    labels = np.concatenate([
        np.zeros(config.n_per_bin, dtype=int),
        np.ones(config.n_per_bin, dtype=int),
    ])

    truth_mask = np.zeros(G, dtype=bool)
    truth_mask[rewired] = True
    de_mask = np.zeros(G, dtype=bool)
    de_mask[de_genes] = True

    return SimData(
        X=X,
        labels=labels,
        truth_mask=truth_mask,
        de_mask=de_mask,
        rewired_genes=np.sort(rewired),
        config=config,
    )


if __name__ == "__main__":
    # Self-check: rewired genes must be DE-null; DE-confounders must show a shift.
    d = simulate(n_per_bin=200, seed=1)
    A, B = d.X[d.labels == 0], d.X[d.labels == 1]
    dmean = np.abs(A.mean(0) - B.mean(0))
    print(f"genes={d.config.n_genes}  rewired={d.truth_mask.sum()}  "
          f"de_confounders={d.de_mask.sum()}")
    print(f"mean |Dmean|  rewired genes      = {dmean[d.truth_mask].mean():.4f}  (~0)")
    print(f"mean |Dmean|  background genes   = "
          f"{dmean[~d.truth_mask & ~d.de_mask].mean():.4f}  (~0)")
    print(f"mean |Dmean|  DE-confounders     = {dmean[d.de_mask].mean():.4f}  "
          f"(~{d.config.de_shift})")
