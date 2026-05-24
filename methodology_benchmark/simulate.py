"""
Synthetic co-expression rewiring simulator.
===========================================

Generates two-condition gene-expression matrices with *planted* co-expression
rewiring, so a network-rewiring method can be scored against known ground
truth. This is FROZEN harness code -- the autoresearch agent must not edit it.

Four classes of gene are planted:

1. **Rewired genes (the silent shifters -- TRUE POSITIVES).**
   Two disjoint modules, co-expressed in one condition and decorrelated in the
   other. Marginal mean and variance are held EQUAL across conditions -- only
   the co-expression partners change. This is the genuine silent-shifter
   signal: a regulatory rewiring with no expression change.

2. **DE-confounder genes (loud DE -- must NOT be called).**
   A real mean shift, unchanged co-expression. A correct silent-shifter
   detector must reject them: they are differentially expressed, not rewired.

3. **Composition-confounder genes (mixture artifact -- must NOT be called).**
   These load on shared "cell-type-composition" factors whose VARIANCE differs
   between conditions. Their pairwise correlations therefore differ between
   conditions -- they look rewired -- but this is a bulk-tissue mixture
   artifact, not regulation. There are SEVERAL such factors
   (``n_composition_factors``, default 3), modelling the multiple independent
   mixture axes of real bulk tissue -- tumour purity, immune infiltration,
   stromal content. A correct detector must reject all of them, which requires
   adjusting for more than one component.

4. **Background genes (TRUE NEGATIVES).** Stable structure, no shift.

A ``null`` mode plants no rewiring (classes 2-4 stay present), so the
composition and DE confounders can be scored against a no-true-signal baseline.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class SimConfig:
    """Parameters for one synthetic dataset."""

    n_per_bin: int = 20            # samples per condition
    n_genes: int = 600             # total genes in the panel
    n_bg_modules: int = 24         # background co-expression modules
    module_size: int = 30          # genes per planted rewired module
    n_de_confounders: int = 40     # loud DE genes (not rewired)
    de_shift: float = 0.70         # mean shift applied to DE-confounders
    n_composition_genes: int = 210  # genes driven by the cell-mixture factors
    n_composition_factors: int = 3  # independent mixture axes (purity/immune/stroma)
    composition_loading: float = 0.55   # gene loading on its composition factor
    composition_imbalance: float = 0.60  # composition factor SD is (1+this) in B
    bg_loading: float = 0.60       # loading of every gene on its background factor
    rewiring_strength: float = 0.65  # loading of a rewired gene on the rewire factor
    null: bool = False             # if True, plant no rewiring
    seed: int = 0


@dataclass
class SimData:
    """Output of one simulation."""

    X: np.ndarray                  # (2*n_per_bin, n_genes) expression matrix
    labels: np.ndarray             # (2*n_per_bin,) condition labels, 0 = A, 1 = B
    truth_mask: np.ndarray         # (n_genes,) bool, True for planted REWIRED genes
    de_mask: np.ndarray            # (n_genes,) bool, True for DE-confounder genes
    composition_mask: np.ndarray   # (n_genes,) bool, True for composition genes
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
    comp_load_vec: np.ndarray,
    comp_factor_of: np.ndarray,
    n_comp_factors: int,
    comp_std: float,
    rng: np.random.Generator,
) -> np.ndarray:
    """Draw ``n`` samples for one condition (before any DE shift is applied).

    ``comp_std`` is the standard deviation of the composition factors in this
    condition -- differing it between conditions makes the composition genes
    look (spuriously) rewired. There are ``n_comp_factors`` such factors.
    """
    bg_factors = rng.standard_normal((n, n_bg_modules))
    rw_factor = rng.standard_normal((n, 1))
    comp_factors = rng.standard_normal((n, n_comp_factors)) * comp_std

    rw_load_vec = np.zeros(n_genes)
    rw_load_vec[rw_members] = rw_loading

    priv_var = 1.0 - bg_loading**2 - rw_load_vec**2 - comp_load_vec**2
    if np.any(priv_var < 0):
        raise ValueError("loadings exceed unit variance budget")
    priv_sd = np.sqrt(priv_var)
    private = rng.standard_normal((n, n_genes))

    # each composition gene loads on the one factor it is assigned to
    comp_contrib = comp_factors[:, comp_factor_of]            # (n, n_genes)

    return (
        bg_loading * bg_factors[:, bg_assign]
        + rw_load_vec[None, :] * rw_factor
        + comp_load_vec[None, :] * comp_contrib
        + priv_sd[None, :] * private
    )


def simulate(config: SimConfig | None = None, **overrides) -> SimData:
    """Generate one synthetic two-condition dataset."""
    if config is None:
        config = SimConfig()
    if overrides:
        config = SimConfig(**{**config.__dict__, **overrides})

    rng = np.random.default_rng(config.seed)
    G = config.n_genes
    bg_assign = rng.integers(0, config.n_bg_modules, size=G)

    # Carve disjoint gene roles from one permutation.
    perm = rng.permutation(G)
    m = config.module_size
    nd = config.n_de_confounders
    nc = config.n_composition_genes
    mod_A = perm[:m]
    mod_B = perm[m:2 * m]
    de_genes = perm[2 * m:2 * m + nd]
    comp_genes = perm[2 * m + nd:2 * m + nd + nc]
    rewired = np.concatenate([mod_A, mod_B])

    rw = 0.0 if config.null else config.rewiring_strength
    if config.null:
        mod_A = np.array([], dtype=int)
        mod_B = np.array([], dtype=int)
        rewired = np.array([], dtype=int)

    # Composition genes load on the composition factors in BOTH conditions;
    # the factors' SD is 1.0 in A and (1 + imbalance) in B. Each composition
    # gene is assigned (round-robin) to one of n_composition_factors axes.
    K = max(1, config.n_composition_factors)
    comp_load_vec = np.zeros(G)
    comp_load_vec[comp_genes] = config.composition_loading
    comp_factor_of = np.zeros(G, dtype=int)
    comp_factor_of[comp_genes] = np.arange(len(comp_genes)) % K

    comp_std_B = 1.0 + config.composition_imbalance
    XA = _gen_condition(config.n_per_bin, G, bg_assign, config.n_bg_modules,
                        config.bg_loading, mod_A, rw,
                        comp_load_vec, comp_factor_of, K, 1.0, rng)
    XB = _gen_condition(config.n_per_bin, G, bg_assign, config.n_bg_modules,
                        config.bg_loading, mod_B, rw,
                        comp_load_vec, comp_factor_of, K, comp_std_B, rng)

    # DE confounder: a pure mean shift on condition B.
    XB[:, de_genes] += config.de_shift

    X = np.vstack([XA, XB])
    labels = np.concatenate([np.zeros(config.n_per_bin, dtype=int),
                             np.ones(config.n_per_bin, dtype=int)])

    truth_mask = np.zeros(G, dtype=bool)
    truth_mask[rewired] = True
    de_mask = np.zeros(G, dtype=bool)
    de_mask[de_genes] = True
    composition_mask = np.zeros(G, dtype=bool)
    composition_mask[comp_genes] = True

    return SimData(
        X=X, labels=labels, truth_mask=truth_mask, de_mask=de_mask,
        composition_mask=composition_mask, rewired_genes=np.sort(rewired),
        config=config,
    )


if __name__ == "__main__":
    d = simulate(n_per_bin=200, seed=1)
    A, B = d.X[d.labels == 0], d.X[d.labels == 1]
    dmean = np.abs(A.mean(0) - B.mean(0))
    print(f"genes={d.config.n_genes}  rewired={d.truth_mask.sum()}  "
          f"de={d.de_mask.sum()}  composition={d.composition_mask.sum()}")
    print(f"mean |Dmean| rewired      = {dmean[d.truth_mask].mean():.3f} (~0)")
    print(f"mean |Dmean| composition  = {dmean[d.composition_mask].mean():.3f} (~0)")
    print(f"mean |Dmean| DE genes     = {dmean[d.de_mask].mean():.3f} "
          f"(~{d.config.de_shift})")
    # composition genes should show a between-condition variance change
    dvar = np.abs(A.var(0) - B.var(0))
    bg = ~d.truth_mask & ~d.de_mask & ~d.composition_mask
    print(f"mean |Dvar|  composition  = {dvar[d.composition_mask].mean():.3f}")
    print(f"mean |Dvar|  background   = {dvar[bg].mean():.3f}")
