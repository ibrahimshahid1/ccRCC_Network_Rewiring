"""
Synthetic cell-mixture simulator (pseudobulk with planted rewiring).
====================================================================

FROZEN harness code -- the autoresearch agent must not edit it.

This replaces the earlier latent-factor simulator with a genuine **cell
mixture**, mirroring the RRRM-2 deconvolution / pseudobulk-test design: each
bulk sample is a proportion-weighted sum of cell-type-specific expression
profiles. This is what makes the harness able to test a deconvolution-anchored
methodology against ground truth.

Structure
---------
* ``n_cell_types`` compartments; compartment 0 is **malignant**.
* The **planted rewiring lives in the malignant compartment**: two gene modules
  co-expressed in condition A and decorrelated in B, mean- and variance-matched
  (the genuine silent-shifter signal).
* Non-malignant compartments (immune / stromal / endothelial) carry only their
  cell-type identity profile plus noise.
* Per sample, cell-type **proportions** are drawn from a Dirichlet whose mean
  differs between conditions -- this is the cell-composition confound (e.g. a
  shift in tumour purity / immune content between groups).
* The observed bulk matrix is ``X = sum_c proportion_c * compartment_c``.

Ground-truth gene classes
-------------------------
* ``truth_mask``        -- planted rewired genes (malignant-compartment).
* ``de_mask``           -- malignant-compartment mean shift (loud DE).
* ``composition_mask``  -- marker genes of non-malignant compartments; these
                           co-vary with the (condition-shifted) proportions and
                           so look rewired in bulk without any regulation.

``reference`` (n_cell_types x n_genes) holds the cell-type mean profiles -- the
analogue of a single-cell reference for deconvolution. A ``null`` mode plants no
rewiring (confounders stay).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class SimConfig:
    n_per_bin: int = 20             # samples per condition
    n_genes: int = 600              # genes
    n_cell_types: int = 4           # compartments; 0 = malignant
    n_bg_modules: int = 20          # malignant-compartment background modules
    module_size: int = 30           # genes per planted rewired module
    n_de_confounders: int = 40      # malignant-compartment loud-DE genes
    de_shift: float = 1.10          # mean shift on DE genes (malignant compartment)
    marker_fraction: float = 0.55   # fraction of genes that are cell-type markers
    marker_boost: float = 2.0       # added mean for a gene in its marker cell type
    bg_loading: float = 0.60        # malignant background-module loading
    rewiring_strength: float = 0.65  # malignant rewired-module loading
    malignant_frac_A: float = 0.62  # mean malignant proportion, condition A
    malignant_frac_B: float = 0.45  # mean malignant proportion, condition B (confound)
    dirichlet_conc: float = 9.0     # Dirichlet concentration (proportion spread)
    null: bool = False
    seed: int = 0


@dataclass
class SimData:
    X: np.ndarray                   # (2*n_per_bin, n_genes) observed bulk mixture
    labels: np.ndarray              # condition labels, 0 = A, 1 = B
    truth_mask: np.ndarray          # planted rewired genes (malignant)
    de_mask: np.ndarray             # malignant-compartment DE genes
    composition_mask: np.ndarray    # non-malignant marker genes
    proportions: np.ndarray         # (2*n_per_bin, n_cell_types) true proportions
    reference: np.ndarray           # (n_cell_types, n_genes) cell-type mean profiles
    rewired_genes: np.ndarray
    config: SimConfig = field(default_factory=SimConfig)


def _malignant_compartment(n, G, mu, bg_assign, n_bg, bg_loading,
                           rw_members, rw_loading, rng):
    """Malignant-cell expression: identity profile + background modules +
    (condition-specific) rewired modules + private noise."""
    bg_factors = rng.standard_normal((n, n_bg))
    rw_factor = rng.standard_normal((n, 1))
    rw_load = np.zeros(G)
    rw_load[rw_members] = rw_loading
    priv_var = np.clip(1.0 - bg_loading**2 - rw_load**2, 1e-6, None)
    priv = rng.standard_normal((n, G))
    return (mu[None, :]
            + bg_loading * bg_factors[:, bg_assign]
            + rw_load[None, :] * rw_factor
            + np.sqrt(priv_var)[None, :] * priv)


def _other_compartment(n, G, mu, rng):
    """Non-malignant cell expression: identity profile + noise."""
    return mu[None, :] + rng.standard_normal((n, G))


def _condition(n, cfg, bg_assign, mod_A_genes, reference, malig_frac,
               de_genes, apply_de, rng):
    """Draw n bulk samples for one condition."""
    G, C = cfg.n_genes, cfg.n_cell_types
    # cell-type proportions: Dirichlet with malignant mean = malig_frac
    other = (1.0 - malig_frac) / (C - 1)
    alpha = np.array([malig_frac] + [other] * (C - 1)) * cfg.dirichlet_conc
    props = rng.dirichlet(alpha, size=n)                       # (n, C)

    # malignant compartment carries the rewiring (mod_A_genes co-expressed here)
    malig = _malignant_compartment(n, G, reference[0], bg_assign, cfg.n_bg_modules,
                                   cfg.bg_loading, mod_A_genes,
                                   cfg.rewiring_strength, rng)
    if apply_de:
        malig[:, de_genes] += cfg.de_shift

    X = props[:, 0:1] * malig
    for c in range(1, C):
        X = X + props[:, c:c + 1] * _other_compartment(n, G, reference[c], rng)
    return X, props


def simulate(config: SimConfig | None = None, **overrides) -> SimData:
    if config is None:
        config = SimConfig()
    if overrides:
        config = SimConfig(**{**config.__dict__, **overrides})
    cfg = config
    rng = np.random.default_rng(cfg.seed)
    G, C = cfg.n_genes, cfg.n_cell_types

    bg_assign = rng.integers(0, cfg.n_bg_modules, size=G)

    # cell-type marker assignment -> reference profiles
    primary = np.full(G, -1, dtype=int)            # -1 = not a marker
    n_markers = int(cfg.marker_fraction * G)
    marker_genes = rng.permutation(G)[:n_markers]
    primary[marker_genes] = rng.integers(0, C, size=n_markers)
    reference = np.zeros((C, G))
    for c in range(C):
        reference[c, primary == c] = cfg.marker_boost

    # planted gene roles, carved from non-marker (or any) genes
    perm = rng.permutation(G)
    m, nd = cfg.module_size, cfg.n_de_confounders
    mod_A = perm[:m]
    mod_B = perm[m:2 * m]
    de_genes = perm[2 * m:2 * m + nd]
    rewired = np.concatenate([mod_A, mod_B])
    if cfg.null:
        mod_A = np.array([], dtype=int)
        mod_B = np.array([], dtype=int)
        rewired = np.array([], dtype=int)

    XA, pA = _condition(cfg.n_per_bin, cfg, bg_assign, mod_A, reference,
                        cfg.malignant_frac_A, de_genes, False, rng)
    XB, pB = _condition(cfg.n_per_bin, cfg, bg_assign, mod_B, reference,
                        cfg.malignant_frac_B, de_genes, True, rng)

    X = np.vstack([XA, XB])
    labels = np.concatenate([np.zeros(cfg.n_per_bin, int),
                             np.ones(cfg.n_per_bin, int)])
    proportions = np.vstack([pA, pB])

    truth_mask = np.zeros(G, dtype=bool)
    truth_mask[rewired] = True
    de_mask = np.zeros(G, dtype=bool)
    de_mask[de_genes] = True
    composition_mask = (primary > 0) & ~truth_mask & ~de_mask  # non-malignant markers

    return SimData(X=X, labels=labels, truth_mask=truth_mask, de_mask=de_mask,
                   composition_mask=composition_mask, proportions=proportions,
                   reference=reference, rewired_genes=np.sort(rewired), config=cfg)


if __name__ == "__main__":
    d = simulate(n_per_bin=200, seed=1)
    A, B = d.X[d.labels == 0], d.X[d.labels == 1]
    print(f"genes={d.config.n_genes}  cell_types={d.config.n_cell_types}")
    print(f"rewired={d.truth_mask.sum()}  de={d.de_mask.sum()}  "
          f"composition(non-malignant markers)={d.composition_mask.sum()}")
    print(f"malignant proportion: A mean={d.proportions[d.labels==0,0].mean():.3f}  "
          f"B mean={d.proportions[d.labels==1,0].mean():.3f}  (confound)")
    dmean = np.abs(A.mean(0) - B.mean(0))
    print(f"mean |Dmean| rewired     = {dmean[d.truth_mask].mean():.3f}")
    print(f"mean |Dmean| background  = "
          f"{dmean[~d.truth_mask & ~d.de_mask & ~d.composition_mask].mean():.3f}")
    print(f"mean |Dmean| composition = {dmean[d.composition_mask].mean():.3f} "
          f"(non-zero: proportion shift leaks into bulk means)")
