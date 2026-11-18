"""Reference construction for patient-level single-cell rewiring (defect D01).

A unit is one malignant patient or one normal donor. A unit's rewiring statistic compares
its correlation matrix with a pooled normal reference. The repository's original estimator
(scrna_patient_level.py) places a normal donor's own cells in that donor's reference, which
pulls the donor-variability null toward zero. The estimators here never let a unit's donor
contribute to its reference, and can also equalize reference and unit cell counts.
"""
from __future__ import annotations

from itertools import combinations
from typing import Iterable

import numpy as np
from scipy import stats


def standardized_corr(X: np.ndarray) -> np.ndarray:
    Xc = X - X.mean(axis=0, keepdims=True)
    sd = Xc.std(axis=0, keepdims=True)
    sd[sd == 0] = 1.0
    Xs = Xc / sd
    C = (Xs.T @ Xs) / X.shape[0]
    return np.clip(C, -1.0, 1.0)


def fisher_z(C: np.ndarray) -> np.ndarray:
    return np.arctanh(np.clip(C, -0.999999, 0.999999))


def rewiring(C_unit: np.ndarray, Z_ref: np.ndarray, skeleton: np.ndarray) -> np.ndarray:
    D = np.abs(fisher_z(C_unit) - Z_ref)
    D[~skeleton] = 0.0
    return D.sum(axis=1)


def reference_donors(unit: str, donors: Iterable[str], mode: str) -> list[str]:
    """Donors allowed in `unit`'s reference.

    self_inclusive reproduces the original bug: every donor is used for every unit.
    leave_self_out removes the unit's own donor whether the unit is malignant or normal.
    """
    donors = list(donors)
    if mode == "self_inclusive":
        return donors
    if mode == "leave_self_out":
        kept = [donor for donor in donors if donor != unit]
        if not kept:
            raise ValueError("No donor left for the reference")
        return kept
    raise ValueError(f"Unknown reference mode: {mode}")


def unit_rewiring(X_unit, X_ref, skeleton) -> np.ndarray:
    return rewiring(standardized_corr(X_unit), fisher_z(standardized_corr(X_ref)), skeleton)


def rewiring_matrix(Xm, pm, Xn, pn, skeleton, malignant_mode="leave_self_out",
                    normal_mode="leave_self_out", min_cells=100):
    """Return (R_malignant, R_normal, malignant_units, normal_units), full cell counts."""
    malignant = [p for p in sorted(set(pm)) if (pm == p).sum() >= min_cells]
    normal = [d for d in sorted(set(pn)) if (pn == d).sum() >= min_cells]
    # A donor below min_cells is not a unit but its cells stay in the reference (as in the original).
    all_donors = sorted(set(pn))

    def compute(unit, X_unit, mode):
        donors = reference_donors(unit, all_donors, mode)
        return unit_rewiring(X_unit, Xn[np.isin(pn, donors)], skeleton)

    R_m = np.array([compute(p, Xm[pm == p], malignant_mode) for p in malignant])
    R_n = np.array([compute(d, Xn[pn == d], normal_mode) for d in normal])
    return R_m, R_n, malignant, normal


def matched_rewiring(Xm, pm, Xn, pn, skeleton, rng, unit_cells=190, donor_cells=500,
                     reference_size=2, min_cells=100):
    """Every unit gets `unit_cells` cells and a reference of `reference_size` other donors with
    `donor_cells` cells each, so reference noise and unit noise are equal across all units.
    A unit with more than one eligible donor pair averages over all pairs."""
    malignant = [p for p in sorted(set(pm)) if (pm == p).sum() >= min_cells]
    normal = [d for d in sorted(set(pn)) if (pn == d).sum() >= min_cells]
    donor_idx = {d: np.flatnonzero(pn == d) for d in normal}
    references = {}

    def reference(pair):
        if pair not in references:
            pick = np.concatenate([rng.choice(donor_idx[d], donor_cells, replace=False) for d in pair])
            references[pair] = fisher_z(standardized_corr(Xn[pick]))
        return references[pair]

    def compute(unit, X_unit):
        pick = rng.choice(len(X_unit), unit_cells, replace=False)
        C = standardized_corr(X_unit[pick])
        donors = reference_donors(unit, normal, "leave_self_out")
        pairs = list(combinations(donors, reference_size))
        return np.mean([rewiring(C, reference(pair), skeleton) for pair in pairs], axis=0)

    R_m = np.array([compute(p, Xm[pm == p]) for p in malignant])
    R_n = np.array([compute(d, Xn[pn == d]) for d in normal])
    return R_m, R_n, malignant, normal


def bh(p) -> np.ndarray:
    p = np.asarray(p, float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(len(p))
    out[order] = np.clip(ranked, 0, 1)
    return out


def exact_p_greater(a, b) -> float:
    return float(stats.mannwhitneyu(a, b, alternative="greater", method="exact").pvalue)


def gene_tests(R_m: np.ndarray, R_n: np.ndarray) -> np.ndarray:
    return np.array([exact_p_greater(R_m[:, g], R_n[:, g]) for g in range(R_m.shape[1])])


def partition_null_counts(R_m: np.ndarray, R_n: np.ndarray, alpha=0.10) -> np.ndarray:
    """Number of BH discoveries for every assignment of the unit labels (R held fixed)."""
    R = np.vstack([R_m, R_n])
    total, n_m = len(R), len(R_m)
    counts = []
    for chosen in combinations(range(total), n_m):
        mask = np.zeros(total, bool)
        mask[list(chosen)] = True
        counts.append(int((bh(gene_tests(R[mask], R[~mask])) <= alpha).sum()))
    return np.asarray(counts)
