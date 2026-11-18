"""Outcome-independent CV assignments, shared by every model and baseline."""
from __future__ import annotations

import numpy as np
import pandas as pd


def patient_cv_splits(patient_ids, n_folds=5, n_repeats=5, seed=0, groups=None):
    """Greedy size-balanced splits of whole, unpooled TSS groups.

    Without groups this helper supports synthetic patient-only tests. Real runs must pass
    the original TSS codes, never the pooled 'other' category.
    """
    patients = np.asarray(patient_ids)
    group = patients.astype(str) if groups is None else np.asarray(groups).astype(str)
    if len(group) != len(patients) or pd.isna(patient_ids).any():
        raise ValueError("Invalid patient/group identifiers")
    if any(g in ("", "nan", "None", "other") for g in group):
        raise ValueError("Use original nonmissing TSS codes, not pooled sites")
    mapping = pd.DataFrame({"patient": patients, "site": group})
    if (mapping.groupby("patient").site.nunique() > 1).any():
        raise ValueError("One patient has multiple site codes")
    unique, counts = np.unique(group, return_counts=True)
    if len(unique) < n_folds or n_folds < 2:
        raise ValueError("Need at least one distinct group per fold")
    rng, splits = np.random.default_rng(seed), []
    for _ in range(n_repeats):
        # Break size ties independently at each repeat; no label/outcome enters assignment.
        order = sorted(rng.permutation(len(unique)), key=lambda i: -counts[i])
        loads = np.zeros(n_folds, int)
        assigned = {}
        for i in order:
            choices = np.flatnonzero(loads == loads.min())
            fold = int(rng.choice(choices))
            assigned[unique[i]] = fold
            loads[fold] += counts[i]
        for fold in range(n_folds):
            test = np.array([assigned[g] == fold for g in group])
            splits.append((np.flatnonzero(~test), np.flatnonzero(test)))
    assert_no_leakage(patients, splits, group)
    return splits


def assert_no_leakage(patient_ids, splits, groups=None):
    patients = np.asarray(patient_ids)
    groups = None if groups is None else np.asarray(groups)
    for train, test in splits:
        if set(patients[train]) & set(patients[test]):
            raise AssertionError("patient leakage between train and test")
        if groups is not None and set(groups[train]) & set(groups[test]):
            raise AssertionError("site leakage between train and test")
        if not len(train) or not len(test) or set(train) | set(test) != set(range(len(patients))):
            raise AssertionError("split is empty or does not cover the cohort")
    return True


def assignment_table(patients, groups, splits, n_folds):
    rows = []
    for k, (_, test) in enumerate(splits):
        rows.extend({"patient": patients[i], "tss": groups[i], "repeat": k // n_folds,
                     "fold": k % n_folds} for i in test)
    return pd.DataFrame(rows)


def splits_from_assignments(patients, assignments):
    if not pd.Index(patients).is_unique:
        raise ValueError("Prediction cohort has duplicate patients")
    result = []
    for _, repeat in assignments.groupby("repeat", sort=True):
        if repeat.patient.duplicated().any() or set(repeat.patient) != set(patients):
            raise ValueError("Saved split cohort differs from prediction cohort")
        fold = repeat.set_index("patient").loc[patients, "fold"].to_numpy()
        for value in sorted(repeat.fold.unique()):
            result.append((np.flatnonzero(fold != value), np.flatnonzero(fold == value)))
    groups = assignments.drop_duplicates("patient").set_index("patient").loc[patients, "tss"]
    assert_no_leakage(patients, result, groups)
    return result


def inner_holdout(train, groups, fraction, seed):
    """Entire TSS sites form the early-stopping validation set."""
    train, groups = np.asarray(train), np.asarray(groups)
    unique = np.unique(groups[train])
    if len(unique) < 2:
        raise ValueError("Need at least two training sites for inner validation")
    order = np.random.default_rng(seed).permutation(unique)
    chosen = []
    for site in order[:-1]:
        chosen.append(site)
        if np.isin(groups[train], chosen).sum() >= max(1, round(fraction * len(train))):
            break
    val = train[np.isin(groups[train], chosen)]
    inner = train[~np.isin(groups[train], chosen)]
    return inner, val
