"""
mutation_specificity.py  --  power-matched, driver-specific silent shifters.
============================================================================

The raw per-driver run (analyze_mutation_contrast.py) is confounded: VHL and
PBRM1 have ~155-174 mutant tumours while BAP1 and SETD2 have ~41-46, so their
rewired-gene counts are not comparable -- more samples simply means more power.

This script fixes that. Every driver is subsampled to a COMMON group size
(MATCH_N mutant + MATCH_N wild-type), repeated over several seeds; a gene is a
"matched silent shifter" for a driver if it is called in a majority of
subsamples. The result is comparable across drivers, so we can ask the real
question:

  Which silent shifters are DRIVER-SPECIFIC (a regulatory state tied to one
  driver mutation) versus shared across drivers?

Usage:  python mutation_specificity.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
sys.path.insert(0, str(HERE.parent / "methodology_benchmark"))
import methodology as M  # noqa: E402
import analyze_mutation_contrast as amc  # noqa: E402

MATCH_N = 40          # mutant = wild-type group size for every driver
SEEDS = [0, 1, 2]     # subsample repeats; majority call across seeds
M.N_PERM = 100        # lighter null for the subsampled runs (stability comes
                      # from the majority-of-seeds rule, not from N_PERM)


def main() -> None:
    npz = np.load(ART / "panel.npz", allow_pickle=True)
    X_all = npz["X"]
    gene_ids = npz["gene_ids"]
    symbols = npz["symbols"] if "symbols" in npz.files else gene_ids
    meta = pd.read_csv(ART / "samples.csv")
    meta["patient"] = meta["barcode"].map(amc.patient_of)
    tumor = meta["sample_type"].to_numpy() == "tumor"
    patients = meta["patient"].to_numpy()

    mut, cohort = amc.load_mutations()
    in_cohort = np.array([p in cohort for p in patients])

    # Resumable: each driver's matched calls are cached to disk, so the (slow)
    # subsampling can be spread over several invocations.
    cache = ART / "_mutcache"
    cache.mkdir(exist_ok=True)
    computed_this_call = 0

    for driver in amc.DRIVERS:
        cf = cache / f"{driver}.npy"
        if cf.exists():
            continue
        if computed_this_call >= 2:           # budget: 2 drivers per call
            print("budget reached -- re-run to continue.")
            return
        has = np.array([driver in mut.get(p, set()) for p in patients])
        mut_idx = np.where(tumor & in_cohort & has)[0]
        wt_idx = np.where(tumor & in_cohort & ~has)[0]
        if len(mut_idx) < MATCH_N:
            print(f"[{driver}] only {len(mut_idx)} mutant tumours -- skipped")
            np.save(cf, np.zeros(X_all.shape[1], dtype=bool))
            continue

        seed_calls = np.zeros((len(SEEDS), X_all.shape[1]), dtype=int)
        for si, seed in enumerate(SEEDS):
            rng = np.random.default_rng(seed)
            m = rng.choice(mut_idx, MATCH_N, replace=False)
            w = rng.choice(wt_idx, MATCH_N, replace=False)
            X = np.vstack([X_all[w], X_all[m]])
            labels = np.concatenate([np.zeros(MATCH_N, int),
                                     np.ones(MATCH_N, int)])
            res = M.run_methodology(X, labels, seed=seed)
            seed_calls[si] = res["call"].astype(int)
        majority = seed_calls.sum(0) >= 2
        np.save(cf, majority)
        computed_this_call += 1
        print(f"[{driver}] matched n={MATCH_N}+{MATCH_N}: "
              f"{int(majority.sum())} silent shifters (cached)")

    calls = {d: np.load(cache / f"{d}.npy")
             for d in amc.DRIVERS if (cache / f"{d}.npy").exists()}
    if len(calls) < len(amc.DRIVERS):
        print(f"{len(calls)}/{len(amc.DRIVERS)} drivers cached -- "
              "re-run to finish, then aggregation will print.")
        return

    tab = pd.DataFrame({"gene_id": gene_ids, "gene_symbol": symbols})
    for driver, c in calls.items():
        tab[f"ss_{driver}"] = c
    driver_cols = [f"ss_{d}" for d in calls]
    tab["n_drivers"] = tab[driver_cols].sum(axis=1)
    tab = tab[tab["n_drivers"] > 0].sort_values("n_drivers", ascending=False)
    tab.to_csv(ART / "mutation_specificity.csv", index=False)

    print(f"\n=== power-matched silent shifters (n={MATCH_N} per group) ===")
    for driver in calls:
        spec = tab[(tab[f"ss_{driver}"]) & (tab["n_drivers"] == 1)]
        syms = ", ".join(spec["gene_symbol"].astype(str).head(15))
        print(f"\n{driver}-SPECIFIC silent shifters ({len(spec)}): {syms}")
    shared = tab[tab["n_drivers"] >= 3]
    print(f"\nshared across >=3 drivers ({len(shared)}): "
          f"{', '.join(shared['gene_symbol'].astype(str).head(20))}")
    print(f"\nwrote {ART/'mutation_specificity.csv'}")


if __name__ == "__main__":
    main()
