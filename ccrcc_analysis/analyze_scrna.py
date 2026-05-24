"""
analyze_scrna.py  --  single-cell malignant-transformation rewiring.
====================================================================

Runs the rewiring methodology on real single-cell ccRCC data (GSE159115):
co-expression network rewiring between malignant ccRCC cells and normal
proximal-tubule cells -- the cell of origin. Because each group is a PURE cell
population, there is no cell mixture and no composition confound: this is the
analysis the bulk work structurally could not do.

Two layers (resumable -- each run is cached, a couple per invocation):
  * pooled    -- malignant cells (subsampled) vs normal-PT cells. The
                 silent-shifter ranking is robust; the cell-level permutation
                 p-values are optimistic (cells within a patient are not
                 independent), so the pooled call is read as prioritisation.
  * per-patient -- each of the 7 ccRCC patients' malignant cells vs the
                 normal-PT pool. Recurrence across patients is the honest
                 evidence, the single-cell analogue of cross-cohort replication.

Usage:  python analyze_scrna.py        (re-run until it prints the summary)
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
CACHE = ART / "_scrnacache"
sys.path.insert(0, str(HERE.parent / "methodology_benchmark"))
import methodology as M  # noqa: E402

PANEL = 800            # genes (top-variable subset of the prepped panel)
MAX_MALIGNANT = 3000   # subsample cap for the pooled run (co-expression is
                       # already well estimated at this cell count)
MIN_PATIENT_CELLS = 100


def _residualize(X, T):
    """Regress per-cell technical covariates (+ intercept) out of expression."""
    T1 = np.column_stack([np.ones(len(T)), T])
    B, *_ = np.linalg.lstsq(T1, X, rcond=None)
    return X - T1 @ B


def run_one(Xn, Xm, Tn, Tm, seed):
    """normal-PT (label 0) vs malignant (label 1) rewiring.

    Per-cell confound covariates are regressed out first -- the single-cell
    analogue of composition adjustment. Four covariates: log total-UMI, log
    gene-count, mito fraction (basic scRNA QC), and the translation-program
    score (mean ribosomal-protein expression -- the global cell-state axis
    that otherwise dominates single-cell co-expression)."""
    X = np.vstack([Xn, Xm])
    T = np.vstack([Tn, Tm])
    Tt = np.column_stack([np.log1p(T[:, 0]), np.log1p(T[:, 1]),
                          T[:, 2], T[:, 3]])
    Tt = (Tt - Tt.mean(0)) / (Tt.std(0) + 1e-9)
    Xr = _residualize(X, Tt)
    labels = np.concatenate([np.zeros(len(Xn), int), np.ones(len(Xm), int)])
    return M.run_methodology(Xr, labels, seed=seed)


def main() -> None:
    M.COMPOSITION_ADJUST = "none"      # pure cell populations -- no mixture
    M.N_PERM = 120

    npz = np.load(ART / "scrna_panel.npz", allow_pickle=True)
    genes = npz["genes"][:PANEL]
    Xm_all = npz["X_malignant"][:, :PANEL].astype(np.float64)
    Xn = npz["X_normal_pt"][:, :PANEL].astype(np.float64)
    Tm_all = npz["tech_malignant"]
    Tn = npz["tech_normal"]
    pat = npz["patient_malignant"]
    patients = sorted(set(pat))
    print(f"[scrna] malignant {Xm_all.shape}, normal-PT {Xn.shape}, "
          f"{len(patients)} patients")

    CACHE.mkdir(parents=True, exist_ok=True)
    runs = ["pooled"] + list(patients)
    done = 0
    for run in runs:
        cf = CACHE / f"{run}.npz"
        if cf.exists():
            continue
        if done >= 2:
            print("budget reached -- re-run to continue.")
            return
        if run == "pooled":
            rng = np.random.default_rng(0)
            idx = rng.choice(len(Xm_all), min(MAX_MALIGNANT, len(Xm_all)),
                             replace=False)
            Xm, Tm = Xm_all[idx], Tm_all[idx]
        else:
            sel = pat == run
            Xm, Tm = Xm_all[sel], Tm_all[sel]
            if len(Xm) < MIN_PATIENT_CELLS:
                np.savez(cf, call=np.zeros(PANEL, bool), score=np.zeros(PANEL),
                         n=len(Xm))
                print(f"[scrna] {run}: {len(Xm)} malignant cells (<{MIN_PATIENT_CELLS}) -- skipped")
                continue
        res = run_one(Xn, Xm, Tn, Tm, seed=0)
        np.savez(cf, call=res["call"], score=res["score"],
                 qvalue=res["qvalue"], n=len(Xm))
        done += 1
        print(f"[scrna] {run}: {len(Xm)} malignant cells, "
              f"{int(res['call'].sum())} silent shifters (cached)")

    # all cached -> aggregate
    cached = {r: np.load(CACHE / f"{r}.npz") for r in runs
              if (CACHE / f"{r}.npz").exists()}
    if len(cached) < len(runs):
        print(f"{len(cached)}/{len(runs)} runs cached -- re-run to finish.")
        return

    import pandas as pd
    pooled = cached["pooled"]
    pat_runs = [r for r in patients if int(cached[r]["n"]) >= MIN_PATIENT_CELLS]
    recurrence = np.sum([cached[r]["call"] for r in pat_runs], axis=0)
    tab = pd.DataFrame({
        "gene": genes,
        "pooled_silent_shifter": pooled["call"],
        "pooled_score": pooled["score"],
        "pooled_qvalue": pooled["qvalue"],
        "patient_recurrence": recurrence,
        "n_patients_tested": len(pat_runs),
    }).sort_values(["patient_recurrence", "pooled_score"],
                   ascending=[False, False])
    tab.to_csv(ART / "scrna_silent_shifters.csv", index=False)

    print(f"\n=== single-cell malignant-transformation rewiring ===")
    print(f"pooled silent shifters: {int(pooled['call'].sum())}")
    print(f"patients tested: {len(pat_runs)}")
    for k in range(len(pat_runs), 0, -1):
        n = int((recurrence == k).sum())
        if n:
            print(f"  silent shifter in {k}/{len(pat_runs)} patients: {n}")
    core = tab[tab["patient_recurrence"] >= max(1, len(pat_runs) - 1)]
    print(f"\nrecurrent core ({len(core)} genes, >= {max(1,len(pat_runs)-1)}/"
          f"{len(pat_runs)} patients):")
    print("  " + ", ".join(core["gene"].astype(str).head(30)))
    print(f"\nwrote {ART/'scrna_silent_shifters.csv'}")


if __name__ == "__main__":
    main()
