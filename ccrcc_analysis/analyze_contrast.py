"""
analyze_contrast.py  --  run the frozen methodology on a real ccRCC contrast.

Applies the autoresearch-optimised silent-shifter detector
(methodology_benchmark/methodology.py) to TCGA KIRC, for one contrast:

    stage         indolent  = AJCC Stage I/II      aggressive = Stage III/IV   (tumour only)
    grade         indolent  = histologic G1/G2     aggressive = G3/G4          (tumour only)
    concordant    indolent  = G1/G2 AND Stage I/II aggressive = G3/G4 AND III/IV
                  (discordant cases excluded -- sensitivity analysis)
    tumor_normal  group0 = normal-adjacent         group1 = primary tumour     (positive control)

A "silent shifter" = a gene significantly rewired in the co-expression network
between the two groups, yet NOT differentially expressed (DE q > DE_ALPHA).

Usage:  python analyze_contrast.py <contrast> [--n-perm N]
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
sys.path.insert(0, str(HERE.parent / "methodology_benchmark"))
import methodology as M  # noqa: E402


def build_contrast(meta: pd.DataFrame, contrast: str):
    """Return (mask, labels, name0, name1) for the requested contrast.

    labels: 0 = indolent/normal group, 1 = aggressive/tumour group.
    """
    tumor = meta["sample_type"].to_numpy() == "tumor"
    stage = meta["stage"].fillna("")
    low_stage = stage.isin(["Stage I", "Stage II"]).to_numpy()
    high_stage = stage.isin(["Stage III", "Stage IV"]).to_numpy()
    grade = meta["grade"].fillna("").astype(str).str.upper().str.strip()
    low_grade = grade.isin(["G1", "G2"]).to_numpy()
    high_grade = grade.isin(["G3", "G4"]).to_numpy()

    if contrast == "tumor_normal":
        g0 = ~tumor
        g1 = tumor
        return g0, g1, "normal", "tumor"
    if contrast == "stage":
        g0 = tumor & low_stage
        g1 = tumor & high_stage
        return g0, g1, "stage_I_II", "stage_III_IV"
    if contrast == "grade":
        if grade.eq("").all():
            sys.exit("[error] no grade data -- download KIRC_clinicalMatrix first.")
        g0 = tumor & low_grade
        g1 = tumor & high_grade
        return g0, g1, "grade_G1_G2", "grade_G3_G4"
    if contrast == "concordant":
        if grade.eq("").all():
            sys.exit("[error] no grade data -- download KIRC_clinicalMatrix first.")
        g0 = tumor & low_grade & low_stage
        g1 = tumor & high_grade & high_stage
        return g0, g1, "indolent_concordant", "aggressive_concordant"
    sys.exit(f"[error] unknown contrast: {contrast}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("contrast",
                    choices=["stage", "grade", "concordant", "tumor_normal"])
    ap.add_argument("--n-perm", type=int, default=None,
                    help="override methodology N_PERM for this run")
    args = ap.parse_args()

    if args.n_perm:
        M.N_PERM = args.n_perm

    npz = np.load(ART / "panel.npz", allow_pickle=True)
    X_all = npz["X"]
    gene_ids = npz["gene_ids"]
    symbols = npz["symbols"] if "symbols" in npz.files else gene_ids
    meta = pd.read_csv(ART / "samples.csv")

    g0, g1, name0, name1 = build_contrast(meta, args.contrast)
    X = np.vstack([X_all[g0], X_all[g1]])
    labels = np.concatenate([np.zeros(g0.sum(), int), np.ones(g1.sum(), int)])

    print(f"=== contrast: {args.contrast} ===")
    print(f"  group 0 ({name0}): n = {g0.sum()}")
    print(f"  group 1 ({name1}): n = {g1.sum()}")
    print(f"  panel genes: {X.shape[1]}   "
          f"knobs: STATISTIC={M.STATISTIC} TOPK={M.TOPK} N_PERM={M.N_PERM}")
    if g0.sum() < 10 or g1.sum() < 10:
        sys.exit("[error] a group has < 10 samples -- contrast not viable.")

    t = time.time()
    res = M.run_methodology(X, labels, seed=0)
    rewired = res["qvalue"] <= M.FDR_ALPHA

    out = pd.DataFrame({
        "gene_id": gene_ids,
        "gene_symbol": symbols,
        "rewiring_score": res["score"],
        "rewiring_qvalue": res["qvalue"],
        "de_qvalue": res["de_qvalue"],
        "rewired": rewired,
        "silent_shifter": res["call"],
    }).sort_values("rewiring_score", ascending=False).reset_index(drop=True)

    dest = ART / f"results_{args.contrast}.csv"
    out.to_csv(dest, index=False)

    n_ss = int(res["call"].sum())
    print(f"  rewired genes (q<={M.FDR_ALPHA}): {int(rewired.sum())}")
    print(f"  SILENT SHIFTERS (rewired & not DE): {n_ss}")
    print(f"  elapsed: {time.time()-t:.0f}s   ->  {dest}")
    if n_ss:
        top = out[out["silent_shifter"]].head(20)
        print("  top silent shifters (symbol  rewiring_q  de_q):")
        for _, r in top.iterrows():
            print(f"    {str(r.gene_symbol):<14s} q={r.rewiring_qvalue:.4f}  "
                  f"de_q={r.de_qvalue:.3f}")


if __name__ == "__main__":
    main()
