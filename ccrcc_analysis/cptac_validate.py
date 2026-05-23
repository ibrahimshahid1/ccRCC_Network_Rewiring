"""
cptac_validate.py  --  cross-omic validation of the TCGA silent shifters.
=========================================================================

The silent shifters were discovered in TCGA KIRC as genes whose RNA
co-expression network rewires with ccRCC aggressiveness while their RNA mean
expression does NOT change. This script asks, in the independent CPTAC ccRCC
cohort (matched proteome + phosphoproteome, ~110 tumours):

  Do those silent shifters show grade-associated change at the PROTEIN level,
  or at the PHOSPHORYLATION level, or neither?

This is the v10 "cross-omic decoupling" question, run with power: RNA network
rewiring may be a pure-RNA phenomenon, may translate to protein abundance, or
may resolve at phosphorylation.

Test: within the TCGA 1200-gene panel, are the silent shifters enriched (vs the
non-silent-shifter panel genes) among proteins / phosphosites that differ by
histologic grade in CPTAC? Fisher's exact test.

Usage:  python cptac_validate.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
CPTAC = ROOT / "ccrcc_data" / "cptac_ccrcc"
ART = Path(__file__).resolve().parent / "artifacts"
FDR = 0.10
MIN_N = 5            # minimum non-missing samples per group for a valid test


def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    ok = ~np.isnan(p)
    q = np.full(p.shape, np.nan)
    pv = p[ok]
    n = pv.size
    order = np.argsort(pv)
    ranked = pv[order] * n / (np.arange(n) + 1)
    qs = np.minimum.accumulate(ranked[::-1])[::-1]
    qq = np.empty(n)
    qq[order] = np.clip(qs, 0, 1)
    q[ok] = qq
    return q


def load_cptac(path: Path, n_header: int) -> pd.DataFrame:
    """Load a CPTAC omics CSV -> (samples x features), columns = gene symbol."""
    df = pd.read_csv(path, header=list(range(n_header)), index_col=0)
    df.columns = df.columns.get_level_values(0)            # level 0 = 'Name'
    df = df[df.index.astype(str) != "Patient_ID"]          # drop header artifact
    df = df.apply(pd.to_numeric, errors="coerce")
    return df


def grade_pvalues(D: pd.DataFrame, low: np.ndarray, high: np.ndarray) -> np.ndarray:
    """Per-feature Welch t-test p-value, low- vs high-grade (NaN-aware)."""
    A = D.loc[low].to_numpy(float)
    B = D.loc[high].to_numpy(float)
    nA = np.sum(~np.isnan(A), 0)
    nB = np.sum(~np.isnan(B), 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mA, mB = np.nanmean(A, 0), np.nanmean(B, 0)
        vA, vB = np.nanvar(A, 0, ddof=1), np.nanvar(B, 0, ddof=1)
        se = np.sqrt(vA / nA + vB / nB)
        t = (mA - mB) / se
        df = (vA / nA + vB / nB) ** 2 / (
            (vA / nA) ** 2 / (nA - 1) + (vB / nB) ** 2 / (nB - 1))
        p = 2.0 * stats.t.sf(np.abs(t), df)
    p[(nA < MIN_N) | (nB < MIN_N)] = np.nan
    return p


def gene_level_q(symbols: np.ndarray, q: np.ndarray) -> dict:
    """Collapse feature-level q-values to the minimum q per gene symbol."""
    out: dict[str, float] = {}
    for s, qq in zip(symbols, q):
        if np.isnan(qq):
            continue
        if s not in out or qq < out[s]:
            out[s] = qq
    return out


def fisher(panel_genes, ss_set, diff_set):
    """Fisher exact: silent-shifter membership x grade-differential, within panel."""
    in_panel = [g for g in panel_genes]
    a = sum(1 for g in in_panel if g in ss_set and g in diff_set)
    b = sum(1 for g in in_panel if g in ss_set and g not in diff_set)
    c = sum(1 for g in in_panel if g not in ss_set and g in diff_set)
    d = sum(1 for g in in_panel if g not in ss_set and g not in diff_set)
    odds, p = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
    return a, b, c, d, odds, p


def main() -> None:
    # ---- CPTAC grade groups -------------------------------------------------
    clin = pd.read_csv(CPTAC / "clinical.csv", dtype=str).set_index("Patient_ID")
    grade = clin["histologic_grade"].fillna("").str.extract(r"(G[1-4])")[0]
    low_pat = set(grade[grade.isin(["G1", "G2"])].index)
    high_pat = set(grade[grade.isin(["G3", "G4"])].index)
    print(f"CPTAC grade groups: low(G1/G2)={len(low_pat)}  "
          f"high(G3/G4)={len(high_pat)}")

    # ---- TCGA silent shifters ----------------------------------------------
    ss = pd.read_csv(ART / "silent_shifters_aggressiveness.csv")
    ss["gene_symbol"] = ss["gene_symbol"].astype(str)
    panel = ss["gene_symbol"].tolist()
    core = set(ss.loc[ss["recurrence"] == 3, "gene_symbol"])      # 3/3 contrasts
    broad = set(ss.loc[ss["recurrence"] >= 2, "gene_symbol"])     # >=2/3
    print(f"TCGA silent shifters: core(3/3)={len(core)}  broad(>=2/3)={len(broad)}")

    # ---- per-omic differential-by-grade test --------------------------------
    results = {}
    for omic, fname, n_header in [
        ("protein", "proteomics.csv", 2),
        ("phospho", "phosphoproteomics.csv", 4),
    ]:
        D = load_cptac(CPTAC / fname, n_header)
        low = [s for s in D.index if s in low_pat]
        high = [s for s in D.index if s in high_pat]
        p = grade_pvalues(D, np.array(low), np.array(high))
        q = bh_fdr(p)
        gq = gene_level_q(D.columns.to_numpy(), q)
        diff = {g for g, qq in gq.items() if qq <= FDR}
        results[omic] = gq
        print(f"\n[{omic}] CPTAC: {D.shape[1]} features, "
              f"{len(low)} low / {len(high)} high-grade tumours measured")
        print(f"[{omic}] genes grade-differential (q<={FDR}): {len(diff)} "
              f"of {len(gq)} tested")
        for label, ss_set in [("core 3/3", core), ("broad >=2/3", broad)]:
            measured = [g for g in panel if g in gq]
            a, b, c, d, odds, pf = fisher(measured, ss_set, diff)
            ss_hit = a
            ss_tot = a + b
            print(f"[{omic}] {label}: {ss_hit}/{ss_tot} silent shifters are "
                  f"grade-differential  |  Fisher OR={odds:.2f} p={pf:.4f}")

    # ---- per-gene cross-omic table for the core set -------------------------
    rows = []
    for g in sorted(core):
        rows.append({
            "gene_symbol": g,
            "cptac_protein_q": results["protein"].get(g, np.nan),
            "cptac_phospho_q": results["phospho"].get(g, np.nan),
            "protein_grade_diff": results["protein"].get(g, 1) <= FDR,
            "phospho_grade_diff": results["phospho"].get(g, 1) <= FDR,
        })
    tab = pd.DataFrame(rows)
    dest = ART / "cptac_crossomic_validation.csv"
    tab.to_csv(dest, index=False)
    n_prot = int(tab["protein_grade_diff"].sum())
    n_phos = int(tab["phospho_grade_diff"].sum())
    n_either = int((tab["protein_grade_diff"] | tab["phospho_grade_diff"]).sum())
    print(f"\ncore silent shifters (n={len(tab)}): "
          f"{n_prot} protein-differential, {n_phos} phospho-differential, "
          f"{n_either} in at least one omic layer")
    print(f"wrote {dest}")


if __name__ == "__main__":
    main()
