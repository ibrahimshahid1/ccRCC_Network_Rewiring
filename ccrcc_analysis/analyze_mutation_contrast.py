"""
analyze_mutation_contrast.py  --  driver-mutation network rewiring in ccRCC.
============================================================================

The pivot question. ccRCC is driven by a small set of recurrent mutations
(VHL, PBRM1, BAP1, SETD2). Mutation status is an upstream molecular event, so
a mutant-vs-wild-type contrast is mechanistically cleaner than aggressive-vs-
indolent. This script asks, for each driver:

  Does the gene co-expression network rewire between mutant and wild-type
  tumours -- and are there SILENT SHIFTERS, genes rewired around the driver
  without being differentially expressed?

The story it tests: "can silent network rewiring reveal driver-mutation-
specific regulatory states in ccRCC, even among non-differentially-expressed
genes?"

It applies the same frozen, autoresearch-optimised methodology used for the
aggressiveness analysis (methodology_benchmark/methodology.py).

Input (downloaded by ccrcc_data/fetch_ccrcc_data.py):
    ccrcc_data/tcga_kirc/TCGA-KIRC.somaticmutation_wxs.tsv.gz
plus the panel artifact from prep_ccrcc.py.

Usage:  python analyze_mutation_contrast.py            # all four drivers
        python analyze_mutation_contrast.py VHL        # one driver
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
TCGA = HERE.parent / "ccrcc_data" / "tcga_kirc"
MUT_FILE = TCGA / "TCGA-KIRC.somaticmutation_wxs.tsv.gz"
sys.path.insert(0, str(HERE.parent / "methodology_benchmark"))
import methodology as M  # noqa: E402

DRIVERS = ["VHL", "PBRM1", "BAP1", "SETD2"]

# variant effects that do NOT change protein -> a gene is "mutant" only if it
# carries at least one effect OUTSIDE this set.
SILENT_EFFECTS = {
    "synonymous_variant", "silent", "intron_variant", "intron",
    "3_prime_utr_variant", "5_prime_utr_variant", "3'utr", "5'utr",
    "upstream_gene_variant", "downstream_gene_variant", "5'flank", "3'flank",
    "intergenic_region", "igr", "rna", "non_coding_transcript_exon_variant",
    "non_coding_transcript_variant", "stop_retained_variant",
}


def patient_of(barcode: str) -> str:
    return "-".join(str(barcode).split("-")[:3])


def load_mutations() -> dict:
    """Return {patient -> set of non-silently mutated gene symbols} and the set
    of all patients present in the mutation cohort (the WT-eligible set)."""
    if not MUT_FILE.exists():
        sys.exit(f"[error] mutation file not found: {MUT_FILE}\n"
                 "  re-run ccrcc_data/fetch_ccrcc_data.py to download it.")
    df = pd.read_csv(MUT_FILE, sep="\t", dtype=str)
    cols = {c.lower(): c for c in df.columns}
    sample_col = next(c for c in df.columns
                      if df[c].astype(str).str.startswith("TCGA").any())
    gene_col = cols.get("gene") or cols.get("hugo_symbol") or df.columns[1]
    eff_col = (cols.get("effect") or cols.get("consequence")
               or cols.get("variant_classification"))
    print(f"[mut] columns -> sample:{sample_col}  gene:{gene_col}  effect:{eff_col}")

    df["patient"] = df[sample_col].map(patient_of)
    cohort = set(df["patient"].unique())
    if eff_col is not None:
        eff = df[eff_col].astype(str).str.lower().str.strip()
        nonsilent = ~eff.isin(SILENT_EFFECTS)
        df = df[nonsilent]
    mut = df.groupby("patient")[gene_col].apply(set).to_dict()
    print(f"[mut] {len(cohort)} patients in mutation cohort")
    return mut, cohort


def main() -> None:
    drivers = [sys.argv[1].upper()] if len(sys.argv) > 1 else DRIVERS

    npz = np.load(ART / "panel.npz", allow_pickle=True)
    X_all = npz["X"]
    gene_ids = npz["gene_ids"]
    symbols = npz["symbols"] if "symbols" in npz.files else gene_ids
    meta = pd.read_csv(ART / "samples.csv")
    meta["patient"] = meta["barcode"].map(patient_of)
    tumor = meta["sample_type"].to_numpy() == "tumor"

    mut, cohort = load_mutations()
    patients = meta["patient"].to_numpy()

    summary = []
    for driver in drivers:
        has_driver = np.array([driver in mut.get(p, set()) for p in patients])
        in_cohort = np.array([p in cohort for p in patients])
        g1 = tumor & in_cohort & has_driver                 # mutant
        g0 = tumor & in_cohort & ~has_driver                 # wild-type
        print(f"\n=== driver: {driver} ===")
        print(f"  mutant: n={g1.sum()}   wild-type: n={g0.sum()}")
        if g1.sum() < 15 or g0.sum() < 15:
            print(f"  [skip] a group has < 15 tumours")
            continue

        X = np.vstack([X_all[g0], X_all[g1]])
        labels = np.concatenate([np.zeros(g0.sum(), int),
                                 np.ones(g1.sum(), int)])
        t = time.time()
        res = M.run_methodology(X, labels, seed=0)
        rewired = res["qvalue"] <= M.FDR_ALPHA
        out = pd.DataFrame({
            "gene_id": gene_ids, "gene_symbol": symbols,
            "rewiring_score": res["score"],
            "rewiring_qvalue": res["qvalue"],
            "de_qvalue": res["de_qvalue"],
            "rewired": rewired, "silent_shifter": res["call"],
        }).sort_values("rewiring_score", ascending=False).reset_index(drop=True)
        out.to_csv(ART / f"results_mut_{driver}.csv", index=False)

        n_ss = int(res["call"].sum())
        print(f"  rewired (q<={M.FDR_ALPHA}): {int(rewired.sum())}   "
              f"SILENT SHIFTERS: {n_ss}   [{time.time()-t:.0f}s]")
        top = out[out["silent_shifter"]].head(15)["gene_symbol"].astype(str)
        print(f"  top silent shifters: {', '.join(top)}")
        summary.append({"driver": driver, "n_mutant": int(g1.sum()),
                        "n_wt": int(g0.sum()), "n_rewired": int(rewired.sum()),
                        "n_silent_shifter": n_ss})

    if summary:
        sm = pd.DataFrame(summary)
        sm.to_csv(ART / "mutation_rewiring_summary.csv", index=False)
        print(f"\nwrote {ART/'mutation_rewiring_summary.csv'}")
        print(sm.to_string(index=False))


if __name__ == "__main__":
    main()
