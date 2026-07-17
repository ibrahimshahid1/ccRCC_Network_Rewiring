"""Rebuild the aggressiveness silent-shifter recurrence table from the three
current contrast outputs (concern 7).

The README noted no script existed to rebuild silent_shifters_aggressiveness.csv
from the grade/stage/concordant contrasts; the tracked file still held an older
60-gene set. This regenerates it from one method commit so survival / CPTAC
validation can consume a current, self-consistent set.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

ART = Path(__file__).resolve().parent / "artifacts"
CONTRASTS = {"grade": "results_grade.csv", "stage": "results_stage.csv",
             "concordant": "results_concordant.csv"}


def main():
    base = None
    for name, fname in CONTRASTS.items():
        df = pd.read_csv(ART / fname)[
            ["gene_id", "gene_symbol", "silent_shifter", "rewiring_qvalue"]].copy()
        df = df.rename(columns={"silent_shifter": f"ss_{name}",
                                "rewiring_qvalue": f"q_{name}"})
        base = df if base is None else base.merge(df, on=["gene_id", "gene_symbol"], how="outer")

    ss_cols = [f"ss_{n}" for n in CONTRASTS]
    q_cols = [f"q_{n}" for n in CONTRASTS]
    base[ss_cols] = base[ss_cols].fillna(False)
    base["recurrence"] = base[ss_cols].sum(axis=1).astype(int)
    base["min_q"] = base[q_cols].min(axis=1)
    out = base[base["recurrence"] >= 1].sort_values(
        ["recurrence", "min_q"], ascending=[False, True])
    out.to_csv(ART / "silent_shifters_aggressiveness.csv", index=False)

    core = out[out["recurrence"] == 3]
    print(f"[agg] silent shifters by recurrence: "
          f"{dict(out['recurrence'].value_counts().sort_index())}")
    print(f"[agg] core (all 3 contrasts): {len(core)} genes")
    print("  " + ", ".join(core["gene_symbol"].astype(str).head(30)))
    print(f"[agg] wrote {ART/'silent_shifters_aggressiveness.csv'}")


if __name__ == "__main__":
    main()
