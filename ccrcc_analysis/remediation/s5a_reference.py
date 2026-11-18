"""S5-A: direct expression-matched reference for FAO and myeloid inflammation, by the unchanged calibration procedure of s3a_axes.py.
Spec: results/remediation_2026-11-06/s5_population_controls/SPEC_2026-11-06_S5.md.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5a_reference.py
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s5_common as S  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import modules as mod  # noqa: E402
import s3_common as C  # noqa: E402
import s3a_axes as A  # noqa: E402
from common import OUT_ROOT  # noqa: E402

OUT = S.subdir("s5a_reference")
SAVED = OUT_ROOT / "hypoxia" / "a_axes" / "calibration_pt_with_scores.csv"
NEW = {"fatty_acid_oxidation": S.FAO, "myeloid_inflammation": S.MYELOID}
TOLERANCE = 1e-9


def reproduction_gate(rows, saved):
    """Each saved row must come back from the same procedure and the same random stream."""
    new = rows.set_index(["cohort", "score"])
    old = saved.set_index(["cohort", "score"])
    worst, compared = 0.0, 0
    for key in old.index:
        for column in old.columns:
            a, b = old.loc[key, column], new.loc[key, column]
            if isinstance(a, (float, np.floating)) and np.isnan(a) and (b is None or pd.isna(b)):
                continue
            if isinstance(a, (bool, np.bool_)) or isinstance(a, str):
                if a != b:
                    raise SystemExit(f"Gate failed: {key} {column}: {a} against {b}")
                compared += 1
                continue
            difference = abs(float(a) - float(b))
            worst = max(worst, difference)
            compared += 1
            if difference > TOLERANCE:
                raise SystemExit(f"Gate failed: {key} {column}: {a} against {b}")
    return dict(saved_rows=len(old), cells_compared=compared, largest_difference=worst, tolerance=TOLERANCE)


def main():
    S.check_spec()
    S.check_disk()
    C.check_frozen()
    started = time.time()
    sets, _ = C.gene_sets()
    # The pool is built exactly as in s3a_axes.main, from the declared sets, before the two new scores join the dictionary.
    A.ALL_DECLARED = sorted({g for v in sets.values() for g in v})
    A.OUTCOME_GENES = sorted(set(mod.MYELOID_INFLAMMATION) | set(mod.IMMUNE) | set(mod.STROMAL) | set(mod.T_EFFECTOR) | set(mod.IMMOTION_MYELOID) | set(mod.JAVELIN26))
    extended = dict(sets)
    extended.update(NEW)
    names = C.SEVEN + C.CALIBRATION + list(NEW)
    tcga, cptac, emtab = C.load_tcga(), C.load_cptac(), C.load_emtab()
    print("loaded", round(time.time() - started), tcga.expr.shape, cptac.expr.shape, emtab.expr.shape, "rss", round(S.max_rss_gb(), 2), flush=True)
    rows, gene_rows, printed = [], [], {}
    pools = {}
    for offset, cohort in enumerate((tcga, cptac, emtab)):
        pt, _ = C.module(cohort.expr, S.PT)
        pool_for_g = C.pool_genes(cohort, A.ALL_DECLARED)
        G = C.zscore(cohort.expr[pool_for_g].to_numpy(np.float32)).mean(1).astype(float)
        A.calibration(cohort, extended, names, pt, G, C.SEED + 10 + offset, rows, None)
        random_pool = C.pool_genes(cohort, A.ALL_DECLARED, A.OUTCOME_GENES)
        pools[cohort.name] = dict(pool_genes=len(random_pool), shared_with_fao=len(set(random_pool) & set(S.FAO)), shared_with_myeloid=len(set(random_pool) & set(S.MYELOID)), shared_with_pt=len(set(random_pool) & set(S.PT)))
        for name, genes in NEW.items():
            used = C.used_genes(cohort.expr, genes, cohort.floor)
            present = [g for g in genes if g in cohort.expr.columns]
            all_present, kept = C.module(cohort.expr, genes)
            printed[(cohort.name, name)] = float(np.corrcoef(all_present, pt)[0, 1])
            gene_rows.append(dict(cohort=cohort.name, score=name, genes_total=len(genes), genes_measured=len(present), genes_used=len(used), below_floor=" ".join(g for g in present if g not in used), not_measured=" ".join(g for g in genes if g not in present), shared_with_pt=" ".join(sorted(set(genes) & set(S.PT))), genes_in_printed_r=len(kept)))
        print(cohort.name, "done", round(time.time() - started), "rss", round(S.max_rss_gb(), 2), flush=True)
    table = pd.DataFrame(rows)
    saved = pd.read_csv(SAVED)
    gate = reproduction_gate(table[~table.score.isin(NEW)], saved)
    print("gate", gate, flush=True)
    new_rows = table[table.score.isin(NEW)].copy()
    new_rows["r_printed_all_genes"] = [printed[(c, s)] for c, s in zip(new_rows.cohort, new_rows.score)]
    new_rows["printed_beyond_RE"] = (new_rows.r_printed_all_genes > new_rows.RE_q975) | (new_rows.r_printed_all_genes < new_rows.RE_q025)
    new_rows["role"] = np.where(new_rows.cohort == "E-MTAB-1980", "descriptive, own pool", "enters the rule")
    new_rows.to_csv(OUT / "calibration_fao_myeloid.csv", index=False)
    pd.DataFrame(gene_rows).to_csv(OUT / "genes_used.csv", index=False)

    frame = new_rows.set_index(["cohort", "score"])
    labels = pd.read_csv(OUT_ROOT / "s2c_module_axes" / "axes_labels.csv").set_index("axis")
    size_matched = pd.read_csv(OUT_ROOT / "s2c_module_axes" / "random_reference.csv").set_index(["cohort", "axis"])

    def row(score, label, printed_label, es_label):
        interval = labels.loc[score]
        return dict(score=score, s5a_rule_label=label, label_on_printed_r=printed_label, same_reading_on_RES=es_label,
                    simultaneous_interval_tcga=interval.tcga_state, simultaneous_interval_cptac=interval.cptac_state, simultaneous_interval_across=interval.across,
                    r_tcga=frame.loc[("TCGA", score), "r"], percentile_RE_tcga=frame.loc[("TCGA", score), "percentile_RE"], RE_q025_tcga=frame.loc[("TCGA", score), "RE_q025"], RE_q975_tcga=frame.loc[("TCGA", score), "RE_q975"], percentile_RES_tcga=frame.loc[("TCGA", score), "percentile_RES"],
                    r_cptac=frame.loc[("CPTAC", score), "r"], percentile_RE_cptac=frame.loc[("CPTAC", score), "percentile_RE"], RE_q025_cptac=frame.loc[("CPTAC", score), "RE_q025"], RE_q975_cptac=frame.loc[("CPTAC", score), "RE_q975"], percentile_RES_cptac=frame.loc[("CPTAC", score), "percentile_RES"],
                    r_emtab=frame.loc[("E-MTAB-1980", score), "r"], percentile_RE_emtab=frame.loc[("E-MTAB-1980", score), "percentile_RE"], percentile_RES_emtab=frame.loc[("E-MTAB-1980", score), "percentile_RES"],
                    size_matched_percentile_tcga=size_matched.loc[("TCGA", score), "percentile"], size_matched_percentile_cptac=size_matched.loc[("CPTAC", score), "percentile"])

    t, c = frame.loc[("TCGA", "fatty_acid_oxidation")], frame.loc[("CPTAC", "fatty_acid_oxidation")]
    fao = row("fatty_acid_oxidation", S.above_random(t.r, t.RE_q975, c.r, c.RE_q975), S.above_random(t.r_printed_all_genes, t.RE_q975, c.r_printed_all_genes, c.RE_q975),
              "above random" if (t.beyond_RES and c.beyond_RES and t.r > t.RES_median and c.r > c.RES_median) else "not beyond random")
    t, c = frame.loc[("TCGA", "myeloid_inflammation")], frame.loc[("CPTAC", "myeloid_inflammation")]
    myeloid = row("myeloid_inflammation", S.below_random(t.r, t.RE_q025, c.r, c.RE_q025), S.below_random(t.r_printed_all_genes, t.RE_q025, c.r_printed_all_genes, c.RE_q025),
                  "below random" if (t.beyond_RES and c.beyond_RES and t.r < t.RES_median and c.r < c.RES_median) else "not beyond random")
    decision = pd.DataFrame([fao, myeloid])
    decision.to_csv(OUT / "rule_labels.csv", index=False)
    S.write_json(OUT / "run_summary.json", dict(gate=gate, pools=pools, seconds=round(time.time() - started), max_rss_gb=round(S.max_rss_gb(), 3)))
    pd.set_option("display.width", 240, "display.max_columns", 50)
    print(new_rows[["cohort", "score", "genes_used", "n", "r", "r_printed_all_genes", "lo", "hi", "percentile_RE", "RE_median", "RE_q025", "RE_q975", "percentile_RES", "RES_median", "beyond_RES", "partial_r_given_G", "percentile_partial_G", "coherence", "coherence_RE_median"]].round(3).to_string())
    print(pd.DataFrame(gene_rows).to_string())
    print(decision.T.to_string())
    print(pools)
    print("total", round(time.time() - started), "rss", round(S.max_rss_gb(), 2), flush=True)


if __name__ == "__main__":
    main()
