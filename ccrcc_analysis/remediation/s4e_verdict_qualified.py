"""S4 Q1: verdict_qualified.json. Keeps every label of hypoxia/verdict.json unchanged and adds post hoc qualifiers read from saved outputs (defects D3, D4, D5, D6, D7).
Spec: results/remediation_2026-11-05/s4_adjudication/SPEC_2026-11-05_S4.md. Nothing here computes a new statistic or changes a label.
    .venv/bin/python -I ccrcc_analysis/remediation/s4e_verdict_qualified.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import OUT_ROOT, outdir, sha256, write_readme  # noqa: E402

OUT = outdir("s4_adjudication")
SPEC = OUT / "SPEC_2026-11-05_S4.md"
SPEC_SHA256 = "2a4d614257f6d5b93713efad8e5375a9460fa7d643e1e5a566f975bab9c3fd53"
H = OUT_ROOT / "hypoxia"
PRIMARY = "hallmark_hypoxia"
HALLMARK = "Hypoxia"
NEAR = 0.02


def side_of_reference(row):
    if row.score_m2_hr < row.RP_q025_hr:
        return "below the central 95 percent of matched random scores"
    if row.score_m2_hr > row.RP_q975_hr:
        return "above the central 95 percent of matched random scores"
    return "inside the central 95 percent of matched random scores"


def survival_qualifier(table, reads):
    part = table[table.score == PRIMARY].set_index("cohort")
    cohorts = {}
    for cohort, row in part.iterrows():
        cohorts[cohort] = dict(hr=float(row.score_m2_hr), lo=float(row.score_m2_lo), hi=float(row.score_m2_hi), n=int(row.n), deaths=int(row.events), deaths_per_parameter=float(row.deaths_per_parameter_m2), rp_median_hr=float(row.RP_median_hr), rp_q025_hr=float(row.RP_q025_hr), rp_q975_hr=float(row.RP_q975_hr), percentile_rp=float(row.percentile_RP), position=side_of_reference(row))
    t = part.loc["TCGA"]
    return dict(rule_flags=dict(direction_replicated=bool(reads.loc[PRIMARY, "direction_replicated"]), specific_beyond_RP=bool(reads.loc[PRIMARY, "specific_beyond_RP"]), adds_discrimination=bool(reads.loc[PRIMARY, "adds_discrimination"]), interaction=bool(reads.loc[PRIMARY, "interaction"])), cohorts=cohorts, tcga_delta_c=dict(estimate=float(t.dc_M2_M1), lo=float(t.dc_M2_M1_lo), hi=float(t.dc_M2_M1_hi)),
                reading="The rule asks only that CPTAC and E-MTAB-1980 lie on the same side of 1 as TCGA. The TCGA HR has an interval that includes 1 and is a null. The specific flag is true because the TCGA HR is below matched random scores, which is the opposite of a hazard. Neither flag supports a prognostic hypoxia term.")


def morphology_qualifier(morphology, verdict):
    row = morphology[morphology.score == PRIMARY].iloc[0]
    upper = float(row.excess_T2_hi)
    return dict(label=verdict["morphology_limb"], excess_T2=float(row.excess_T2), excess_lo=float(row.excess_T2_lo), excess_hi=upper, excluded_margin=0.10, point_excess_below_margin=bool(row.excess_T2 < 0.10), interval_includes_zero=bool(row.excess_T2_lo <= 0 <= upper), percentile_rp_T2=float(row.percentile_RP_T2), flagged_excluded_label=verdict["flagged_excluded"]["morphology_label_primary"], t3=float(row.T3),
                deciding_clause="T1 and T2 at or above the 97.5th R-P percentile with permutation q at most 0.05. The SUPPORTED branch is evaluated first and does not read the excess interval. The excess limit of 0.10 enters only the EXCLUDED branch, so the two labels are on different scales: this label can coexist with an excess smaller than the margin that EXCLUDED treats as negligible.")


def immune_qualifier(p2, reference, verdict, thorsson):
    out = dict(label=verdict["immune_limb"], immune_labels=verdict["immune_labels"], rank_among_50={}, sets_above={}, sets_within_0_02_below={})
    for cohort, part in p2.groupby("cohort"):
        part = part.sort_values("partial_r_myeloid", ascending=False)
        own = float(part[part.hallmark_set == HALLMARK].partial_r_myeloid.iloc[0])
        out["rank_among_50"][cohort] = int(part[part.hallmark_set == HALLMARK].rank_abs.iloc[0])
        out["sets_above"][cohort] = {a: float(b) for a, b in zip(part.hallmark_set, part.partial_r_myeloid) if b > own}
        out["sets_within_0_02_below"][cohort] = {a: float(b) for a, b in zip(part.hallmark_set, part.partial_r_myeloid) if own - NEAR <= b < own}
    out["own_partial_r"] = {cohort: float(part[part.hallmark_set == HALLMARK].partial_r_myeloid.iloc[0]) for cohort, part in p2.groupby("cohort")}
    out["amendment_read_specific"] = reference["specific_against_curated"]
    out["amendment_read_note"] = "The amendment's read is conjunctive. Immune ranks of 4 and 5 meet its top-5 limb on their own, and the read is false only because the image rank is 11. The sets above Hypoxia are inflammatory sets, so the immune limb must not be quoted as linked to hypoxia specifically."
    out["leukocyte_fraction_partial_r"] = float(thorsson.partial_r)
    return out


def build():
    verdict_path = H / "verdict.json"
    verdict = json.loads(verdict_path.read_text())
    survival = pd.read_csv(H / "g_survival" / "survival_scores.csv")
    reads = pd.read_csv(H / "g_survival" / "survival_reads.csv").set_index("score")
    morphology = pd.read_csv(H / "d_morphology" / "morphology_scores.csv")
    p2 = pd.read_csv(H / "p_post_hoc" / "p2_hallmark_immune.csv")
    p2_read = json.loads((H / "p_post_hoc" / "p2_read.json").read_text())
    immune = pd.read_csv(H / "c_immune" / "immune_partial.csv")
    leukocyte = immune[(immune.cohort == "TCGA") & (immune.score == PRIMARY) & (immune.outcome == "leukocyte_fraction")].iloc[0]
    rule = pd.read_csv(OUT / "p12_rule_per_score.csv")
    p11_path = OUT / "p11_gate_calibration" / "p11_summary.json"
    gate = json.loads(p11_path.read_text()) if p11_path.exists() else None
    out = dict(status="post hoc qualifiers beside labels from the dated rule; no label here was changed", source=str(verdict_path.relative_to(OUT_ROOT.parents[1])), source_sha256=sha256(verdict_path), spec_sha256=SPEC_SHA256, rule_labels=verdict,
               post_hoc_qualifiers=dict(survival=survival_qualifier(survival, reads), morphology=morphology_qualifier(morphology, verdict), immune=immune_qualifier(p2, p2_read, verdict, leukocyte),
                                        primary_choice=dict(reading="The specification records that narrow HIF sets lay inside random sets before Hallmark was declared primary. This table applies the same rule with each score in the primary seat.", rule_per_score=rule.to_dict("records")),
                                        gate=dict(summary=gate, reading="See p11_gate_calibration for what the separability gate can reject." if gate else "not available"),
                                        feasible_now_meaning="FEASIBLE_NOW means both limbs were decided. A decided limb may be negative, so the verdict does not by itself state support for either association."))
    return out


def main():
    if sha256(SPEC) != SPEC_SHA256:
        raise SystemExit("Specification changed; write an amendment instead.")
    out = build()
    text = json.dumps(out, indent=1, default=lambda v: v.item() if isinstance(v, np.generic) else str(v))
    (OUT / "verdict_qualified.json").write_text(text)
    (H / "verdict_qualified.json").write_text(text)
    here = Path(__file__).resolve().parent
    scripts = [here / name for name in ("s4a_meta_recompute.py", "s4b_replay_immune.py", "s4c_gate_calibration.py", "s4d_sensitivities.py", "s4e_verdict_qualified.py", "meta_re.py", "common.py")]
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s4a_meta_recompute.py; OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s4b_replay_immune.py; OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s4d_sensitivities.py; OMP_NUM_THREADS=1 .venv/bin/python -I ccrcc_analysis/remediation/s4c_gate_calibration.py --workers 4; .venv/bin/python -I ccrcc_analysis/remediation/s4e_verdict_qualified.py", 20261105,
                 [SPEC, H / "verdict.json", OUT_ROOT / "s2b_site_heterogeneity" / "meta_results.csv", OUT_ROOT / "s2b_site_heterogeneity" / "site_hr_lp.csv", OUT_ROOT / "s2b_site_heterogeneity" / "site_hr_full_covariates.csv", OUT_ROOT / "s2a_third_cohort" / "survival_estimates.csv", H / "SPEC_2026-11-05_S3.md", H / "gene_sets.json", H / "a_axes" / "gate_scores.csv", H / "g_survival" / "survival_scores.csv"],
                 purpose="Adjudication of the independent check of stages 2 and 3. Post hoc throughout. Nothing here overwrites an earlier output; hypoxia/verdict_qualified.json is a new file.",
                 notes="RP_tolerance in p11_gate_calibration/curated_gate_rows.csv reads 0.05 because these rows ran before the reporting fix in s3_common.matched_pt; all 200 sets were found within 200 attempts at the specified 0.03.", code=scripts)
    print(text[:1800])


if __name__ == "__main__":
    main()
