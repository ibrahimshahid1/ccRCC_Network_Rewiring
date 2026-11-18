"""Stage 5 rows for research_review/claims_registry.csv, read from the output files. Existing rows are checked and left unchanged.
    .venv/bin/python -I ccrcc_analysis/remediation/s5_claims.py
"""
from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s5_common as S  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import REGISTRY, upsert_claims  # noqa: E402

SCRIPTS = dict(a="ccrcc_analysis/remediation/s5a_reference.py", b="ccrcc_analysis/remediation/s5b_cptac.py", t="ccrcc_analysis/remediation/s5b_tcga.py", c="ccrcc_analysis/remediation/s5c_comparator.py", d="ccrcc_analysis/remediation/s5d_admixture.py")
ROWS = []


def slug(text):
    return re.sub(r"[^A-Za-z0-9]+", "_", str(text)).strip("_")[:80]


def clean(value):
    if value is None or (isinstance(value, (float, np.floating)) and not np.isfinite(value)):
        return ""
    return float(value) if isinstance(value, (int, float, np.integer, np.floating)) else value


def add(claim_id, description, value, lo="", hi="", n="", events="", unit="patient", method="", status="exploratory", path="", script=""):
    ROWS.append(dict(claim_id=claim_id, description=description, value=clean(value), ci_low=clean(lo), ci_high=clean(hi), n=clean(n), events=clean(events), unit_of_analysis=unit, method=method, status=status, output_path=str(path), script=script))


def main():
    S.check_spec()
    # S5-A.
    path = S.OUT / "s5a_reference" / "calibration_fao_myeloid.csv"
    table = pd.read_csv(path)
    for _, row in table.iterrows():
        base = f"S5A.{slug(row.cohort)}.{row.score}"
        name = f"PT with {row.score}, {row.cohort}"
        add(f"{base}.r", f"{name}, Pearson r, patient bootstrap", row.r, row.lo, row.hi, row.n, method="s3a_axes.calibration, gene z-scores rebuilt in each resample", path=path, script=SCRIPTS["a"])
        add(f"{base}.pct_RE", f"{name}, percentile in 2,000 expression-matched sets", row.percentile_RE, row.RE_q025, row.RE_q975, row.n, unit="random gene set", method="R-E; interval columns hold the central 95 percent of the sets, a reference range", path=path, script=SCRIPTS["a"])
        add(f"{base}.RE_median", f"{name}, median r in expression-matched sets", row.RE_median, unit="random gene set", method="R-E", path=path, script=SCRIPTS["a"])
        add(f"{base}.pct_RES", f"{name}, percentile in 2,000 expression- and SD-matched sets", row.percentile_RES, n=row.n, unit="random gene set", method="R-ES", path=path, script=SCRIPTS["a"])
        add(f"{base}.partial_G", f"{name}, partial r given the global factor", row.partial_r_given_G, row.partial_RE_q025, row.partial_RE_q975, row.n, method="interval columns hold the central 95 percent of random partial r, a reference range", path=path, script=SCRIPTS["a"])
        add(f"{base}.pct_partial_G", f"{name}, percentile of the partial r in expression-matched sets", row.percentile_partial_G, n=row.n, unit="random gene set", method="R-E", path=path, script=SCRIPTS["a"])
    # S5-B, CPTAC.
    path = S.OUT / "s5b_cptac" / "cptac_results.csv"
    table = pd.read_csv(path)
    short = {"gene z-scores rebuilt in the subset": "rebuilt", "all-tumor gene z-scores": "all_tumor_z", "all tumors (the two standardizations coincide)": "reference"}
    for _, row in table.iterrows():
        add(f"S5B.cptac.{slug(row.set)}.{short[row.standardization]}.{slug(row.result)}", f"CPTAC {row.result}, {row.set}, {row.standardization}; read {row.read_vs_all_tumor} against all tumors", row.estimate, row.lo, row.hi, row.n, row.events, method="post hoc; does not replace the estimate on all 104 patients; the user decides which is primary", path=path, script=SCRIPTS["b"])
    path = S.OUT / "s5b_cptac" / "cptac_joint_labels.csv"
    for _, row in pd.read_csv(path).iterrows():
        add(f"S5B.cptac.joint_r.{slug(row.set)}.{short[row.standardization]}", f"CPTAC PT with comparator on joint-model patients, {row.set}, {row.standardization}; label: {row.specificity_label}", row.r_pt_distal, n=row.n, events=row.events, method="S2A specificity rule, unchanged", path=path, script=SCRIPTS["b"])
    path = S.OUT / "s5b_cptac" / "counts_verified.json"
    counts = json.loads(path.read_text())
    add("S5B.cptac.count.clear_cell", "CPTAC tumors labeled clear-cell", counts["clear_cell_in_rna_table"], unit="tumor", method="exact match on histologic_type", status="descriptive", path=path, script=SCRIPTS["b"])
    add("S5B.cptac.count.annotated", "CPTAC tumors annotated non-clear-cell", len(counts["annotated_non_clear_cell"]), unit="tumor", status="descriptive", path=path, script=SCRIPTS["b"])
    add("S5B.cptac.count.flagged_clear_cell", "CPTAC flagged tumors labeled clear-cell", len(counts["flagged_and_clear_cell"]), unit="tumor", status="descriptive", path=path, script=SCRIPTS["b"])
    add("S5B.cptac.mean_pt.annotated", "Mean all-tumor PT score, 7 annotated tumors", counts["mean_pt_all_tumor_score"]["annotated"], n=7, status="descriptive", path=path, script=SCRIPTS["b"])
    add("S5B.cptac.mean_pt.clear_cell", "Mean all-tumor PT score, 103 clear-cell tumors", counts["mean_pt_all_tumor_score"]["clear_cell"], n=103, status="descriptive", path=path, script=SCRIPTS["b"])
    path = S.OUT / "s5b_cptac" / "normals_check.json"
    normals = json.loads(path.read_text())
    add("S5B.cptac.normals.paired_annotated", "Of our 75 CPTAC normals, those paired with the 7 annotated tumors", normals["count_paired_with_annotated"], n=75, unit="normal sample", status="descriptive", path=path, script=SCRIPTS["b"])
    add("S5B.cptac.normals.largest_ca9", "Largest CA9 TPM among our 75 CPTAC normals", normals["largest_normal_ca9_tpm"], n=75, unit="normal sample", status="descriptive", path=path, script=SCRIPTS["b"])
    # S5-B, TCGA.
    path = S.OUT / "s5b_tcga" / "tcga_results.csv"
    table = pd.read_csv(path)
    for _, row in table.iterrows():
        add(f"S5B.tcga.{slug(row.form)}.{slug(row.set)}.{short[row.standardization]}", f"TCGA PT HR, {row.form}, {row.set}, {row.standardization}; read {row.read_vs_all_tumor}", row.estimate, row.lo, row.hi, row.n, row.events, method="Ricketts 2018 Table S1, PanKidney Pathology ccRCC; post hoc", path=path, script=SCRIPTS["t"])
    path = S.OUT / "s5b_tcga" / "join_counts.json"
    join = json.loads(path.read_text())
    for key, value in join["our_status_counts"].items():
        add(f"S5B.tcga.join.{slug(key)}", f"Of our 533 TCGA tumors, published status {key}", value, n=533, unit="tumor", status="descriptive", path=path, script=SCRIPTS["t"])
    add("S5B.tcga.join.table_ccrcc", "ccRCC cases in Ricketts 2018 Table S1", join["table_counts"]["ccRCC"], n=join["table_rows"], unit="tumor", status="descriptive", path=path, script=SCRIPTS["t"])
    add("S5B.tcga.join.table_not_ours", "Table S1 ccRCC cases not among our 533", len(join["published_ccrcc_not_in_our_533"]), unit="tumor", status="descriptive", path=path, script=SCRIPTS["t"])
    path = S.OUT / "s5b_tcga" / "status_by_flag.csv"
    cross = pd.read_csv(path, index_col=0)
    for status in cross.index:
        for column in cross.columns:
            add(f"S5B.tcga.flag.{slug(status)}.{column}", f"TCGA tumors with published status {status}, {column}", int(cross.loc[status, column]), unit="tumor", status="descriptive", path=path, script=SCRIPTS["t"])
    # S5-C.
    path = S.OUT / "s5c_comparator" / "marginal_models.csv"
    for _, row in pd.read_csv(path).iterrows():
        add(f"S5C.marginal.{slug(row.cohort)}.{slug(row.score)}", f"{row.score}, {row.cohort}, no-purity Cox HR", row.HR, row.lo, row.hi, row.n, row.events, method="s2a_third_cohort.cox_row", path=path, script=SCRIPTS["c"])
    path = S.OUT / "s5c_comparator" / "joint_models.csv"
    for _, row in pd.read_csv(path).iterrows():
        base = f"S5C.joint.{slug(row.cohort)}.{slug(row.comparator)}"
        add(f"{base}.pt", f"Joint PT term with {row.comparator} comparator, {row.cohort}; label: {row.specificity_label}", row.pt_hr, row.pt_lo, row.pt_hi, row.n, row.events, method="S2A specificity rule, unchanged", path=path, script=SCRIPTS["c"])
        add(f"{base}.comparator", f"Joint comparator term, {row.comparator}, {row.cohort}", row.comparator_hr, row.comparator_lo, row.comparator_hi, row.n, row.events, method="S2A specificity rule, unchanged", path=path, script=SCRIPTS["c"])
        add(f"{base}.r", f"PT with {row.comparator} comparator on joint-model patients, Pearson, {row.cohort}", row.r_pt_comparator, n=row.n, status="descriptive", path=path, script=SCRIPTS["c"])
        add(f"{base}.rho", f"PT with {row.comparator} comparator on joint-model patients, Spearman, {row.cohort}", row.rho_pt_comparator, n=row.n, status="descriptive", path=path, script=SCRIPTS["c"])
    path = S.OUT / "s5c_comparator" / "score_relations.csv"
    for _, row in pd.read_csv(path).iterrows():
        base = f"S5C.relation.{slug(row.cohort)}"
        add(f"{base}.r_pt_filtered", f"PT with filtered comparator, Pearson, all tumors, {row.cohort}", row.r_pt_filtered, row.r_lo, row.r_hi, row.n, method="patient bootstrap, 2,000", path=path, script=SCRIPTS["c"])
        add(f"{base}.rho_pt_filtered", f"PT with filtered comparator, Spearman, all tumors, {row.cohort}", row.rho_pt_filtered, n=row.n, status="descriptive", path=path, script=SCRIPTS["c"])
        add(f"{base}.rho_filtered_index", f"Filtered comparator with non-PT index, Spearman, {row.cohort}", row.rho_filtered_index, n=row.n, status="descriptive", path=path, script=SCRIPTS["c"])
        add(f"{base}.rho_unfiltered_index", f"Unfiltered comparator with non-PT index, Spearman, {row.cohort}", row.rho_unfiltered_index, n=row.n, status="descriptive", path=path, script=SCRIPTS["c"])
        add(f"{base}.r_filtered_unfiltered", f"Filtered with unfiltered comparator, Pearson, {row.cohort}", row.r_filtered_unfiltered, n=row.n, status="descriptive", path=path, script=SCRIPTS["c"])
    path = S.OUT / "s5c_comparator" / "random_10_gene_percentiles.csv"
    for _, row in pd.read_csv(path).iterrows():
        add(f"S5C.percentile.{slug(row.cohort)}.{slug(row.score)}", f"{row.score}, {row.cohort}, percentile among 2,000 random 10-gene HRs, no purity", row.percentile, row.random_q025, row.random_q975, row.reps, unit="random gene set", method="s2a_third_cohort.random_sets; interval columns hold the central 95 percent of random HRs, a reference range", path=path, script=SCRIPTS["c"])
    path = S.OUT / "s5c_comparator" / "genes_measured.csv"
    for _, row in pd.read_csv(path).iterrows():
        add(f"S5C.measured.{slug(row.cohort)}", f"Filtered comparator genes measured, {row.cohort}", row.filtered_measured, n=row.filtered_total, unit="gene", status="descriptive", path=path, script=SCRIPTS["c"])
    path = S.OUT / "s5c_comparator" / "run_summary.json"
    summary = json.loads(path.read_text())
    add("S5C.filter.kept", "Comparator genes kept by the filter", summary["filtered"], n=137, unit="gene", status="descriptive", path=path, script=SCRIPTS["c"])
    add("S5C.filter.kept_dct_cnt", "Comparator genes kept by the DCT and CNT sensitivity", summary["filtered_dct_cnt_only"], n=137, unit="gene", status="descriptive", path=path, script=SCRIPTS["c"])
    add("S5C.filter.reach_1cp10k", "Kept genes reaching 1 CP10K", summary["kept_reach_1cp10k"], n=summary["filtered"], unit="gene", status="descriptive", path=path, script=SCRIPTS["c"])
    add("S5C.filter.shared_index", "Kept genes shared with the non-PT index", len(summary["shared_with_index"]), n=summary["filtered"], unit="gene", status="descriptive", path=path, script=SCRIPTS["c"])
    add("S5C.filter.podo_above", "Kept genes with a below-threshold Podo mean above their table value", len(summary["kept_podo_above_table_value"]), n=summary["filtered"], unit="gene", status="descriptive", path=path, script=SCRIPTS["c"])
    # S5-D.
    path = S.OUT / "s5d_admixture" / "rule_element_rows.csv"
    table = pd.read_csv(path)
    for _, row in table.iterrows():
        add(f"S5D.{row.cohort}.{slug(row.set)}.{slug(row.analysis)}", f"Admixture rule row, {row.cohort}, {row.set}: {row.analysis}. {S.VERDICT_NOTE}", row.estimate, row.ci_lo, row.ci_hi, row.n, row.events, method="d02a_conditional.run_cohort, tumor background term rebuilt in the set", path=path, script=SCRIPTS["d"])
    path = S.OUT / "s5d_admixture" / "background_not_rebuilt_for_comparison.csv"
    for _, row in pd.read_csv(path).iterrows():
        add(f"S5D.{row.cohort}.not_rebuilt.p90", f"Cortex-rich attributable share p90, {row.cohort}, flagged excluded, background not rebuilt", row.p90, n=row.tumors, status="descriptive", path=path, script=SCRIPTS["d"])
        add(f"S5D.{row.cohort}.not_rebuilt.share", f"Share above 0.5, cortex-rich, {row.cohort}, flagged excluded, background not rebuilt", row.share_above_half, n=row.tumors, status="descriptive", path=path, script=SCRIPTS["d"])
    before = {}
    with open(REGISTRY, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            before[row["claim_id"]] = row
    new_ids = {row["claim_id"] for row in ROWS}
    if len(new_ids) != len(ROWS):
        raise SystemExit("Duplicate stage 5 claim ids.")
    overlap = {key for key in new_ids & set(before) if not key.startswith("S5")}
    if overlap:
        raise SystemExit(f"Stage 5 ids collide with earlier rows: {sorted(overlap)[:5]}")
    upsert_claims(ROWS)
    with open(REGISTRY, newline="", encoding="utf-8") as handle:
        after = {row["claim_id"]: row for row in csv.DictReader(handle)}
    changed = [key for key, row in before.items() if not key.startswith("S5") and after.get(key) != row]
    if changed:
        raise SystemExit(f"Earlier rows changed: {changed[:5]}")
    print(f"rows before {len(before)}, stage 5 rows {len(ROWS)}, rows after {len(after)}, earlier rows changed {len(changed)}")


if __name__ == "__main__":
    main()
