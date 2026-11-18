"""S5-D: admixture rule elements on subsets, with the tumor background term rebuilt in each. Post hoc. This never replaces the verdict of record, mixture.
No label is derived from these elements. Spec: results/remediation_2026-11-06/s5_population_controls/SPEC_2026-11-06_S5.md.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5d_admixture.py
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s5_common as S  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import d02a_conditional as DC  # noqa: E402
import d02a_validate_index as DV  # noqa: E402
import modules as mod  # noqa: E402
import nephron_index as NI  # noqa: E402
from common import CPTAC, OUT_ROOT, XPS  # noqa: E402

OUT = S.subdir("s5d_admixture")
SAVED = OUT_ROOT / "d02a_nephron_index"
VERDICT = OUT_ROOT / "d02_verdict"
ORIGINAL_LOAD = NI.load_cohort
TOLERANCE = 1e-9
RULE_ROWS = [S.R2, S.ATT, S.E3_NAME, S.COS, S.SHARE, S.A3_MEDIAN, S.A3_P90, S.A4_SD, S.A4_HR, S.A5_SPREAD, S.SUBSET_CORTEX, S.SUBSET_MEDIAN, "Normal PT:nephron ratio p95", "n_tumors"]
GATE_COLUMNS = ["auc", "pooled_normal_over_tumor", "f_det", "subindex_mean_spearman"]


def subset_cohort(cohort, patients):
    """Tumor tables restricted to the set. Normal tables are unchanged, so the anchors come from the same normals."""
    out = dict(cohort)
    out["tumor_tpm"] = cohort["tumor_tpm"].loc[patients]
    out["tumor_log"] = cohort["tumor_log"].loc[patients]
    return out


def gates_for(name, cohort, rng):
    NI.load_cohort = lambda _: cohort
    try:
        return DV.validate(name, rng)[0]
    finally:
        NI.load_cohort = ORIGINAL_LOAD


def saved_decision_gate():
    """The evaluator, applied to saved files, returns every saved `met` value."""
    results = pd.read_csv(SAVED / "d02a_conditional_results.csv")
    gates = pd.read_csv(SAVED / "index_gates.csv").set_index("cohort")
    tcga = S.elements_for_cohort(results[results.cohort == "TCGA"], gates.loc["TCGA"])
    cptac = S.elements_for_cohort(results[results.cohort == "CPTAC"], gates.loc["CPTAC"])
    combined = S.combine_elements(tcga, cptac)
    saved = pd.read_csv(VERDICT / "decision_table_prespecified.csv")
    saved["element"] = saved.rule.str.split(" ").str[0].replace({"Subset": "Subset"})
    merged = combined.merge(saved[["element", "met"]], on="element", suffixes=("", "_saved"))
    if len(merged) != len(saved) or not (merged.met == merged.met_saved).all():
        raise SystemExit("Element evaluator does not reproduce the saved decision table:\n" + merged.to_string())
    return tcga, cptac, combined


def main():
    S.check_spec()
    S.check_disk()
    started = time.time()
    saved_t, saved_c, saved_combined = saved_decision_gate()
    print("evaluator gate passed", flush=True)
    image = pd.read_csv(XPS / "oof_abmil.csv", index_col=0)
    cohort_t, table_t = DC.assemble_tcga()
    cohort_c, table_c = DC.assemble_cptac()
    flag_t = pd.read_csv(SAVED / "tumor_table_TCGA.csv", index_col=0).flag_non_ccrcc_phenotype.astype(bool)
    flag_c = pd.read_csv(SAVED / "tumor_table_CPTAC.csv", index_col=0).flag_non_ccrcc_phenotype.astype(bool)
    labels = pd.read_csv(CPTAC / "clinical.csv").set_index("Patient_ID").histologic_type
    clear = set(S.clear_cell_patients(labels))
    print("loaded", round(time.time() - started), "rss", round(S.max_rss_gb(), 2), flush=True)

    # Gate 1: the code path on all tumors, same seed order, reproduces saved rule rows and gates.
    saved_rows = pd.read_csv(SAVED / "d02a_conditional_results.csv")
    saved_gates = pd.read_csv(SAVED / "index_gates.csv").set_index("cohort")
    DC.OUT = S.subdir("s5d_admixture/all_tumors")
    rng = np.random.default_rng(S.SEED)
    _, rows_t, _, _ = DC.run_cohort("TCGA", cohort_t, table_t, DC.TCGA_COV, rng, image=image)
    print("TCGA all done", round(time.time() - started), "rss", round(S.max_rss_gb(), 2), flush=True)
    _, rows_c, _, _ = DC.run_cohort("CPTAC", cohort_c, table_c, DC.CPTAC_COV, rng, image=None)
    print("CPTAC all done", round(time.time() - started), "rss", round(S.max_rss_gb(), 2), flush=True)
    rng_gate = np.random.default_rng(S.SEED)
    gate_t = gates_for("TCGA", cohort_t, rng_gate)
    gate_c = gates_for("CPTAC", cohort_c, rng_gate)
    worst = 0.0
    compared = 0
    for name, rows, gate in (("TCGA", rows_t, gate_t), ("CPTAC", rows_c, gate_c)):
        for analysis in RULE_ROWS:
            a = rows[rows.analysis == analysis].iloc[0]
            b = saved_rows[(saved_rows.cohort == name) & (saved_rows.analysis == analysis)].iloc[0]
            for column in ("estimate", "ci_lo", "ci_hi"):
                if pd.notna(b[column]):
                    worst = max(worst, abs(float(a[column]) - float(b[column])))
                    compared += 1
        for column in GATE_COLUMNS:
            worst = max(worst, abs(float(gate[column]) - float(saved_gates.loc[name, column])))
            compared += 1
    if worst > TOLERANCE:
        raise SystemExit(f"Reproduction gate failed: largest difference {worst}")
    print("reproduction gate", compared, worst, flush=True)
    reference = dict(TCGA=S.elements_for_cohort(rows_t, gate_t), CPTAC=S.elements_for_cohort(rows_c, gate_c))

    # Subsets.
    flagged_t, flagged_c = set(flag_t[flag_t].index), set(flag_c[flag_c].index)
    sets = [("TCGA", "flagged excluded", cohort_t, table_t, DC.TCGA_COV, [p for p in cohort_t["tumor_log"].index if p not in flagged_t]),
            ("CPTAC", "flagged excluded", cohort_c, table_c, DC.CPTAC_COV, [p for p in cohort_c["tumor_log"].index if p not in flagged_c]),
            ("CPTAC", "labeled clear-cell", cohort_c, table_c, DC.CPTAC_COV, [p for p in cohort_c["tumor_log"].index if p in clear])]
    expected = {("TCGA", "flagged excluded"): 503, ("CPTAC", "flagged excluded"): 102, ("CPTAC", "labeled clear-cell"): 103}
    element_rows, rule_rows, computed = [], [], {}
    for name, label, cohort, table, covariates, patients in sets:
        if len(patients) != expected[(name, label)]:
            raise SystemExit(f"{name} {label}: {len(patients)} tumors")
        DC.OUT = S.subdir(f"s5d_admixture/{name}_{label.replace(' ', '_').replace('-', '_')}")
        part = subset_cohort(cohort, patients)
        tumor_log = part["tumor_log"]
        sub_table = table.loc[[p for p in table.index if p in set(patients)]].copy()
        # Every score is rebuilt in the set, as the rule's quantities are defined on the analysis set.
        sub_table["pt"] = mod.module_score(tumor_log, S.PT).reindex(sub_table.index)
        sub_table["fao"] = mod.module_score(tumor_log, S.FAO).reindex(sub_table.index)
        sub_table["myeloid"] = mod.module_score(tumor_log, S.MYELOID).reindex(sub_table.index)
        rng = np.random.default_rng(S.SEED)
        result, rows, _, _ = DC.run_cohort(name, part, sub_table, covariates, rng, image=None)
        gate = gates_for(name, part, np.random.default_rng(S.SEED))
        elements = S.elements_for_cohort(rows, gate)
        computed[(name, label)] = elements
        ref = reference[name].set_index("element")
        for _, row in elements.iterrows():
            element_rows.append(dict(cohort=name, set=label, tumors=len(patients), element=row.element, threshold=row.threshold, value=row.value, met=bool(row.met), all_tumor_value=ref.loc[row.element, "value"], all_tumor_met=bool(ref.loc[row.element, "met"]), met_changed=bool(row.met != ref.loc[row.element, "met"]), status=S.VERDICT_NOTE))
        for analysis in RULE_ROWS:
            r = rows[rows.analysis == analysis].iloc[0]
            rule_rows.append(dict(cohort=name, set=label, analysis=analysis, estimate=r.estimate, ci_lo=r.ci_lo, ci_hi=r.ci_hi, n=r.n, events=r.events))
        rule_rows.append(dict(cohort=name, set=label, analysis="background term: mean over nephron genes of the 5th percentile, TPM", estimate=float(NI.anchors(part["tumor_tpm"], part["normal_tpm"], NI.all_frozen_genes())[1].mean()), n=len(patients)))
        rule_rows.append(dict(cohort=name, set=label, analysis="tumors above 0.5, cortex-rich anchor, count", estimate=float((result.attr_share_cortex_rich > 0.5).sum()), n=len(patients)))
        print(name, label, "done", round(time.time() - started), "rss", round(S.max_rss_gb(), 2), flush=True)
    elements_table = pd.DataFrame(element_rows)
    elements_table.to_csv(OUT / "elements_by_set.csv", index=False)
    rule_table = pd.DataFrame(rule_rows)
    for name, table_full, gate, rows in (("TCGA", cohort_t, gate_t, rows_t), ("CPTAC", cohort_c, gate_c, rows_c)):
        for analysis in RULE_ROWS:
            r = rows[rows.analysis == analysis].iloc[0]
            rule_table = pd.concat([rule_table, pd.DataFrame([dict(cohort=name, set="all tumors", analysis=analysis, estimate=r.estimate, ci_lo=r.ci_lo, ci_hi=r.ci_hi, n=r.n, events=r.events)])], ignore_index=True)
        rule_table = pd.concat([rule_table, pd.DataFrame([dict(cohort=name, set="all tumors", analysis="background term: mean over nephron genes of the 5th percentile, TPM", estimate=float(NI.anchors(table_full["tumor_tpm"], table_full["normal_tpm"], NI.all_frozen_genes())[1].mean()), n=len(table_full["tumor_tpm"]))])], ignore_index=True)
    rule_table.to_csv(OUT / "rule_element_rows.csv", index=False)

    # Two-cohort pairings.
    pairings = {"flagged excluded in both cohorts": (computed[("TCGA", "flagged excluded")], computed[("CPTAC", "flagged excluded")]), "TCGA all tumors with the 103 CPTAC tumors": (reference["TCGA"], computed[("CPTAC", "labeled clear-cell")])}
    pair_rows = []
    all_combined = S.combine_elements(reference["TCGA"], reference["CPTAC"]).set_index("element")
    for label, (t, c) in pairings.items():
        combined = S.combine_elements(t, c)
        for _, row in combined.iterrows():
            pair_rows.append(dict(pairing=label, element=row.element, threshold=row.threshold, tcga=row.tcga, cptac=row.cptac, met=bool(row.met), met_all_tumors=bool(all_combined.loc[row.element, "met"]), met_changed=bool(row.met != all_combined.loc[row.element, "met"]), status=S.VERDICT_NOTE))
    pairs = pd.DataFrame(pair_rows)
    pairs.to_csv(OUT / "elements_two_cohort.csv", index=False)

    # The removed partial values, on the record: same saved column, background term not rebuilt.
    partial_rows = []
    for name, flag in (("TCGA", flag_t), ("CPTAC", flag_c)):
        saved = pd.read_csv(SAVED / f"tumor_table_{name}.csv", index_col=0)
        keep = saved[~flag.reindex(saved.index).fillna(False).astype(bool)]
        partial_rows.append(dict(cohort=name, set="flagged excluded, background term not rebuilt, saved column", tumors=len(keep), median=float(keep.attr_share_cortex_rich.median()), p90=float(keep.attr_share_cortex_rich.quantile(0.9)), share_above_half=float((keep.attr_share_cortex_rich > 0.5).mean()), count_above_half=int((keep.attr_share_cortex_rich > 0.5).sum()), count_above_half_all_tumors=int((saved.attr_share_cortex_rich > 0.5).sum()), flagged_above_half_all_tumors=int((saved[flag.reindex(saved.index).fillna(False).astype(bool)].attr_share_cortex_rich > 0.5).sum())))
    pd.DataFrame(partial_rows).to_csv(OUT / "background_not_rebuilt_for_comparison.csv", index=False)

    changed = elements_table[elements_table.met_changed][["cohort", "set", "element", "all_tumor_value", "value", "all_tumor_met", "met"]]
    changed.to_csv(OUT / "elements_that_changed.csv", index=False)
    S.write_json(OUT / "verdict_of_record.json", dict(verdict_of_record="mixture", statement=S.VERDICT_NOTE, source="results/remediation_2026-11-05/d02_verdict/verdict.json", label_derived_in_this_stage=None))
    S.write_json(OUT / "run_summary.json", dict(gate_values_compared=compared, largest_difference=worst, evaluator_reproduces_saved_table=True, seconds=round(time.time() - started), max_rss_gb=round(S.max_rss_gb(), 3)))
    pd.set_option("display.width", 240, "display.max_columns", 30, "display.max_rows", 200, "display.max_colwidth", 60)
    print(elements_table.drop(columns=["threshold", "status"]).to_string())
    print(pairs.drop(columns=["threshold", "status"]).to_string())
    print(changed.to_string())
    print(pd.DataFrame(partial_rows).round(4).to_string())
    print(rule_table[rule_table.analysis.str.contains("background|count|cortex_rich|ratio p95")].round(4).to_string())
    print("total", round(time.time() - started), "rss", round(S.max_rss_gb(), 2), flush=True)


if __name__ == "__main__":
    main()
