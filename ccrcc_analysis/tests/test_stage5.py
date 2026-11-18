"""Stage 5 guards: the clear-cell selection, the published-list selection, the two named standardizations, the comparator filter and the reading rules."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "remediation"))
import s5_common as S  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
OLD = REPO / "results" / "remediation_2026-11-05"
OUT = S.OUT
ANNOTATED = {"C3L-00359", "C3N-00313", "C3N-00435", "C3N-00492", "C3N-00832", "C3N-01175", "C3N-01180"}
FLAGGED_CLEAR_CELL = {"C3N-00315", "C3N-01648"}
NON_CLEAR = "non-Clear Cell renal cell carcinoma"


def clinical_labels():
    return pd.read_csv(REPO / "ccrcc_data" / "cptac_ccrcc" / "clinical.csv").set_index("Patient_ID").histologic_type


def test_spec_is_unchanged():
    S.check_spec()


def test_spec_holds_the_coordinator_note_verbatim():
    text = S.SPEC.read_text()
    for sentence in ("Coordinator note, written before any stage 5 result was computed.", "It therefore cannot count as a pre-specified replication.", "The user decides which is primary."):
        assert sentence in text


# Subset selection -------------------------------------------------------------------------------------------------------
def test_clear_cell_selection_is_an_exact_match():
    labels = pd.Series({"a": S.CLEAR_CELL_LABEL, "b": NON_CLEAR, "c": S.CLEAR_CELL_LABEL, "d": "Papillary"})
    assert list(S.clear_cell_patients(labels)) == ["a", "c"]


def test_clear_cell_selection_on_the_real_table():
    labels = clinical_labels()
    selected = set(S.clear_cell_patients(labels))
    assert len(labels) == 110
    assert len(selected) == 103
    assert selected.isdisjoint(ANNOTATED)
    assert set(labels.index) - selected == ANNOTATED


def test_flagged_exclusion_inside_the_restricted_set():
    labels = clinical_labels()
    table = pd.read_csv(OLD / "d02a_nephron_index" / "tumor_table_CPTAC.csv", index_col=0)
    flagged = table.index[table.flag_non_ccrcc_phenotype.astype(bool)]
    restricted = S.clear_cell_patients(labels)
    kept = S.without(restricted, flagged)
    assert len(kept) == 101
    assert set(restricted) - set(kept) == FLAGGED_CLEAR_CELL


def test_without_keeps_the_given_order():
    assert list(S.without(["c", "a", "b"], ["a"])) == ["c", "b"]


def test_published_list_keeps_only_listed_ccrcc():
    pathology = pd.Series({"p1": "ccRCC", "p2": "ChRCC", "p3": "PRCC T1"})
    status = S.published_status(["p1", "p2", "p4"], pathology)
    assert status.to_dict() == {"p1": "ccRCC", "p2": "ChRCC", "p4": S.NOT_LISTED}
    assert list(S.listed_cases(status)) == ["p1"]


# Standardizations -------------------------------------------------------------------------------------------------------
def planted_expression():
    rng = np.random.default_rng(1)
    patients = [f"p{i}" for i in range(40)]
    values = rng.normal(0, 1, (40, 3))
    values[:10] += 5  # the removed tumors are shifted, so the two standardizations must differ
    return pd.DataFrame(values, index=patients, columns=["g1", "g2", "g3"]), patients[10:]


def test_rebuilt_uses_means_of_the_subset():
    expr, subset = planted_expression()
    rebuilt = S.score_rebuilt(expr, ["g1", "g2", "g3"], subset)
    assert list(rebuilt.index) == subset
    assert rebuilt.mean() == pytest.approx(0, abs=1e-9)


def test_all_tumor_uses_means_of_all_tumors():
    expr, subset = planted_expression()
    all_tumor = S.score_all_tumor(expr, ["g1", "g2", "g3"], subset)
    assert list(all_tumor.index) == subset
    assert all_tumor.mean() < -0.1
    z = (expr - expr.mean(0)) / (expr.std(0) + 1e-9)
    assert all_tumor.to_numpy() == pytest.approx(z.loc[subset].mean(axis=1).to_numpy())


def test_names_match_the_two_saved_values():
    """The earlier impact list reversed these names. Rebuilt gives 0.5346 and all-tumor gives 0.5279."""
    import cptac_external as CE
    import nephron_index as NI
    from s2d_flag_swap import cox_set
    tumor = NI.load_cohort("CPTAC")["tumor_log"].astype(float)
    table = pd.read_csv(OLD / "d02a_nephron_index" / "tumor_table_CPTAC.csv", index_col=0)
    flagged = table.index[table.flag_non_ccrcc_phenotype.astype(bool)]
    kept = S.without(tumor.index, flagged)
    clin = CE.clinical()

    def hazard(scorer):
        frame = clin.reindex(kept)[S.COV4 + ["os_time", "os_event"]].copy()
        frame["pt"] = scorer(tumor, S.PT, kept)
        return cox_set(frame, "pt", S.COV4)["estimate"]
    assert hazard(S.score_rebuilt) == pytest.approx(0.5346372520720093, abs=1e-9)
    assert hazard(S.score_all_tumor) == pytest.approx(0.5278872831598714, abs=1e-9)


# Comparator filter ------------------------------------------------------------------------------------------------------
def planted_table():
    return pd.DataFrame({"KEEP_DCT": [9, 1, 1, 0], "KEEP_TAL": [1, 1, 8, 0], "DROP_PT": [1, 9, 1, 0], "PANEL": [9, 1, 1, 0], "DROP_THIN": [1, 1, 1, 7], "DROP_ZERO": [0, 0, 0, 0]}, index=["DCT", "PT-A", "TAL", "tAL"], dtype=float)


def test_filter_keeps_only_genes_highest_in_distal_types():
    genes = ["KEEP_DCT", "KEEP_TAL", "DROP_PT", "DROP_THIN", "DROP_ZERO", "ABSENT"]
    assert S.distal_filter(genes, planted_table(), pt_panel=[]) == ["KEEP_DCT", "KEEP_TAL"]


def test_filter_removes_genes_shared_with_the_pt_panel():
    assert S.distal_filter(["KEEP_DCT", "PANEL"], planted_table(), pt_panel=["PANEL"]) == ["KEEP_DCT"]


def test_strict_filter_uses_only_dct_and_cnt():
    assert S.distal_filter(["KEEP_DCT", "KEEP_TAL"], planted_table(), pt_panel=[], keep_types=S.STRICT_TYPES) == ["KEEP_DCT"]


def test_filter_table_drops_donors_below_the_cell_threshold():
    groups = ["normal|d1|DCT", "normal|d2|DCT", "normal|d1|Podo", "ccRCC|d3|DCT"]
    meta = pd.DataFrame(dict(group=groups, dataset=["normal", "normal", "normal", "ccRCC"], patient=["d1", "d2", "d1", "d3"], anno=["DCT", "DCT", "Podo", "DCT"], cells=[30, 5, 4, 100]))
    matrix = pd.DataFrame(dict(G=[2.0, 100.0, 50.0, 70.0]), index=groups)
    table = S.donor_type_means(matrix, meta)
    assert list(table.index) == ["DCT"]
    assert table.loc["DCT", "G"] == pytest.approx(2.0)


def test_real_table_reproduces_the_printed_composition():
    from s2a_third_cohort import distal_set
    matrix, meta = S.load_pseudobulk()
    counts = S.composition_counts(distal_set(), S.donor_type_means(matrix, meta))
    assert counts["total"] == 137
    assert (counts["DCT or CNT"], counts["PT state"], counts["thin limb or TAL"], counts["principal or intercalated"], counts["elsewhere"], counts["absent"]) == (37, 34, 22, 21, 19, 4)
    assert (counts["reach_1cp10k"], counts["reach_1cp10k_pt"]) == (74, 16)


def test_real_filter_drops_every_pt_panel_and_pt_dominant_gene():
    from s2a_third_cohort import distal_set
    matrix, meta = S.load_pseudobulk()
    table = S.donor_type_means(matrix, meta)
    genes = distal_set()
    kept = S.distal_filter(genes, table, S.PT)
    assert "PCK1" in genes and "PCK1" not in kept
    assert not set(kept) & set(S.PT)
    top = S.highest_type(table, kept)
    assert set(top) <= set(S.DISTAL_TYPES)
    assert not {"PT-A", "PT-B", "PT-C"} & set(top)
    assert S.distal_filter(genes, table, S.PT, keep_types=S.STRICT_TYPES) == [g for g in kept if top[g] in S.STRICT_TYPES]


# Reading rules ----------------------------------------------------------------------------------------------------------
def test_robustness_rule_reads_inside_and_status():
    assert S.robustness_read(0.8, 0.6, 1.1, 0.5, 1.08, 1.0)["read"] == "robust"
    moved = S.robustness_read(0.45, 0.3, 0.7, 0.5, 1.08, 1.0)
    assert moved["read"] == "sensitive" and moved["inside_reference_interval"] is False
    status = S.robustness_read(0.588, 0.393, 0.881, 0.496, 1.080, 1.0)
    assert status["inside_reference_interval"] is True and status["null_status_changed"] is True and status["read"] == "sensitive"


def test_specificity_rule_reproduces_the_saved_labels():
    joint = pd.read_csv(OLD / "s2a_third_cohort" / "joint_pt_distal.csv")
    saved = json.loads((OLD / "s2a_third_cohort" / "decision.json").read_text())["specificity_joint_labels"]
    for cohort, label in saved.items():
        p = joint[(joint.cohort == cohort) & (joint.term == "pt")].iloc[0]
        q = joint[(joint.cohort == cohort) & (joint.term == "distal")].iloc[0]
        assert S.specificity_label(p.lo, p.hi, q.lo, q.hi) == label


def test_s5a_rule_needs_both_cohorts():
    assert S.above_random(0.7, 0.6, 0.7, 0.6) == "above random"
    assert S.above_random(0.7, 0.6, 0.5, 0.6) == "not beyond random"
    assert S.below_random(-0.3, 0.1, -0.3, -0.1) == "below random"
    assert S.below_random(-0.3, 0.1, 0.0, -0.1) == "not beyond random"


def saved_elements():
    results = pd.read_csv(OLD / "d02a_nephron_index" / "d02a_conditional_results.csv")
    gates = pd.read_csv(OLD / "d02a_nephron_index" / "index_gates.csv").set_index("cohort")
    return (S.elements_for_cohort(results[results.cohort == name], gates.loc[name]) for name in ("TCGA", "CPTAC"))


def test_element_evaluator_reproduces_the_saved_decision_table():
    tcga, cptac = saved_elements()
    combined = S.combine_elements(tcga, cptac).set_index("element")
    saved = pd.read_csv(OLD / "d02_verdict" / "decision_table_prespecified.csv")
    saved["element"] = saved.rule.str.split(" ").str[0]
    assert len(saved) == len(combined)
    for _, row in saved.iterrows():
        assert bool(combined.loc[row.element, "met"]) == bool(row.met), row.element


def test_combine_uses_tcga_only_and_either_as_in_the_table():
    tcga, cptac = saved_elements()
    tcga, cptac = tcga.copy(), cptac.copy()
    cptac.loc[cptac.element == "A2", "met"] = False  # CPTAC has no A2 reading
    tcga.loc[tcga.element == "Subset", "met"] = False
    cptac.loc[cptac.element == "Subset", "met"] = True
    combined = S.combine_elements(tcga, cptac).set_index("element")
    assert bool(combined.loc["A2", "met"]) is True
    assert bool(combined.loc["Subset", "met"]) is True
    assert combined.loc["A2", "cptac"] == ""


def test_verdict_of_record_is_untouched():
    assert json.loads((OLD / "d02_verdict" / "verdict.json").read_text())["prespecified_label"] == "mixture"


# Outputs, when present --------------------------------------------------------------------------------------------------
def test_d_outputs_state_the_verdict_of_record():
    path = OUT / "s5d_admixture" / "elements_by_set.csv"
    if not path.exists():
        pytest.skip("S5-D has not run")
    table = pd.read_csv(path)
    assert (table.status == S.VERDICT_NOTE).all()
    assert "mixture" in S.VERDICT_NOTE and "never replaces" in S.VERDICT_NOTE
    payload = json.loads((OUT / "s5d_admixture" / "verdict_of_record.json").read_text())
    assert payload["verdict_of_record"] == "mixture" and payload["label_derived_in_this_stage"] is None


def test_b_counts_output():
    path = OUT / "s5b_cptac" / "counts_verified.json"
    if not path.exists():
        pytest.skip("S5-B has not run")
    counts = json.loads(path.read_text())
    assert counts["cox_complete_cases"]["A all tumors"] == dict(n=104, deaths=21)
    assert counts["cox_complete_cases"]["R labeled clear-cell"] == dict(n=97, deaths=20)
    assert counts["tumors_per_set"]["RF labeled clear-cell, flagged excluded"] == 101


def test_c_filter_output():
    path = OUT / "s5c_comparator" / "comparator_gene_filter.csv"
    if not path.exists():
        pytest.skip("S5-C has not run")
    table = pd.read_csv(path)
    kept = table[table.kept_filtered]
    assert not kept.in_pt_panel.any()
    assert set(kept.highest_type) <= set(S.DISTAL_TYPES)
    assert set(table[table.kept_dct_cnt_only].gene) <= set(kept.gene)
