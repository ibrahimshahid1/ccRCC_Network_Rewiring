"""Stage 5 guards: each test passes on the correct code and fails when CCRCC_TEST_INJECT reintroduces its bug.
    .venv/bin/python ccrcc_analysis/remediation/s5_mutation_checks.py
"""
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s5_common as S  # noqa: E402
import pandas as pd  # noqa: E402

OUT = S.subdir("tests")
TESTS = str(S.REPO / "ccrcc_analysis/tests/test_stage5.py")
CHECKS = [("s5_subset_substring", "Clear-cell selection by substring, which also takes the non-clear-cell label", "test_clear_cell_selection_is_an_exact_match or test_clear_cell_selection_on_the_real_table"),
          ("s5_subset_keeps_flagged", "Flagged sensitivity keeps the flagged tumors", "test_flagged_exclusion_inside_the_restricted_set or test_without_keeps_the_given_order"),
          ("s5_list_any_kidney_type", "Published-list selection takes every kidney type in the table", "test_published_list_keeps_only_listed_ccrcc"),
          ("s5_standardizations_swapped", "The two standardizations carry each other's names", "test_rebuilt_uses_means_of_the_subset or test_all_tumor_uses_means_of_all_tumors or test_names_match_the_two_saved_values"),
          ("s5_filter_keeps_pt_panel", "Filter keeps a gene shared with the PT panel", "test_filter_removes_genes_shared_with_the_pt_panel"),
          ("s5_filter_keeps_pt_dominant", "Filter keeps PT-dominant and other non-distal genes", "test_filter_keeps_only_genes_highest_in_distal_types or test_real_filter_drops_every_pt_panel_and_pt_dominant_gene"),
          ("s5_filter_no_cell_threshold", "Filter table ignores the 20-cell threshold", "test_filter_table_drops_donors_below_the_cell_threshold or test_real_table_reproduces_the_printed_composition"),
          ("s5_rule_ignores_status", "Robustness rule ignores the status against the null", "test_robustness_rule_reads_inside_and_status"),
          ("s5a_rule_one_cohort", "S5-A rule passes on one cohort", "test_s5a_rule_needs_both_cohorts"),
          ("s5_subset_rule_median_anchor", "Subset element uses the median anchor", "test_element_evaluator_reproduces_the_saved_decision_table")]


def run(selection, inject=""):
    env = dict(os.environ, CCRCC_TEST_INJECT=inject, OMP_NUM_THREADS="1")
    result = subprocess.run([str(S.REPO / ".venv/bin/python"), "-m", "pytest", "-q", "-x", "--no-header", "-p", "no:cacheprovider", TESTS, "-k", selection], cwd=S.REPO, env=env, capture_output=True, text=True)
    tail = result.stdout.strip().splitlines()[-1] if result.stdout.strip() else result.stderr.strip()[-200:]
    return result.returncode, tail


def main():
    rows = []
    for inject, label, selection in CHECKS:
        clean_code, clean_tail = run(selection)
        bug_code, bug_tail = run(selection, inject)
        rows.append(dict(bug=label, inject=inject, tests=selection, clean_exit=clean_code, clean_result=clean_tail, bug_exit=bug_code, bug_result=bug_tail, guard_works=clean_code == 0 and bug_code != 0))
        print(rows[-1], flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "mutation_results.csv", index=False)
    print("all guards work:", bool(table.guard_works.all()))


if __name__ == "__main__":
    main()
