"""Stage 3 guards: each test passes on the corrected code and fails when CCRCC_TEST_INJECT reintroduces its bug.
    .venv/bin/python ccrcc_analysis/remediation/s3_mutation_checks.py
"""
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REPO, outdir, write_readme  # noqa: E402
import pandas as pd  # noqa: E402

OUT = outdir("hypoxia") / "tests"
OUT.mkdir(parents=True, exist_ok=True)
TESTS = str(REPO / "ccrcc_analysis/tests/test_stage3.py")
CHECKS = [("s3_fold_residuals_use_all_rows", "Residual model fit on test rows as well", "test_fold_residuals_ignore_test_rows"),
          ("s3_permute_ignores_blocks", "Permutation crosses PT blocks and sites", "test_block_permutation_stays_in_site_and_block"),
          ("s3_partial_ignores_covariates", "Partial Spearman drops its covariates", "test_partial_spearman_removes_a_confounder"),
          ("s3_spline_unrestricted", "Spline not restricted in the tails", "test_rcs_linear_beyond_boundary_knots"),
          ("s3_immune_ignores_cptac", "Immune label ignores CPTAC", "test_immune_label_truth_table"),
          ("s3_morphology_ignores_random", "Morphology label ignores the matched random scores", "test_morphology_label_truth_table"),
          ("s3_verdict_ignores_gate", "Verdict ignores the separability gate", "test_verdict"),
          ("s3_swaps_cross_deciles", "Random sets leave the expression decile", "test_matched_expression_keeps_deciles or test_matched_pt_hits_target_and_deciles"),
          ("s3_card_wrong_column", "Card parser returns identifiers, not symbols", "test_card_parser_reads_symbols")]


def run(selection, inject=""):
    env = dict(os.environ, CCRCC_TEST_INJECT=inject, OMP_NUM_THREADS="1")
    result = subprocess.run([str(REPO / ".venv/bin/python"), "-m", "pytest", "-q", "-x", "--no-header", "-p", "no:cacheprovider", TESTS, "-k", selection], cwd=REPO, env=env, capture_output=True, text=True)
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
    write_readme(OUT, ".venv/bin/python ccrcc_analysis/remediation/s3_mutation_checks.py", "tests use fixed seeds", [Path(TESTS)], purpose="Each stage 3 guard passes on the corrected code and fails when its bug is reintroduced.")
    print("all guards work:", bool(table.guard_works.all()))


if __name__ == "__main__":
    main()
