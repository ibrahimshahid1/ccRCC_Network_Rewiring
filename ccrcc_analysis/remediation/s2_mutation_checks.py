"""Stage 2 guards: each test passes on the corrected code and fails when CCRCC_TEST_INJECT reintroduces its bug.
    .venv/bin/python ccrcc_analysis/remediation/s2_mutation_checks.py
"""
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REPO, outdir, write_readme  # noqa: E402
import pandas as pd  # noqa: E402

OUT = outdir("s2_tests")
TESTS = str(REPO / "ccrcc_analysis/tests/test_stage2.py")
CHECKS = [("s2_reml_is_dl", "REML estimator replaced by DL", "test_reml_solves_its_estimating_equation"),
          ("s2_hk_wrong_df", "Hartung-Knapp interval on the normal quantile", "test_dl_and_hartung_knapp_match_statsmodels"),
          ("s2_probe_lowest_mean", "Probe rule keeps the lowest mean", "test_probe_rule_keeps_highest_mean"),
          ("s2_infiltration_keeps_axis", "Infiltration keeps genes of the tested axis", "test_infiltration_drops_tested_axis_genes"),
          ("s2_stage_rule_ignores_n", "Stage rule ignores N", "test_stage_high_rule"),
          ("s2_contexts_wrong_scale", "Tile contexts at the wrong physical scale", "test_tile_contexts_are_four_corners")]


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
    write_readme(OUT, ".venv/bin/python ccrcc_analysis/remediation/s2_mutation_checks.py", "tests use fixed seeds", [Path(TESTS)], purpose="Each stage 2 guard passes on the corrected code and fails when its bug is reintroduced.")
    print("all guards work:", bool(table.guard_works.all()))


if __name__ == "__main__":
    main()
