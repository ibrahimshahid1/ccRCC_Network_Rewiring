"""Stage 4 guards: each test passes on the corrected code and fails when CCRCC_TEST_INJECT reintroduces its bug.
    .venv/bin/python ccrcc_analysis/remediation/s4_mutation_checks.py
"""
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REPO, outdir, write_readme  # noqa: E402
import pandas as pd  # noqa: E402

OUT = outdir("s4_adjudication") / "tests"
OUT.mkdir(parents=True, exist_ok=True)
TESTS = str(REPO / "ccrcc_analysis/tests/test_stage4.py")
CHECKS = [("s4_i2_tau2_based", "I squared computed from the REML tau squared", "test_i2_q_is_the_higgins_formula or test_i2_q_does_not_depend_on_the_tau2_estimator"),
          ("s4_hk_not_floored", "Hartung-Knapp multiplier allowed below 1", "test_trunc_hk_never_narrower_than_t_on_the_usual_variance"),
          ("s4_readme_no_code_hash", "README omits the code hash", "test_readme_records_code_hash"),
          ("s4_replay_ignores_values", "Replay comparison ignores value differences", "test_replay_comparison_flags_a_difference"),
          ("s4_qualified_changes_label", "Qualified verdict alters a rule label", "test_qualified_verdict_keeps_every_label"),
          ("s4_buffa_rule_ignores_change", "Buffa reading ignores the change in the statistic", "test_buffa_reading_rule")]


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
    write_readme(OUT, ".venv/bin/python ccrcc_analysis/remediation/s4_mutation_checks.py", "tests use fixed seeds", [Path(TESTS)], purpose="Each stage 4 guard passes on the corrected code and fails when its bug is reintroduced.")
    print("all guards work:", bool(table.guard_works.all()))


if __name__ == "__main__":
    main()
