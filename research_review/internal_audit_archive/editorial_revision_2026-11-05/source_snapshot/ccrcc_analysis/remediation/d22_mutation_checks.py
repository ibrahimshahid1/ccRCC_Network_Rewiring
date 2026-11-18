"""D22: show that each guarding test fails when its bug is reintroduced, and passes otherwise.
    .venv/bin/python ccrcc_analysis/remediation/d22_mutation_checks.py
"""
import os
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REPO, outdir, write_readme  # noqa: E402
import pandas as pd  # noqa: E402

OUT = outdir("d22_tests")
CHECKS = [("d01_self_inclusive", "D01 self-inclusive reference", "test_reference_excludes_own_donor or test_leave_self_out_has_no_null_deflation or test_saved_artifact_reproduces or test_matched_rewiring"),
          ("d18_double_argsort", "D18 double argsort ranks", "test_spearman_to_ref_handles_ties"),
          ("cptac_keeps_normals", "CPTAC .N rows kept", "test_cptac_loader_drops_normal_rows"),
          ("cptac_linear_rna", "D30 CPTAC RNA left linear", "test_cptac_rna_is_log2_tpm or test_cptac_real_file"),
          ("cv_no_leak_check", "CV leakage check disabled", "test_cv_leakage_check"),
          ("cv_site_crossing", "Site-crossing folds", "test_site_splits_never_cross_sites"),
          ("firth_sign_flip", "Firth Cox coefficient sign", "test_firth_cox_recovers"),
          ("ridge_scaler_uses_all", "Ridge scaler fit on train and test", "test_fast_ridge_matches_sklearn"),
          ("module_axes_tautology", "D15 immune and stromal mirror", "test_infiltration_adjustment"),
          ("amplitude_self_inclusive", "D15 amplitude includes the axis", "test_leave_out_amplitude"),
          ("mixing_on_log_scale", "D02 mixing on the log scale", "test_mix_is_linear"),
          ("consensus_is_gene_median", "D02 consensus reduced to gene median", "test_consensus_estimator")]


def run(selection, inject=""):
    env = dict(os.environ, CCRCC_TEST_INJECT=inject)
    result = subprocess.run([str(REPO / ".venv/bin/python"), "-m", "pytest", "-q", "-x", "--no-header", "-p", "no:cacheprovider", str(REPO / "ccrcc_analysis/tests/test_remediation.py"), "-k", selection],
                            cwd=REPO, env=env, capture_output=True, text=True)
    tail = result.stdout.strip().splitlines()[-1] if result.stdout.strip() else result.stderr.strip()[-200:]
    return result.returncode, tail


def main():
    rows = []
    for inject, label, selection in CHECKS:
        clean_code, clean_tail = run(selection)
        bug_code, bug_tail = run(selection, inject)
        rows.append(dict(bug=label, inject=inject, tests=selection, clean_exit=clean_code, clean_result=clean_tail, bug_exit=bug_code, bug_result=bug_tail, guard_works=bool(clean_code == 0 and bug_code != 0)))
        print(rows[-1], flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "mutation_results.csv", index=False)
    write_readme(OUT, ".venv/bin/python ccrcc_analysis/remediation/d22_mutation_checks.py", "tests use fixed seeds", [REPO / "ccrcc_analysis/tests/test_remediation.py", REPO / "ccrcc_analysis/tests/conftest.py"],
                 purpose="Each guarding test passes on the corrected code and fails when CCRCC_TEST_INJECT reintroduces its bug.")
    print(table[["bug", "clean_exit", "bug_exit", "guard_works"]].to_string())
    print("all guards work:", bool(table.guard_works.all()))


if __name__ == "__main__":
    main()
