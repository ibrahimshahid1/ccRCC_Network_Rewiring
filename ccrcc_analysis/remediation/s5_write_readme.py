"""Write README.md with input and code hashes and an output inventory for stage 5. Runs last, reads .git without running git.
    .venv/bin/python -I ccrcc_analysis/remediation/s5_write_readme.py
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s5_common as S  # noqa: E402

from common import ART, CPTAC, OUT_ROOT, REPO, TCGA, XPS, sha256  # noqa: E402

HERE = Path(__file__).resolve().parent
EXT = REPO / "data" / "external"
INPUTS = [CPTAC / "clinical.csv", CPTAC / "transcriptomics.csv", CPTAC / "proteomics.csv", TCGA / "TCGA-KIRC.star_tpm.tsv.gz", ART / "survival_full_table.csv", ART / "samples.csv", XPS / "oof_abmil.csv", XPS.parents[1] / "pt_morphology_labels.csv",
          OUT_ROOT / "_cache" / "tcga_log2tpm.npz", OUT_ROOT / "_cache" / "cptac_rna.npz", OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", OUT_ROOT / "d02a_nephron_index" / "tumor_table_CPTAC.csv", OUT_ROOT / "d02a_nephron_index" / "frozen_nephron_genes.json", OUT_ROOT / "d02a_nephron_index" / "d02a_conditional_results.csv", OUT_ROOT / "d02a_nephron_index" / "index_gates.csv",
          OUT_ROOT / "d02_verdict" / "decision_table_prespecified.csv", OUT_ROOT / "d02_verdict" / "verdict.json", OUT_ROOT / "d02_scrna_tables" / "pseudobulk_cp10k.npz", OUT_ROOT / "d02_scrna_tables" / "pseudobulk_meta.csv", OUT_ROOT / "d14_pt_definitions" / "raw_enrichr" / "PanglaoDB_Augmented_2021.txt",
          OUT_ROOT / "hypoxia" / "gene_sets.json", OUT_ROOT / "hypoxia" / "SPEC_2026-11-05_S3.md", OUT_ROOT / "hypoxia" / "a_axes" / "calibration_pt_with_scores.csv", OUT_ROOT / "s2a_third_cohort" / "survival_estimates.csv", OUT_ROOT / "s2a_third_cohort" / "joint_pt_distal.csv", OUT_ROOT / "s2a_third_cohort" / "random_set_hr.npy", OUT_ROOT / "s2a_third_cohort" / "emtab1980_patient_table.csv",
          OUT_ROOT / "s2c_module_axes" / "axes_labels.csv", OUT_ROOT / "s2c_module_axes" / "axes_intervals.csv", OUT_ROOT / "s2c_module_axes" / "random_reference.csv", OUT_ROOT / "s2d_flag_swap" / "sensitivity_results.csv", OUT_ROOT / "d07_cptac" / "cptac_survival_estimates.csv", OUT_ROOT / "d07_cptac" / "phenotype_sensitivity.csv",
          EXT / "emtab1980_2026-11-05" / "ccRCC_exp_log_quantile_normalized.txt", EXT / "a_mexp_2183_comments_2026-11-05" / "A-MEXP-2183_comments.txt", EXT / "a_mexp_2183_2026-11-05" / "A-MEXP-2183.adf.txt", EXT / "ccrcc_utokyo_2013_cbioportal_2026-11-05" / "clinical_patient.json", EXT / "ccrcc_utokyo_2013_cbioportal_2026-11-05" / "clinical_sample.json", EXT / "tcga_ccrcc_list_2026-11-06" / "ricketts_opendata_NIHMS958988-supplement-2.xlsx", S.SPEC]
OWN = ["s5_common.py", "s5a_reference.py", "s5b_cptac.py", "s5b_tcga_fetch.py", "s5b_tcga.py", "s5c_comparator.py", "s5d_admixture.py", "s5_claims.py", "s5_mutation_checks.py", "s5_write_readme.py"]
CALLED_UNCHANGED = ["s3a_axes.py", "s3_common.py", "s2a_third_cohort.py", "s2d_flag_swap.py", "d02a_conditional.py", "d02a_validate_index.py", "nephron_index.py", "bulk_io.py", "firth_cox.py", "common.py"]
OTHER = [REPO / "ccrcc_analysis" / "modules.py", REPO / "ccrcc_analysis" / "cptac_external.py", REPO / "ccrcc_analysis" / "cptac_io.py", REPO / "ccrcc_analysis" / "tests" / "test_stage5.py", REPO / "ccrcc_analysis" / "tests" / "conftest.py",
         REPO / "research_review" / "figures" / "scripts" / "report_14_figures.py", REPO / "research_review" / "figures" / "scripts" / "report_14_tables.py", REPO / "research_review" / "figures" / "scripts" / "report_14_template.tex"]
COMMANDS = """OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5a_reference.py
OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5b_cptac.py
.venv/bin/python -I ccrcc_analysis/remediation/s5b_tcga_fetch.py <route> <output name> <url>   (each attempt is in s5b_tcga/retrieval_log.csv)
OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5b_tcga.py
OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5c_comparator.py
OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5d_admixture.py
.venv/bin/python ccrcc_analysis/remediation/s5_mutation_checks.py
.venv/bin/python -I ccrcc_analysis/remediation/s5_claims.py
.venv/bin/python -I research_review/figures/scripts/report_14_figures.py
.venv/bin/python -I research_review/figures/scripts/report_14_tables.py
research_review/build_reports.sh 14_population_controls_addendum"""
NOTES = f"""Everything here is post hoc, under SPEC_2026-11-06_S5.md, written before any stage 5 quantity was computed. No dated rule, gene list or threshold changed and no earlier label was recomputed.

S5-D: {S.VERDICT_NOTE}

S5-B: the source-labeled CPTAC estimate does not replace the estimate on all 104 patients, it is not a pre-specified replication, and the user decides which is primary.

Standardization names: `{S.REBUILT}` is the `s2d_flag_swap.py` construction (0.5346 without flagged tumors); `{S.ALL_TUMOR}` is the `d02a_conditional.py` and `d07_cptac.py` construction (0.5279). Both standardize the final score again in the complete cases.

TCGA list: route 1 retrieved Ricketts 2018 Table S1 from the PMC Article Datasets copy at pmc-oa-opendata.s3.amazonaws.com; its size and MD5 match the bucket listing. Other attempts on that route, all in `s5b_tcga/retrieval_log.csv`: Europe PMC supplementaryFiles gave a 150-byte zip holding one empty image for Ricketts and a not-open-access XML error for Chen; Europe PMC fullTextXML gave HTTP 500 for both; PMC instance links gave download pages of 1,814 and 1,817 bytes holding a proof-of-work script, which was not run; the PMC OA service URL gave HTTP 404. Those two pages sit in `data/external/tcga_ccrcc_list_2026-11-06/` as receipts under the requested names `ricketts_NIHMS958988-supplement-2.xlsx` and `chen_NIHMS759824-supplement-1.xlsx`. They are HTML, not tables, and RECEIPT.csv shows their content type. Routes 2 to 4 were not needed. Chen 2016 tables were not retrieved.

Compute: one process at a time, OMP_NUM_THREADS=2, peak RSS 1.12 GB (`s5d_admixture/run_summary.json`). /Volumes/DATA was not read. No MIL, no image refit, no git command, nothing committed. `common.write_readme` runs git, so this README is written without it."""


def main():
    S.check_spec()
    code = [HERE / name for name in OWN + CALLED_UNCHANGED] + OTHER
    lines = S.readme_lines("s5_population_controls", "see Commands below", INPUTS, code, purpose="Stage 5: direct expression-matched reference for FAO and myeloid inflammation (S5-A), estimates on source-labeled ccRCC (S5-B), comparator with PT-dominant genes removed (S5-C), admixture rule elements on subsets (S5-D).", notes=NOTES)
    lines += ["", "## Commands, in order", "", "```", COMMANDS, "```", "", "## Outputs", "", "`output_sha256.csv` lists every file in this directory with its SHA-256."]
    (S.OUT / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    rows = []
    for path in sorted(S.OUT.rglob("*")):
        if path.is_file() and path.name != "output_sha256.csv":
            rows.append(dict(path=str(path.relative_to(S.OUT)), bytes=path.stat().st_size, sha256=sha256(path)))
    with open(S.OUT / "output_sha256.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["path", "bytes", "sha256"])
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows), "outputs hashed")


if __name__ == "__main__":
    main()
