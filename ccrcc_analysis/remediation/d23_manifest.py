"""D23: run manifest for all analysis scripts, and D02 sample-level flags.
    .venv/bin/python ccrcc_analysis/remediation/d23_manifest.py
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, REPO, outdir, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import nephron_index as NI  # noqa: E402


def flags():
    out = OUT_ROOT / "d02a_nephron_index"
    rows = []
    for cohort in ("TCGA", "CPTAC"):
        data = NI.load_cohort(cohort)
        tumor = pd.read_csv(out / f"tumor_table_{cohort}.csv", index_col=0)
        tt, nt = data["tumor_tpm"], data["normal_tpm"]
        for sample in tumor.index[tumor.flag_non_ccrcc_phenotype.astype(bool)]:
            rows.append(dict(cohort=cohort, sample=sample, label="tumor", flag="CA9 and NDUFA4L2 low", CA9=tt.loc[sample, "CA9"], NDUFA4L2=tt.loc[sample, "NDUFA4L2"], UMOD=tt.loc[sample, "UMOD"], ALDOB=tt.loc[sample, "ALDOB"],
                             pt=tumor.loc[sample, "pt"], f_hat=tumor.loc[sample, "f_hat"], f_cons=tumor.loc[sample, "f_cons"]))
        for sample in nt.index[nt.CA9 >= 20]:
            rows.append(dict(cohort=cohort, sample=sample, label="adjacent normal", flag="CA9 at least 20 TPM", CA9=nt.loc[sample, "CA9"], NDUFA4L2=nt.loc[sample, "NDUFA4L2"], UMOD=nt.loc[sample, "UMOD"], ALDOB=nt.loc[sample, "ALDOB"]))
    table = pd.DataFrame(rows)
    table.to_csv(out / "sample_flags.csv", index=False)
    return table


def manifest():
    out = outdir("d23_run_manifest")
    text = (REPO / "run_all.py").read_text()
    steps = re.findall(r'\("(\w+)",\s+\[PY, str\((?:ANALYSIS|BENCH) / "(\w+\.py)"\)', text)
    in_runner = {script: step for step, script in steps}
    rows = []
    for path in sorted((REPO / "ccrcc_analysis").glob("*.py")) + sorted((REPO / "hne_pipeline").glob("*.py")) + [REPO / "methodology_benchmark/benchmark.py"]:
        source = path.read_text()
        writes_artifacts = bool(re.search(r"(ART|OUT) ?/ ?['\"]", source))
        has_argument = "--output-dir" in source or "--output" in source or "--run-dir" in source
        rows.append(dict(script=str(path.relative_to(REPO)), run_all_step=in_runner.get(path.name, ""), writes_to_artifacts=writes_artifacts, output_argument=has_argument,
                         note="legacy; kept because survival_table.csv feeds survival_full" if path.name == "survival_analysis.py" else ""))
    for path in sorted((REPO / "ccrcc_analysis/remediation").glob("*.py")):
        rows.append(dict(script=str(path.relative_to(REPO)), run_all_step="", writes_to_artifacts=False, output_argument=True, note="writes to results/remediation_2026-11-05/"))
    table = pd.DataFrame(rows)
    table.to_csv(out / "run_manifest.csv", index=False)
    sequence = """# Remediation run order, from the repository root, with .venv/bin/python
ccrcc_analysis/remediation/d01_leave_self_out.py
ccrcc_analysis/remediation/d02_sc_tables.py
ccrcc_analysis/remediation/d02a_select_nephron_genes.py
ccrcc_analysis/remediation/d02a_validate_index.py
ccrcc_analysis/remediation/d02a_conditional.py
ccrcc_analysis/remediation/d02c_scrna_pt.py
ccrcc_analysis/remediation/d02b_fetch_gdc.py results/remediation_2026-11-05/d02b_gdc_slides_raw   # -I; needs a new directory
ccrcc_analysis/remediation/d02b_slide_records.py results/remediation_2026-11-05/d02b_gdc_slides_raw/gdc_cases_response.json   # -I
ccrcc_analysis/remediation/d02e_nnls.py
-m hne_pipeline.automated_renal_audit --checkpoint data/external/renal_texture_models/resnet18_tissue_classification.pth --output results/remediation_2026-11-05/d02f_ctm_audit/run --device cpu --batch-size 32
ccrcc_analysis/remediation/d02f_ctm_summary.py
ccrcc_analysis/remediation/d02_decision.py
ccrcc_analysis/remediation/d04_h2_nested.py
ccrcc_analysis/remediation/d04_site_cluster_dc.py
ccrcc_analysis/remediation/d10_unconditional_h2.py --workers 3
ccrcc_analysis/remediation/d02_index_sensitivity.py
ccrcc_analysis/remediation/d02_flag_summary.py
ccrcc_analysis/remediation/d07_cptac.py
ccrcc_analysis/module_axes.py --output-dir results/remediation_2026-11-05/d15_module_axes
ccrcc_analysis/cptac_external.py --output-dir results/remediation_2026-11-05/d30_rerun/cptac_external
ccrcc_analysis/therapeutic_axes.py --output-dir results/remediation_2026-11-05/d30_rerun/therapeutic_axes
ccrcc_analysis/published_signature_alignment.py --output-dir results/remediation_2026-11-05/d30_rerun/published_alignment
ccrcc_analysis/pt_state_classifier.py --output-dir results/remediation_2026-11-05/d17_regenerated/pt_state
ccrcc_analysis/classifier_states.py tcga results/remediation_2026-11-05/d17_regenerated/classifier_states
ccrcc_analysis/classifier_states.py cptac results/remediation_2026-11-05/d17_regenerated/classifier_states
ccrcc_analysis/scrna_patient_level.py --output-dir results/remediation_2026-11-05/d01_scrna_reference/rerun_patched_code
ccrcc_analysis/scrna_panel_split.py --output-dir results/remediation_2026-11-05/d01_scrna_reference/rerun_patched_code
ccrcc_analysis/remediation/d09_d11_ridge.py --workers 4
ccrcc_analysis/remediation/mil_refits.py --threads 4
ccrcc_analysis/remediation/mil_summary.py
ccrcc_analysis/remediation/d12_coupling.py
ccrcc_analysis/remediation/d14_pt_definitions.py
ccrcc_analysis/remediation/d14_random_sets.py
ccrcc_analysis/remediation/d18_buttner.py
ccrcc_analysis/remediation/d19_d20_d16.py
ccrcc_analysis/remediation/d08_network.py
ccrcc_analysis/remediation/misc_verification.py
ccrcc_analysis/remediation/d23_manifest.py
ccrcc_analysis/remediation/d22_mutation_checks.py
ccrcc_analysis/analyze_contrast.py {grade,stage,concordant,tumor_normal} --output-dir results/remediation_2026-11-05/d08_network/contrasts_rerun_head
ccrcc_analysis/remediation/write_rerun_readmes.py
ccrcc_analysis/remediation/build_claims.py
ccrcc_analysis/remediation/check_report_numbers.py research_review/09_statistical_remediation.tex
"""
    (out / "remediation_run_order.txt").write_text(sequence)
    write_readme(out, ".venv/bin/python ccrcc_analysis/remediation/d23_manifest.py", "none", [REPO / "run_all.py"],
                 purpose="Which scripts run_all.py covers, which write to artifacts by default, and the order of the remediation scripts.")
    return table


if __name__ == "__main__":
    f = flags()
    pd.set_option("display.width", 200)
    print(f.groupby(["cohort", "label"]).size())
    print(f[f.label != "tumor"].round(2).to_string())
    print(f[f["sample"].str.contains("5591")].round(2).to_string())
    m = manifest()
    print(m[(m.run_all_step == "")].script.str.contains("ccrcc_analysis/[a-z_]+.py").sum(), "ccrcc scripts outside runner")
    print(len(m))
