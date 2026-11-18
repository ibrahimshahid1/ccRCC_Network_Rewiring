"""READMEs for the output directories written by patched repository scripts."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, CPTAC, OUT_ROOT, REPO, write_readme  # noqa: E402

CACHE = ART / "tcga_module_expr.csv"
write_readme(OUT_ROOT / "d15_module_axes", ".venv/bin/python ccrcc_analysis/module_axes.py --output-dir results/remediation_2026-11-05/d15_module_axes", "none (deterministic)", [CACHE, ART / "survival_table.csv", REPO / "ccrcc_analysis/module_axes.py"],
             purpose="D15 fix: no algebraic mirror between immune and stromal; amplitude excludes the tested axis's genes. Original columns kept beside corrected ones.")
write_readme(OUT_ROOT / "d30_rerun", ".venv/bin/python ccrcc_analysis/{cptac_external,therapeutic_axes,published_signature_alignment}.py --output-dir results/remediation_2026-11-05/d30_rerun/<name>", "none (deterministic)",
             [CPTAC / "transcriptomics.csv", CPTAC / "proteomics.csv", CPTAC / "clinical.csv", REPO / "ccrcc_analysis/cptac_io.py"],
             purpose="D30 fix: CPTAC RNA on log2(TPM+1), matching the TCGA definition. Reruns of the three scripts that read CPTAC RNA through cptac_io.load_omic.")
write_readme(OUT_ROOT / "d17_regenerated", ".venv/bin/python ccrcc_analysis/pt_state_classifier.py --output-dir .../pt_state; ccrcc_analysis/classifier_states.py tcga .../classifier_states; ccrcc_analysis/classifier_states.py cptac .../classifier_states", "classifier_states uses numpy seed 0",
             [CACHE, ART / "survival_table.csv", CPTAC / "transcriptomics.csv"], purpose="D17: stale artifacts regenerated at the patched code in a new directory. The originals in artifacts/ are unchanged.")
write_readme(OUT_ROOT / "d02b_gdc_slides_raw", ".venv/bin/python -I ccrcc_analysis/remediation/d02b_fetch_gdc.py results/remediation_2026-11-05/d02b_gdc_slides_raw", "none",
             [OUT_ROOT / "d02b_gdc_slides_raw" / "gdc_cases_response.json", OUT_ROOT / "d02b_gdc_slides_raw" / "gdc_query_receipt.json"],
             purpose="Public GDC metadata for TCGA-KIRC slide records. POST https://api.gdc.cancer.gov/cases, 1,757,217 bytes. No credential or email sent. Body and SHA-256 are in the receipt.")

for directory, extra in ((OUT_ROOT / "d04_h2_nested", "Also: d04_site_cluster_dc.py (delta C with whole sites out of bag) and d10_unconditional_h2.py (ridge refit inside each site bootstrap)."),
                         (OUT_ROOT / "d02_verdict", "Also: d04_site_cluster_dc.py (index_vs_absolute.csv) and d02_index_sensitivity.py (post hoc index without intercalated-cell genes and UMOD alone)."),
                         (OUT_ROOT / "d08_network", "Also: contrasts_rerun_head/ holds analyze_contrast.py rerun at HEAD with --output-dir; calls match the saved CSVs exactly.")):
    path = directory / "README.md"
    text = path.read_text()
    if extra not in text:
        path.write_text(text + "\n" + extra + "\n")
