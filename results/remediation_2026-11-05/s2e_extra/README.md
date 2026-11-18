# s2e_extra

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2e_extra.py`
Seed: 20261105
Python: 3.12.14

Purpose: Runnable triage items that can change a claim. Spec: SPEC_2026-11-05_S2E.md.

## Input SHA-256

- `ccrcc_data/cptac_ccrcc/proteomics.csv`: 4c28d674c072126bdfe86ee76aa66adadd080ad0b07bd470655d54b25c2f4e55
- `ccrcc_data/cptac_ccrcc/transcriptomics.csv`: aa4ddbb08a40ef695027be2c75bd4af33566faabfd62c055f5abfa97d2365370
- `ccrcc_data/cptac_ccrcc/clinical.csv`: 461396070aba05f6996e376510e5148103ef142a3a1fb37f4cc0b45c99819b8f
- `ccrcc_analysis/artifacts/survival_full_table.csv`: a31106d49cfc6c3ecbb8799ea8c24cbd8578c95d6edb150f6a62a831d7e186f2
- `ccrcc_analysis/artifacts/samples.csv`: 71df92896995971efe900a8389060291f638b57691ecad5e1e60adbf6cfdaa90
- `data/external/tcga_cdr_2026-11-05/TCGA-CDR-SupplementalTableS1.xlsx`: ea594c0fbb6731477c7ac511fab449ca9c38b0d42d269591ed9f5c4090e75a5a
- `ccrcc_data/scrna/GSE159115/GSE159115_ccRCC_anno.csv.gz`: 98a60cc1be5631f34532af00c3392d7c6bf56f25a9b8819c908c84b960b4c765
- `results/remediation_2026-11-05/s2a_third_cohort/emtab1980_patient_table.csv`: 7784013df5ea6845c0d9450ed93caaa0c342bcdfddad51f57b4ee6a77b1e98e3
- `results/remediation_2026-11-05/s2e_extra/SPEC_2026-11-05_S2E.md`: e51e4d42e0a0ab2220005427f828563092ae9fecd71f8e49afb767176390f568

## Notes

CDR source: https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81 with receipt in data/external/tcga_cdr_2026-11-05/RECEIPT.csv.
