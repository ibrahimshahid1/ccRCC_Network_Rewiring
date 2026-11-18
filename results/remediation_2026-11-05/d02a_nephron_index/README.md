# d02a_nephron_index

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `.venv/bin/python ccrcc_analysis/remediation/d02a_select_nephron_genes.py; d02a_validate_index.py; d02a_conditional.py`
Seed: 20261105
Python: 3.12.14

Purpose: Non-PT nephron index: selection on GSE159115 only, frozen list, validity gates, conditional analyses, linear mixing, bounds, post hoc amendment.

## Input SHA-256

- `results/remediation_2026-11-05/d02a_nephron_index/frozen_nephron_genes.json`: 3bd106cae29be42b9e1af2fb60429c378dfe924e24e02569e2abfa69a4a9aa3d
- `results/remediation_2026-11-05/d02a_nephron_index/SPEC_2026-11-05_D02.md`: ee816f9c463b5a3524678d40c077c762f340a99040217c7cb4e8be82943f43ed
- `results/remediation_2026-11-05/d02a_nephron_index/AMENDMENT_2026-11-05_D02.md`: 2a713ec8131d43fad6f22e08f8eedd47247d0dcdafd16f5b314db1bc3d12ba87
- `results/remediation_2026-11-05/d02_scrna_tables/pseudobulk_cp10k.npz`: 399d44dafff240b3f74e569558adc823deeaf330300a65f4a057ce52da33a3aa
- `ccrcc_analysis/artifacts/samples.csv`: 71df92896995971efe900a8389060291f638b57691ecad5e1e60adbf6cfdaa90
- `ccrcc_analysis/artifacts/survival_full_table.csv`: a31106d49cfc6c3ecbb8799ea8c24cbd8578c95d6edb150f6a62a831d7e186f2
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/oof_abmil.csv`: 0e16abae653676bd72f34507284b693057e576015c9ca8ab9e8d86b7f85fcbe4
- `results/hne_pt_morphology/pt_morphology_labels.csv`: c4d705b7295fa1704f6fcdea12a7b2ee3debc0d5fe433dff200c034dd3f4bc15
- `ccrcc_data/cptac_ccrcc/transcriptomics.csv`: aa4ddbb08a40ef695027be2c75bd4af33566faabfd62c055f5abfa97d2365370
- `ccrcc_data/cptac_ccrcc/clinical.csv`: 461396070aba05f6996e376510e5148103ef142a3a1fb37f4cc0b45c99819b8f

## Notes

Frozen list SHA-256 3bd106cae29be42b9e1af2fb60429c378dfe924e24e02569e2abfa69a4a9aa3d. SPEC written before any TCGA or CPTAC expression was read for this test; the amendment is post hoc and labelled so in the results (rows prefixed AMEND).
