# s2a_third_cohort

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2a_third_cohort.py`
Seed: 20261105
Python: 3.12.14

Purpose: Third-cohort replication of the PT survival association. Spec: SPEC_2026-11-05_S2A.md.

## Input SHA-256

- `data/external/emtab1980_2026-11-05/ccRCC_exp_log_quantile_normalized.txt`: fc55279b2f8210e42c88fe1a857ae79b0b3605fb69c222f9d721f5765eae1f2c
- `data/external/a_mexp_2183_comments_2026-11-05/A-MEXP-2183_comments.txt`: 53ebeec0067aa1bae87e7b4885b274ee560fb9014a5d0ac2224ed2df50e59ad5
- `data/external/a_mexp_2183_2026-11-05/A-MEXP-2183.adf.txt`: d1e490431494ea07ab14c1849b61212a862bb2f73b2575114c219be28b23788f
- `data/external/ccrcc_utokyo_2013_cbioportal_2026-11-05/clinical_patient.json`: 989ec11a931be70d3529487a49fac9d2ae90385be569b0bd0c625767c4d1cb91
- `data/external/ccrcc_utokyo_2013_cbioportal_2026-11-05/clinical_sample.json`: 3ff58da59b5901d2f11db13adbfeebe1b0836ea286c2bd252b0b8164df980c87
- `data/external/sato2013_supp1_2026-11-05/sato2013_supplementary_table1.xlsx`: 95e2acd59821b08fab854e6f0d13f9f6f7b844b84b05cd31a8a465e391e677b5
- `results/remediation_2026-11-05/d14_pt_definitions/raw_enrichr/PanglaoDB_Augmented_2021.txt`: aa104e6a0c2b826fc93d8478ab8af7625dcbd5f10f87bed28a9c0a1f992632fe
- `ccrcc_analysis/artifacts/survival_full_table.csv`: a31106d49cfc6c3ecbb8799ea8c24cbd8578c95d6edb150f6a62a831d7e186f2
- `ccrcc_data/cptac_ccrcc/clinical.csv`: 461396070aba05f6996e376510e5148103ef142a3a1fb37f4cc0b45c99819b8f
- `results/remediation_2026-11-05/s2a_third_cohort/SPEC_2026-11-05_S2A.md`: 2efacb550398fc98b0b7ecb0642ee6a64646820f090ab11c14217e20c7d6355b

## Notes

Receipts with URL, SHA-256, byte count and date are RECEIPT.csv in each data/external directory. Rows in the expression file: 43118 after control removal.
