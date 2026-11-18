# d08_network

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d08_network.py`
Seed: 20261105
Python: 3.12.14

Purpose: Benchmark at HEAD, contrast recount, recurrence-list immune enrichment, grade split-half stability. Spec: SPEC_2026-11-05_D08.md.

## Input SHA-256

- `ccrcc_analysis/artifacts/results_grade.csv`: daab1c41af23834ea41bd7cc6218a7f83ce0301e2444fa7bbb4b7ef455ddeabe
- `ccrcc_analysis/artifacts/results_stage.csv`: 2102946cc433d827784dfa054dea92cc213378074f6cffaa372126b24febb3c0
- `ccrcc_analysis/artifacts/results_concordant.csv`: 97706bcf55f739c8894be7e9fd95aeb3f42bc8ab3d12e156fcb5bc988cf4fddc
- `ccrcc_analysis/artifacts/results_tumor_normal.csv`: 7e9fb0147ba53f6876a115107bd9572ec1dc285093cdcfa47dcc18abc94ea430
- `ccrcc_analysis/artifacts/silent_shifters_aggressiveness.csv`: 7a887f084df245a7fd82550c2940ae3a5a9e64b0919033a5aa754f4f698aade8
- `ccrcc_analysis/artifacts/panel.npz`: 049b3b5ccccd4e44ed0450dd6af54f846df5cf0ec29df05bc409aaae45492e07
- `results/remediation_2026-11-05/d02_scrna_tables/pseudobulk_cp10k.npz`: 399d44dafff240b3f74e569558adc823deeaf330300a65f4a057ce52da33a3aa
- `results/remediation_2026-11-05/d02_scrna_tables/pseudobulk_meta.csv`: c06dd5094dd2a8bdb77116e9d7ee40a962959aa91a30d67ba025b1c0282c7aa8

Also: contrasts_rerun_head/ holds analyze_contrast.py rerun at HEAD with --output-dir; calls match the saved CSVs exactly.
