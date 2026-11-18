# d07_cptac

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `.venv/bin/python ccrcc_analysis/remediation/d07_cptac.py`
Seed: 20261105
Python: 3.12.14

Purpose: D07 penalized Cox for sparse events and D30 RNA scale. Estimates and intervals are the result.

## Input SHA-256

- `ccrcc_data/cptac_ccrcc/transcriptomics.csv`: aa4ddbb08a40ef695027be2c75bd4af33566faabfd62c055f5abfa97d2365370
- `ccrcc_data/cptac_ccrcc/proteomics.csv`: 4c28d674c072126bdfe86ee76aa66adadd080ad0b07bd470655d54b25c2f4e55
- `ccrcc_data/cptac_ccrcc/clinical.csv`: 461396070aba05f6996e376510e5148103ef142a3a1fb37f4cc0b45c99819b8f
- `results/remediation_2026-11-05/d02a_nephron_index/tumor_table_CPTAC.csv`: c490a7e8373c7353a789a12a926ce39834a3138004bcfbc2076ce6596922cc47

## Notes

The CPTAC transcriptomics file is linear (per-sample totals near 5e5); the repository z-scores it unlogged. TCGA scores are built from log2(TPM+1).
