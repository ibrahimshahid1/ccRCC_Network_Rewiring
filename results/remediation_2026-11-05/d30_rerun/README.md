# d30_rerun

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `.venv/bin/python ccrcc_analysis/{cptac_external,therapeutic_axes,published_signature_alignment}.py --output-dir results/remediation_2026-11-05/d30_rerun/<name>`
Seed: none (deterministic)
Python: 3.12.14

Purpose: D30 fix: CPTAC RNA on log2(TPM+1), matching the TCGA definition. Reruns of the three scripts that read CPTAC RNA through cptac_io.load_omic.

## Input SHA-256

- `ccrcc_data/cptac_ccrcc/transcriptomics.csv`: aa4ddbb08a40ef695027be2c75bd4af33566faabfd62c055f5abfa97d2365370
- `ccrcc_data/cptac_ccrcc/proteomics.csv`: 4c28d674c072126bdfe86ee76aa66adadd080ad0b07bd470655d54b25c2f4e55
- `ccrcc_data/cptac_ccrcc/clinical.csv`: 461396070aba05f6996e376510e5148103ef142a3a1fb37f4cc0b45c99819b8f
- `ccrcc_analysis/cptac_io.py`: 71355c44023009feec211e30b802b1a543070fa52cc570aaec761364e10a15a5
