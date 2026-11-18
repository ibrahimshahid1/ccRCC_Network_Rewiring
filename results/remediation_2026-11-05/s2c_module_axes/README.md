# s2c_module_axes

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2c_module_axes.py`
Seed: 20261105
Python: 3.12.14

Purpose: PT with module axes, intervals and multiplicity by family. Spec: SPEC_2026-11-05_S2C.md.

## Input SHA-256

- `ccrcc_analysis/artifacts/survival_full_table.csv`: a31106d49cfc6c3ecbb8799ea8c24cbd8578c95d6edb150f6a62a831d7e186f2
- `ccrcc_data/cptac_ccrcc/clinical.csv`: 461396070aba05f6996e376510e5148103ef142a3a1fb37f4cc0b45c99819b8f
- `ccrcc_data/cptac_ccrcc/transcriptomics.csv`: aa4ddbb08a40ef695027be2c75bd4af33566faabfd62c055f5abfa97d2365370
- `ccrcc_data/tcga_kirc/TCGA-KIRC.star_tpm.tsv.gz`: 70ab9bb0faa27cc76003626546c2f87658606a240781f591552d88176de3c3b9
- `results/remediation_2026-11-05/s2c_module_axes/SPEC_2026-11-05_S2C.md`: a11d094f6ea9a4da343e1c728dc7971e36ca561910b4f978f8f29edf91cbd9cf

## Notes

CPTAC purity was not available: cell.com 403; PMC instance files returned a 1817-byte HTML page to a script; Europe PMC supplementaryFiles returned a 190-byte zip with an empty file (data/external/clark2019_supp_2026-11-05/RECEIPT.csv).
