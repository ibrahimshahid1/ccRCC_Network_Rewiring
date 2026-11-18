# d02e_nnls

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `.venv/bin/python ccrcc_analysis/remediation/d02e_nnls.py`
Seed: none (deterministic)
Python: 3.12.14

Purpose: NNLS with marker genes from GSE159115, excluding the 11 PT genes. Held-out-donor pseudobulk validation and bulk gates.

## Input SHA-256

- `results/remediation_2026-11-05/d02_scrna_tables/pseudobulk_cp10k.npz`: 399d44dafff240b3f74e569558adc823deeaf330300a65f4a057ce52da33a3aa
- `results/remediation_2026-11-05/d02_scrna_tables/pseudobulk_meta.csv`: c06dd5094dd2a8bdb77116e9d7ee40a962959aa91a30d67ba025b1c0282c7aa8

## Notes

Platform note: the reference is 10x 3-prime CP10K; TCGA and CPTAC are length-normalized short-read TPM. No per-gene platform correction was fit.
