# p_post_hoc

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3p_post_hoc.py`
Seed: 20261105
Python: 3.12.14

Purpose: Post hoc P1 to P8 of AMENDMENT_2026-11-05_S3_post_hoc.md. Changes no label or verdict.

## Input SHA-256

- `results/remediation_2026-11-05/hypoxia/AMENDMENT_2026-11-05_S3_post_hoc.md`: 34b96d1d6cabdf7fb3813590b4be20422e901bf9bd88c136907afef56600280d
- `results/remediation_2026-11-05/hypoxia/SPEC_2026-11-05_S3.md`: 4f318f0f25d9ecc56e9c0d2320ff0b70faac2d9ea6326eec99a88d2b1c72ee73
- `results/remediation_2026-11-05/hypoxia/gene_sets.json`: 9cb496fe0f97b91b10523e67b20fe2b35e84755ee36098a0f625eba25b7ce4a0
- `data/external/enrichr_hallmark_2026-11-05/MSigDB_Hallmark_2020.txt`: 4275592957a1587652092bb398cf77216fde5b8daa2aedaa0e016f7d10bbdb81
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/input_audit/mean_embeddings.npz`: 8fe981a397a764b2e5ec7d106a86b422d2e489e53593a46f358b01a1ba06f75a
- `results/remediation_2026-11-05/d02_scrna_tables/pseudobulk_cp10k.npz`: 399d44dafff240b3f74e569558adc823deeaf330300a65f4a057ce52da33a3aa

## Second amendment

P9 and P10 were run by `OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3q_post_hoc2.py`, seed 20261105, under AMENDMENT_2_2026-11-05_S3_post_hoc.md (hash in amendment2_sha256.txt). Outputs: p9_pt_hr_given_G.csv, p9_pt_axes_given_G.csv, p10_flag_excluded_given_G.csv. Post hoc; changes no label or verdict. Not available: RNA plate for TCGA, because local barcodes stop at the 16-character sample field.
