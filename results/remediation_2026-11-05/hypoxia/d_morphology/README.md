# d_morphology

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3c_morphology.py`
Seed: 20261105
Python: 3.12.14

Purpose: Part D of SPEC_2026-11-05_S3.md: ridge recovery of the score residualized on RNA PT inside each training fold, with permutation, matched random and shuffled-label controls.

## Input SHA-256

- `results/remediation_2026-11-05/hypoxia/SPEC_2026-11-05_S3.md`: 4f318f0f25d9ecc56e9c0d2320ff0b70faac2d9ea6326eec99a88d2b1c72ee73
- `results/remediation_2026-11-05/hypoxia/gene_sets.json`: 9cb496fe0f97b91b10523e67b20fe2b35e84755ee36098a0f625eba25b7ce4a0
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/input_audit/mean_embeddings.npz`: 8fe981a397a764b2e5ec7d106a86b422d2e489e53593a46f358b01a1ba06f75a
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/cv_assignments.csv`: 84608488ad42d03e4330eda4ee0489df31e50d2c92d741089f72f04d390e1f06
- `ccrcc_analysis/artifacts/survival_full_table.csv`: a31106d49cfc6c3ecbb8799ea8c24cbd8578c95d6edb150f6a62a831d7e186f2

## Notes

Whole-pipeline controls refit alpha for every target. z-scores use all 510 image patients; stage 1 D25 measured a fold-safe label difference of 0.0002 in rho. MIL was not refit.
