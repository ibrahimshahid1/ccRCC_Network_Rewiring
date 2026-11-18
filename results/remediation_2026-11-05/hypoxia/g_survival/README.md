# g_survival

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=1 .venv/bin/python -I ccrcc_analysis/remediation/s3e_survival.py --workers 4`
Seed: 20261105
Python: 3.12.14

Purpose: Part G of SPEC_2026-11-05_S3.md. Stage stratified Cox with PT, score and PT x score. Reading rule only.

## Input SHA-256

- `results/remediation_2026-11-05/hypoxia/SPEC_2026-11-05_S3.md`: 4f318f0f25d9ecc56e9c0d2320ff0b70faac2d9ea6326eec99a88d2b1c72ee73
- `results/remediation_2026-11-05/hypoxia/gene_sets.json`: 9cb496fe0f97b91b10523e67b20fe2b35e84755ee36098a0f625eba25b7ce4a0
- `ccrcc_analysis/artifacts/survival_full_table.csv`: a31106d49cfc6c3ecbb8799ea8c24cbd8578c95d6edb150f6a62a831d7e186f2
- `ccrcc_analysis/artifacts/samples.csv`: 71df92896995971efe900a8389060291f638b57691ecad5e1e60adbf6cfdaa90
- `results/remediation_2026-11-05/s2a_third_cohort/emtab1980_patient_table.csv`: 7784013df5ea6845c0d9450ed93caaa0c342bcdfddad51f57b4ee6a77b1e98e3

## Notes

Firth runs with stage as a covariate, because firth_cox.py has no strata. Random reference uses the first sets drawn for the immune limb in c_immune/.
