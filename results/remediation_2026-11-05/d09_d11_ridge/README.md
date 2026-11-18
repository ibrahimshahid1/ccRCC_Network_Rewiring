# d09_d11_ridge

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=1 .venv/bin/python ccrcc_analysis/remediation/d09_d11_ridge.py --workers 4`
Seed: 20261105
Python: 3.12.14

Purpose: Permutation null through the whole ridge pipeline including inner alpha selection, leave-one-site-out, repeated site splits, site bootstrap with refit.

## Input SHA-256

- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/input_audit/mean_embeddings.npz`: 8fe981a397a764b2e5ec7d106a86b422d2e489e53593a46f358b01a1ba06f75a
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/cv_assignments.csv`: 84608488ad42d03e4330eda4ee0489df31e50d2c92d741089f72f04d390e1f06
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/oof_ridge.csv`: 1eba32eae760b70898291e9777ed20a73e819e90ece62fec49f19f7808c860d8

## Notes

Exact dual solver instead of the saved run's lsqr; equivalence with the saved OOF is recorded in ridge_summary.json.
