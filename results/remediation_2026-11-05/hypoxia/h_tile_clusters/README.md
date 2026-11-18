# h_tile_clusters

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3h_tile_clusters.py`
Seed: 20261105
Python: 3.12.14

Purpose: Secondary analysis of Part D: fold-safe tile-cluster shares. In no label.

## Input SHA-256

- `results/remediation_2026-11-05/hypoxia/SPEC_2026-11-05_S3.md`: 4f318f0f25d9ecc56e9c0d2320ff0b70faac2d9ea6326eec99a88d2b1c72ee73
- `results/remediation_2026-11-05/hypoxia/gene_sets.json`: 9cb496fe0f97b91b10523e67b20fe2b35e84755ee36098a0f625eba25b7ce4a0
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/cv_assignments.csv`: 84608488ad42d03e4330eda4ee0489df31e50d2c92d741089f72f04d390e1f06

## Notes

Centers fit on training slides of repeat 0 only. Clusters have no assigned histological meaning. The check that train and test share no patient or site is in the code.
