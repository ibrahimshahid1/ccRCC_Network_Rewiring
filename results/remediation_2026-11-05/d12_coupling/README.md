# d12_coupling

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d12_coupling.py`
Seed: 20261105
Python: 3.12.14

Purpose: Coupling of independently trained image predictors with negative-control pairs. Spec: SPEC_2026-11-05_D12.md.

## Input SHA-256

- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/input_audit/mean_embeddings.npz`: 8fe981a397a764b2e5ec7d106a86b422d2e489e53593a46f358b01a1ba06f75a
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/cv_assignments.csv`: 84608488ad42d03e4330eda4ee0489df31e50d2c92d741089f72f04d390e1f06
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/oof_abmil-multi.csv`: ba67cf68063ef3601f2bea88dbb087ea4b1053a0c5709d4e7134e5a9e22c91fb
- `results/hne_pt_morphology/pt_morphology_labels.csv`: c4d705b7295fa1704f6fcdea12a7b2ee3debc0d5fe433dff200c034dd3f4bc15

## Notes

MIL heads: executed training source, single output, 10 fits, from d09_d11_mil_refits/fits.
