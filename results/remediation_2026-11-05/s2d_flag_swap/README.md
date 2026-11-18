# s2d_flag_swap

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2d_flag_swap.py`
Seed: 20261105
Python: 3.12.14

Purpose: Sensitivity of the main results to the phenotype flag and to the possible TCGA-CW-5591 swap. Spec: SPEC_2026-11-05_S2D.md.

## Input SHA-256

- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/oof_abmil.csv`: 0e16abae653676bd72f34507284b693057e576015c9ca8ab9e8d86b7f85fcbe4
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/cv_assignments.csv`: 84608488ad42d03e4330eda4ee0489df31e50d2c92d741089f72f04d390e1f06
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/input_audit/mean_embeddings.npz`: 8fe981a397a764b2e5ec7d106a86b422d2e489e53593a46f358b01a1ba06f75a
- `results/remediation_2026-11-05/d04_h2_nested/ridge_image_predictors_oof.csv`: 4f2ccdcd004ee63de0d733cebf482d7b7838316424034838e95c2a6799c4c6ef
- `results/remediation_2026-11-05/d09_d11_ridge/fast_ridge_oof.csv`: 8f744de4394e8364dad3050ef8e6e56a68b1c862f25bbebeede52479aedaa6da
- `ccrcc_analysis/artifacts/survival_full_table.csv`: a31106d49cfc6c3ecbb8799ea8c24cbd8578c95d6edb150f6a62a831d7e186f2
- `results/remediation_2026-11-05/d02a_nephron_index/tumor_table_TCGA.csv`: 86814429672c3444595b6bb6ea351f0ff1c5ecddcc97e23a98bffc09341157d6
- `results/remediation_2026-11-05/d02a_nephron_index/tumor_table_CPTAC.csv`: c490a7e8373c7353a789a12a926ce39834a3138004bcfbc2076ce6596922cc47
- `ccrcc_data/tcga_kirc/TCGA-KIRC.somaticmutation_wxs.tsv.gz`: 1601b654c216baeadbd92288d934306146702ded3062e50445c0f862787ae5e2
- `results/remediation_2026-11-05/s2d_flag_swap/SPEC_2026-11-05_S2D.md`: 299eccb3cddd7e14df1bb483c696ff23334ec93896a74f1ff9e62d0e56a16bd9

## Notes

MIL was not refit. Set A delta C uses the D04 seed and procedure and is compared with the D04 output in the report.
