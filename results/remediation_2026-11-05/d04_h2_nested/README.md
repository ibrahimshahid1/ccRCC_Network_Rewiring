# d04_h2_nested

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d04_h2_nested.py`
Seed: 20261105
Python: 3.12.14

Purpose: H2 with RNA PT in the model, image grade and purity predictors from the same site folds, delta C primary, competing baselines on identical patients.

## Input SHA-256

- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/oof_abmil.csv`: 0e16abae653676bd72f34507284b693057e576015c9ca8ab9e8d86b7f85fcbe4
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/oof_ridge.csv`: 1eba32eae760b70898291e9777ed20a73e819e90ece62fec49f19f7808c860d8
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/cv_assignments.csv`: 84608488ad42d03e4330eda4ee0489df31e50d2c92d741089f72f04d390e1f06
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/input_audit/mean_embeddings.npz`: 8fe981a397a764b2e5ec7d106a86b422d2e489e53593a46f358b01a1ba06f75a
- `results/remediation_2026-11-05/d02b_slide_records/patient_slide_table.csv`: 53ae31f7f49dc9292727ca9ce9446cf5fa9c638198f1414671a199d365687e1c

## Notes

All intervals are conditional on fixed OOF scores unless the MIL seed refit table says otherwise. The MIL image purity score is the saved auxiliary head (img_purity); grade and stage image scores are ridge on mean embeddings.

Also: d04_site_cluster_dc.py (delta C with whole sites out of bag) and d10_unconditional_h2.py (ridge refit inside each site bootstrap).
