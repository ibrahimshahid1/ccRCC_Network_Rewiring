# d09_d11_mil_refits

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `.venv/bin/python ccrcc_analysis/remediation/mil_refits.py --threads 4; .venv/bin/python ccrcc_analysis/remediation/mil_summary.py`
Seed: C.SEED + k + 1000*replicate; see script
Python: 3.12.14

Purpose: MIL refits with the executed training source (SHA-256 d9120f0b7cf1e3ee28848c421741d8fea5e624d7c63a6fb5595b35201a0f0276), not HEAD's train_mil.py.

## Input SHA-256

- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/provenance/executed_train_mil.py`: d9120f0b7cf1e3ee28848c421741d8fea5e624d7c63a6fb5595b35201a0f0276
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/cv_assignments.csv`: 84608488ad42d03e4330eda4ee0489df31e50d2c92d741089f72f04d390e1f06
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/fold_predictions_abmil.csv`: d8b25584022dff7e866d2e23e2cce93ec5aa302685d89cfb7895a376ce6d8bfa
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/oof_abmil.csv`: 0e16abae653676bd72f34507284b693057e576015c9ca8ab9e8d86b7f85fcbe4

## Notes

Fit-level CSVs in fits/ act as checkpoints. repro_check.json compares one refit with the saved predictions. CPU only, 4 threads. Model checkpoints were not saved.
