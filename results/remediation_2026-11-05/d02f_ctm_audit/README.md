# d02f_ctm_audit

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `.venv/bin/python -m hne_pipeline.automated_renal_audit --checkpoint data/external/renal_texture_models/resnet18_tissue_classification.pth --output results/remediation_2026-11-05/d02f_ctm_audit/run --device cpu --batch-size 32`
Seed: none
Python: 3.12.14

Purpose: First application of the CTM texture model to real slides in this repository. Exploratory, 7 of the 25 packet slides have local pixels. Reviewer annotations were not touched.

## Input SHA-256

- `data/external/renal_texture_models/resnet18_tissue_classification.pth`: 9ceb694d4b053300ff6137925f5b61228524ac14d6b4a00151152f43b09d4b24
- `results/remediation_2026-11-05/d02f_ctm_audit/run/slide_summary.csv`: 12b18f927b1a377742ebbf8e3d9d30ccda4c975871fb39e6da335da946e16a04

## Notes

Model trained on TCGA-KIRC (released source covers 499 of 510 project patients), so this is not independent. 'Normal' means normal renal texture and does not isolate proximal tubule.
