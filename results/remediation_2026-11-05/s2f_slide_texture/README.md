# s2f_slide_texture

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=4 .venv/bin/python -I ccrcc_analysis/remediation/s2f_slide_texture.py --device mps --md5-first 9 --tta-first 9 --order-seed 20261105 --max-total 100 --max-hours 4 --max-slide-seconds 900; OMP_NUM_THREADS=4 .venv/bin/python -I ccrcc_analysis/remediation/s2f_slide_texture.py --device mps --local-only --tta-first 0; OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2f_analysis.py`
Seed: 20261105
Python: 3.12.14

Purpose: Renal texture classes of the embedded tiles. Incomplete: the external drive was lost after 9 slides. Descriptive only, no decision label.

## Input SHA-256

- `results/hne_pt_morphology/runs/raw_slides_2026-11-05/available_slide_plan.csv`: cca4bcfe87b41cadcb844cdc2e40f714d2be16c043c2e5bbe4e301feb2b734f7
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/oof_abmil.csv`: 0e16abae653676bd72f34507284b693057e576015c9ca8ab9e8d86b7f85fcbe4
- `results/remediation_2026-11-05/d09_d11_ridge/fast_ridge_oof.csv`: 8f744de4394e8364dad3050ef8e6e56a68b1c862f25bbebeede52479aedaa6da
- `results/remediation_2026-11-05/d02a_nephron_index/tumor_table_TCGA.csv`: 86814429672c3444595b6bb6ea351f0ff1c5ecddcc97e23a98bffc09341157d6
- `results/remediation_2026-11-05/d02b_slide_records/patient_slide_table.csv`: 53ae31f7f49dc9292727ca9ce9446cf5fa9c638198f1414671a199d365687e1c
- `data/external/renal_texture_models/resnet18_tissue_classification.pth`: 9ceb694d4b053300ff6137925f5b61228524ac14d6b4a00151152f43b09d4b24
- `results/remediation_2026-11-05/s2f_slide_texture/SPEC_2026-11-05_S2F.md`: 9562ebcdcee51727dce754135d4e702c94895a062ca517473b3acbd7282e8fa0
- `results/remediation_2026-11-05/s2f_slide_texture/AMENDMENT_2026-11-05_S2F_device.md`: 0f1fa3f3154ad71f9681b327c507b1a7df3050da713099ecce6c7facc540ea50
- `results/remediation_2026-11-05/s2f_slide_texture/AMENDMENT_2026-11-05_S2F_drive.md`: 2a8d5e22f40be8cfcbae9051dd8a3323ed7fe8625b5aee4c7809a73194413a77
- `results/remediation_2026-11-05/s2f_slide_texture/AMENDMENT_2026-11-05_S2F_volume_lost.md`: 646b89783f347132c2bb438e8afc4bc2e7f697b27419a4e6aec29300e7d8d24e

## Notes

CTM was trained on TCGA-KIRC tiles among others; normal means normal renal texture and does not isolate proximal tubule. The 188 rows with a missing-file error in slide_log.csv record the lost volume, not damaged slides.
