# hne_pipeline — ccRCC H&E morphology study

Predict the frozen RNA PT-differentiation continuum (+ myeloid / EMT / FAO) from TCGA-KIRC
diagnostic H&E via frozen pathology-foundation-model embeddings + attention-MIL, then test:

- **H1** morphology recovers the continuous PT axis (sanity),
- **H2** image-PT is prognostic **beyond age + sex + ISUP grade + stage** (the primary, novel test),
- **H3** image-space reproduces the RNA coupling (PT↔FAO) and the image-vs-RNA disagreement is structured.

Design + hypotheses + failure modes: `../results/hne_pt_morphology/STUDY_PLAN.md`.
Labels are already frozen: `../results/hne_pt_morphology/pt_morphology_labels.csv` (533 patients).

## Run order
```
python hne_pipeline/01_gdc_manifest.py       # GDC -> diagnostic-slide manifest joined to labels
gdc-client download -m ../results/hne_pt_morphology/gdc_download_manifest.txt -d data/wsi
python hne_pipeline/02_tile_slides.py        # tissue tiles @ ~20x, saves coords + QC thumbnails
python hne_pipeline/03_extract_embeddings.py # UNI/CONCH tile embeddings -> one bag per patient
python hne_pipeline/train_mil.py             # ABMIL, patient-level repeated CV -> oof_predictions.csv
python hne_pipeline/evaluate.py              # H1 / H2 / H3 -> model_runs/results_report.md
```

## Environment
```
pip install -r hne_pipeline/requirements.txt
# system: libopenslide  (apt-get install openslide-tools  |  brew install openslide)
# gated foundation models — request access then log in:
#   https://huggingface.co/MahmoodLab/UNI   (default; timm ViT-L, 1024-d)
#   https://huggingface.co/MahmoodLab/CONCH (set ENCODER='conch' in config.py, 512-d)
huggingface-cli login
```

## Hardware / where things run
- **Stages 01 (metadata) + 04 + 05 (CPU):** run anywhere. 04 is a tiny head — CPU-trainable, GPU faster.
- **Stages 02 + 03 (heavy):** need a **GPU** and ~**1 TB scratch** for ~500 `.svs` (or download → tile → embed → delete per slide). Stage 03 reads tiles on the fly from the SVS (coords only stored), so tile images are never written to disk.

## Verified in-sandbox (GPU-free)
`python hne_pipeline/tests/smoke_test.py` checks, on synthetic data:
1. patient-level CV has **no patient in train & test** (incl. multi-slide patients),
2. H1 Spearman, H2 beat-grade Cox + **bootstrap OOB ΔC-index** + PH test, H3 coupling all run and behave,
3. gated-attention pooling math (weights sum to 1, correct shapes).

The WSI/GPU stages (02/03) are standard OpenSlide + HuggingFace code and run on your machine.

## Key config knobs (`config.py`)
`ENCODER` (uni|conch), `TILE_PX`/`TARGET_MPP`, `MAX_TILES`, MIL `HIDDEN`/`LR`/`EPOCHS`,
`N_FOLDS`/`N_REPEATS`/`SEED`, `SURV_COVARIATES`, `ORTHOGONALIZE_TO_GRADE` (optional H2-residual head).

## Outputs
- `results/hne_pt_morphology/gdc_slide_manifest.csv`
- `data/embeddings/<patient>.h5` (tile-embedding bags)
- `results/hne_pt_morphology/model_runs/oof_predictions.csv`
- `results/hne_pt_morphology/model_runs/results_report.md` (H1/H2/H3 verdict)
