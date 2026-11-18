# ccRCC H&E pipeline

The imported XPS run is preserved at `data/imports/ccrcc_outputs_2026-11-04/`.
Its source files are historical snapshots, not active replacements for this directory.
`data/embeddings` and `data/tiles` are local links to the imported data. Large data,
checkpoints and imports are ignored by Git. The original ZIP remains in Downloads.

The completed analysis is in `results/hne_pt_morphology/runs/xps_2026-11-04_v1/`.
Read its `CONTINUATION_REPORT.md`, `results_report.md`, and `analysis_spec.json` together.
This is a dated retrospective continuation, not a signed preregistration amendment.
The frozen original study plan remains unchanged.

## Current scientific contract

- Primary RNA endpoint: immutable v1 `pt_identity_no_fbp1`; SHA-256 is checked before fitting.
- Existing cohort: 510 deterministic selected DX slides, one per patient. This is not an
  all-eligible-slide cohort. Multiple slides per patient are rejected instead of silently skipped.
- Actual encoder: `owkin/phikon-v2`, 1,024 features. Original bags lack the encoder commit,
  weights hash, runtime record and full tile QC. Their provenance cannot be reconstructed
  from the feature values. Phikon-v2 used TCGA/CPTAC in self-supervised pretraining, so
  these results are internal downstream validation, not proof of external generalization.
- Original, unpooled TSS codes define whole-site outer and inner folds. TSS is a submitting
  site proxy, not a scanner identifier. Five folds × five repeats are saved and shared by all models.
- H1 requires the lower 95% whole-site bootstrap interval for primary PT Spearman to exceed
  zero. Intervals condition on saved OOF predictions; they do not refit the entire model.
- Primary H2 additionally requires validated purity of the exact selected diagnostic slide.
  Without it, available ABSOLUTE/CPE/Aran H&E models are exploratory. OOB delta C is
  descriptive; its Cox-layer bootstrap does not refit the imaging head.
- TCGA clinical grade is Fuhrman G1/G2 versus G3/G4. The RNA immune/stromal average is
  `immune_stromal_infiltration_score`, not tumor purity or benign kidney fraction.
- CPE includes expression information. Aran's original `IHC` column is H&E, per the
  published corrigendum, and is not guaranteed to match the selected diagnostic slide.
- Nonconverged Cox fits and decreasing nested log likelihoods are rejected. The four-level
  grade sensitivity is unavailable in this cohort because G1 has no deaths.

## Reproduce analysis in a new run directory

Use Python 3.12. The hash lock records the tested analysis dependencies; GPU extraction
requires a separately tested environment and actual-slide smoke test.

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python --require-hashes -r hne_pipeline/requirements-analysis.lock
.venv/bin/python -m pytest -q hne_pipeline/tests/test_contracts.py
.venv/bin/python hne_pipeline/tests/smoke_test.py
.venv/bin/python hne_pipeline/prepare_run.py --run-dir results/hne_pt_morphology/runs/new_run
export CCRCC_COVARIATES_CSV=results/hne_pt_morphology/runs/new_run/analysis_covariates.csv
.venv/bin/python hne_pipeline/train_mil.py --model abmil --permute 0 --run-dir results/hne_pt_morphology/runs/new_run
.venv/bin/python hne_pipeline/train_mil.py --model abmil --run-dir results/hne_pt_morphology/runs/new_run
.venv/bin/python hne_pipeline/train_mil.py --model ridge --run-dir results/hne_pt_morphology/runs/new_run --mean-cache results/hne_pt_morphology/runs/new_run/input_audit/mean_embeddings.npz
```

Run the secondary six-head fit only after H1 passes, then evaluate:

```bash
.venv/bin/python hne_pipeline/train_mil.py --model abmil-multi --run-dir results/hne_pt_morphology/runs/new_run
.venv/bin/python hne_pipeline/evaluate.py --run-dir results/hne_pt_morphology/runs/new_run
.venv/bin/python ccrcc_analysis/purity_analysis.py --output results/hne_pt_morphology/runs/new_run/rna_analysis
.venv/bin/python hne_pipeline/render_run.py --run-dir results/hne_pt_morphology/runs/new_run
```

PowerShell uses `$env:CCRCC_COVARIATES_CSV = "..."` instead of `export`. Set
`CCRCC_EMB_DIR`/`CCRCC_TILES_DIR` to the snapshot's directories when local links are absent.
Completed prediction files are never overwritten. New endpoints, settings or cohorts need
new versioned run directories; looking at previous results is not prospective registration.

## Future extraction

Do not rerun extraction into the imported snapshot. Use fresh data/embedding/tile directories.
`01_gdc_manifest.py` preserves the selected cohort and emits enriched metadata plus a valid
five-column GDC client TSV under `inputs_v2/`. `download_gdc_slides.py --manifest <tsv>`
uses the official GDC data endpoint and persistent `.partial` files.

`embed_and_delete.py <persistent-spool>` verifies on-disk size/MD5, embeds, atomically commits
and reopens validated HDF5 bags, records SQLite states, and deletes a spool slide only after
its bag is committed. An embedding failure retains the slide and returns failure. Existing
bags must pass structural and manifest checks. Use `--require-cuda` for a CUDA-only run.
New extraction pins the Phikon-v2 commit and records weight/input/manifest hashes, device,
software versions, coordinates, slide offsets and QC counts. Tile QC uses unvalidated
heuristics for tissue, focus and ink: a successful software check is not pathology validation.

```bash
PYTHON=.venv/bin/python bash hne_pipeline/cloud/smoke_5_slides.sh /path/to/isolated-smoke-run
```

The smoke runner selects five patients into isolated paths, propagates failures and verifies
that the production manifest is unchanged. It does not provision a VM or upload data.
The old cloud entry point delegates to the same GDC spool implementation; the dead bucket
and separate UNI implementation have been removed. Cloud IAM/billing/upload verification
remain deployment work if cloud processing is resumed; they were not exercised here.

`verify_slides.py` is read-only by default and reports missing as well as corrupt files.
Deleting corrupt downloads requires its explicit `--delete-corrupt` flag.

## Mounted-drive continuation (November 5)

The subsequent exact-slide annotation workflow is documented in
[`ANNOTATION_METHODS.md`](../results/hne_pt_morphology/runs/raw_slides_2026-11-05/annotation_methodology/ANNOTATION_METHODS.md)
and its reviewer guide. It provides unlabelled probability-sampled fields, empty
GeoJSON templates, strict region-area ingestion and weighted nuclear-count tools.
No tumor/benign reference labels or slide purity measurements have been made.
The renal-model source audit records extensive TCGA exposure; computational maps
remain possible proposals until independently reviewed and evaluated.

Raw slides on `/Volumes/DATA/ccrcc_data/wsi` are read-only. New reports are under
`results/hne_pt_morphology/runs/raw_slides_2026-11-05/`; native tile review panels are
under ignored `data/processed/raw_slides_2026-11-05/review_panels/`.

Install `requirements-qc.lock` for the tested OpenSlide reader. `inventory_raw_slides.py`
creates a new size-only inventory without modifying the source drive. `raw_slide_qc.py`
checks stored embedding coordinates against actual dimensions/MPP, reads a deterministic
sample of native tiles, and supports resumable MD5 verification of a selected pilot.
Source checksum failures are recorded and never delete slides.

The color/focus heuristics are **diagnostic-only by default**: blue/purple tissue can trigger
pen-color rules and clear-cell vacuoles can trigger foreground rules. Future extraction
keeps these measurements but filters on them only with explicit
`CCRCC_APPLY_HEURISTIC_QC=1`. Such filtering still needs validation. This change does not
alter the original XPS bags. Published GrandQC masks are used as a separate retrospective
artifact sensitivity; neither these masks nor color/focus flags measure tumor purity.
