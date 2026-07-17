# Provenance manifest — remediation commit (2026-06-26)

One method state; every artifact below was regenerated from it.

## Method knobs (`methodology_benchmark/methodology.py`)
```
STATISTIC=edge_sum  SKELETON=pooled  TOPK=120  N_PERM=150  USE_FISHER_Z=True
COMPOSITION_ADJUST=pca  N_COMPONENTS_REMOVED=3  FDR_ALPHA=0.10
EQUIV_MARGIN_MODE=standardized  EQUIV_SESOI=0.30  EQUIV_ALPHA=0.05  EQUIV_MULTIPLICITY=none
```
Gated benchmark (`benchmark.py`): null-FPR 0.017, DE-FCR 0.003, comp-FCR 0.010 — all PASS; AUROC 0.803.

## Data sources
| file | rows | note |
|---|--|---|
| TCGA-KIRC.star_tpm.tsv.gz | 60483 genes x 610 samples | UCSC Xena STAR TPM |
| samples.csv (regenerated) | 533 tumor + 72 normal | de-duplicated, one tumor/patient (concern 2) |
| cptac_ccrcc/{transcriptomics,proteomics,clinical}.csv | 110 patients (21 deaths) | external cohort (concern 9b) |
| scrna_panel.npz | 7 malignant patients, 3 normal donors | GSE159115 |

## Canonical scripts → artifacts
| script | output | concern |
|---|---|---|
| prep_ccrcc.py | panel.npz, samples.csv | 2 (dedup at source) |
| analyze_contrast.py {grade,stage,concordant,tumor_normal} | results_*.csv | 3,4,7 (current method) |
| aggregate_aggressiveness.py | silent_shifters_aggressiveness.csv | 7 (was stale 60-gene set) |
| modules.py | tcga_module_expr.csv (cache) | 5,7 (a-priori sets, one source) |
| scrna_patient_level.py | scrna_patient_level_*.{md,csv} | 1,6 (patient-as-unit) |
| scrna_panel_split.py | scrna_panel_split_report.md | 5 (selection/inference split) |
| module_axes.py | module_axes_*.{md,csv} | 8 (Aim-1 + family BH) |
| survival_full.py | survival_full_*.{md,csv} | 9a (PH), network head-to-head |
| cptac_external.py | cptac_external_*.{md,csv} | 9b (external replication) |
| buttner_headtohead.py | buttner_headtohead_*.{md,csv}, buttner_score.csv | Büttner head-to-head |
| therapeutic_axes.py | therapeutic_axes_*.{md,csv} | PT vs IMmotion-style axes |
| pt_state_classifier.py | pt_state_*.{md,csv} | two-axis states, survival, mediation, amplitude |
| published_signature_alignment.py | published_alignment_report.md | PT vs exact IMmotion/JAVELIN signatures |
| ligand_receptor_pt_myeloid.py | ligand_receptor_pt_myeloid_*.{md,csv} | PT-low tumor → myeloid LR hypothesis |

## Superseded / legacy
- `survival_analysis.py` — legacy aggressiveness network score (univariately null). Kept for
  history; the canonical prognostic analysis is `survival_full.py` (a-priori PT-identity module).
- Old `silent_shifters_aggressiveness.csv` (60-gene) and any report referencing it are replaced.
- Superseded artifact files moved to `ccrcc_analysis/artifacts/legacy/`: old pooled cell-level
  single-cell outputs (`scrna_silent_shifters.csv`, `scrna_gene_classification.csv`,
  `scrna_neighborhood_report.md`), driver-mutation outputs (`results_mut_*.csv`,
  `mutation_specificity.csv`, `mutation_rewiring_summary.csv`), and old CPTAC outputs
  (`cptac_pt_report.md`, `cptac_crossomic_validation.csv`).

## Run conventions (`run_all.py`)
The main runner executes the canonical pipeline and writes a self-contained, timestamped
record per invocation:
```
results/run_<YYYY-MM-DD_HHMMSS>/
  metadata.json   parameters passed to run_all.py, methodology knobs (the scientific
                  parameters), git commit, environment, input-file fingerprints
                  (size/mtime/sha256), and per-step status + duration
  logs/<step>.log full stdout/stderr of each step
  artifacts/      a copy of every output file produced by that run
```
Usage: `python run_all.py` (full pipeline, assumes prepped data) | `--with-prep` (regenerate
panel from raw TPM) | `--steps buttner,survival_full` (subset) | `--note "..."`.
The canonical `artifacts/` directory always holds the latest outputs; `results/` holds the
dated, parameter-stamped snapshots.

## Headline result (regenerated)
PT-identity module Cox, TCGA KIRC, n=529, 173 events: HR 0.644 [0.554,0.749], p=7.5e-9,
C 0.745→0.759; PH-valid (Schoenfeld p=0.30); stable under stage stratification (HR 0.66).
