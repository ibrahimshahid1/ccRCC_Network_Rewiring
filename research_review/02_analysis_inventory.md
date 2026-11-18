# 02 Analysis inventory (sonnet_a)

Audit date 2026-11-05, HEAD `e9af89c`. One entry per analysis. Every entry has the fields required by the master prompt (Section II.B) and two separate judgments:

- Implementation status, from the required vocabulary: `VALIDATED` (I reproduced the headline numbers from saved outputs or by re-running), `COMPLETED_UNVERIFIED` (outputs exist and were produced by the code, I did not reproduce them), `PARTIAL`, `PLANNED`, `BLOCKED`, `SUPERSEDED`, `INVALID`.
- Scientific validity: a separate free-text judgment about what the result can support. "Implementation status" never implies scientific validity.

Paths are repo-relative. D-numbers refer to `03_statistical_defects.md`. "A/ART" = `ccrcc_analysis/artifacts/`. "XPS" = `results/hne_pt_morphology/runs/xps_2026-11-04_v1/`. "RAW" = `results/hne_pt_morphology/runs/raw_slides_2026-11-05/`.

## Index

| # | Analysis | Impl. status | Scientific validity (short) | Publication use |
|---|---|---|---|---|
| 1 | Synthetic rewiring benchmark and detector | VALIDATED | development-only; sensitivity 0.14 | methods supplement only |
| 2 | TCGA aggressiveness contrasts and recurrence | COMPLETED_UNVERIFIED | composition-dominated; stale README | negative result only |
| 3 | Driver-mutation rewiring | SUPERSEDED | legacy method state | no |
| 4 | Legacy network-score survival | SUPERSEDED | null | no |
| 5 | Legacy CPTAC cross-omic validation | SUPERSEDED | null; old gene set | no |
| 6 | Cell-level single-cell rewiring | INVALID | pseudoreplicated | no |
| 7a | Patient-level module coordination (single cell) | VALIDATED | descriptive, 7 vs 3 | supplementary, hedged |
| 7b | Patient-level per-gene rewiring and panel split | INVALID | reference bias (D01) | no |
| 8 | Coordination-before-level timing | COMPLETED_UNVERIFIED | inconclusive negative | supplementary negative |
| 9 | Tumor-to-myeloid ligand-receptor | COMPLETED_UNVERIFIED | hypothesis-generating, n=7 | no |
| 10 | `bulk_module_test.py` (original PT/HIF bulk test) | SUPERSEDED | uncorrected, not run by runner | no |
| 11 | Aim-1 module axes (`module_axes.py`) | COMPLETED_UNVERIFIED | tautology and self-adjustment (D15) | descriptive after fixes |
| 12 | TCGA PT survival ladder and LIONESS head-to-head | VALIDATED | solid association; not pre-specified; admixture open | main (hedged) |
| 13 | CPTAC external replication | VALIDATED | direction only; 21 events | main (hedged) |
| 14 | Buttner head-to-head | COMPLETED_UNVERIFIED (stale) | uninterpretable (D18) | no |
| 15 | Therapeutic axes (IMmotion mapping) | COMPLETED_UNVERIFIED | descriptive correlations | supplementary |
| 16 | Four-state PT classifier and classifier_states | COMPLETED_UNVERIFIED (stale) | not a 2x2 (D16) | no |
| 17 | PT vs published IMmotion/JAVELIN signatures | COMPLETED_UNVERIFIED | descriptive | supplementary |
| 18 | RNA PT vs published purity | COMPLETED_UNVERIFIED | documents non-linear weak link; not admixture | supplementary |
| 19 | Frozen H&E RNA labels | VALIDATED | definition fixed; interpretation D02/D14 | main (as target definition) |
| 20 | XPS embedding extraction (Phikon-v2) | COMPLETED_UNVERIFIED | provenance missing (D05) | method, with caveat |
| 21 | H1 image recovery of RNA PT (MIL, ridge, null, baselines) | VALIDATED | internal, site-held-out | main (hedged) |
| 22 | H2 exploratory image prognosis | VALIDATED (exploratory); primary H2 BLOCKED | not PT-specific (D04) | exploratory only |
| 23 | H3 coupling and disagreement | VALIDATED | shared-trunk artifact (D12) | no |
| 24 | GrandQC artifact sensitivity (76 cases) | COMPLETED_UNVERIFIED | inconclusive, small subset | supplementary |
| 25 | Retained-cohort availability analysis | COMPLETED_UNVERIFIED | descriptive | no |
| 26 | Exact-slide purity: CTM/annotation/review packet | PARTIAL / BLOCKED | no human labels exist | no |
| 27 | RNA ceiling for H2 | VALIDATED | sound as comparator | supplementary |
| 28 | Information-bound note | n/a (theory) | correct as theory, not a data result | discussion |
| 29 | Treated-cohort interaction (IMmotion/JAVELIN) | BLOCKED | no data | future |
| 30 | Extensions E1 to E9 | PLANNED | n/a | future |

---

## 1. Synthetic rewiring benchmark and detector

- Question: can an edge-sum differential co-expression statistic with TOST equivalence recover planted "silent shifters" under DE and composition confounding?
- Dataset: simulated pseudobulk from 4 compartments, 600 genes, n=50/100/150 per bin, 3 seeds each (`methodology_benchmark/simulate.py`).
- Input/preprocessing: none; reference matrix with noise 0.35 for methods that use it.
- Method: pooled top-120 skeleton, Fisher-z edge differences, 150-permutation pooled standardized null, BH q <= 0.10, PCA k=3 residualization, TOST margin 0.30 SD (`methodology.py`; knobs lines 8-24).
- Statistical model: permutation test with pooled null; BH.
- N / unit: simulated samples; genes are the tested units.
- Outputs: `methodology_benchmark/results/benchmark_results.csv`, `n_sweep.png`; `results.tsv` is local-only (gitignored, present).
- Verification: re-run `benchmark.evaluate()` at HEAD in 22 s: score 0.4730, AUROC 0.8035, sensitivity 0.1426, null FPR 0.0166, DE-FCR 0.0028, comp-FCR 0.0102; all gates pass.
- Figures/tables: `n_sweep.png`, `benchmark_results.csv`.
- Reported findings: README says score 0.5684, sensitivity 0.3333, null 0.0230 (stale; matches the final row of `results.tsv`); PROVENANCE says 0.017/0.003/0.010 (matches HEAD).
- Dependencies: numpy, scipy.
- Limitations: fixed development seeds inspected repeatedly; no untouched test set; sensitivity 14% at HEAD.
- Status: VALIDATED. Validity: a development harness; shows false-call control, not discovery power.
- Publication: methods supplement.

## 2. TCGA aggressiveness contrasts and recurrence

- Question: which genes change co-expression neighbourhood between G1/2 and G3/4, stage I/II and III/IV, concordant extremes, and tumor vs normal, with equivalent mean expression?
- Dataset: UCSC Xena TCGA-KIRC STAR TPM, 533 tumors (one per patient), 72 adjacent normal; top-1200 variable genes.
- Preprocessing: `prep_ccrcc.py` (log2 TPM, mean >= 1, top 1200 by variance, `dedup_tumor_keep`).
- Method/model: `analyze_contrast.py` with methodology knobs above; `aggregate_aggressiveness.py` builds the recurrence table.
- N / unit: tumors (patient = sample after dedup); labels permuted without covariates or site.
- Outputs: A/`results_{grade,stage,concordant,tumor_normal}.csv`, `silent_shifters_aggressiveness.csv`, `samples.csv`, `panel.npz`.
- Verification: counts read from CSV (not rerun): rewired/silent grade 204/72, stage 170/57, concordant 190/36, tumor-normal 1096/62; recurrence 3 contrasts: CYBB, CD163, FPR3, USH1C, ALPK2, BIRC7, NXPH4 (7 genes). README table does not match.
- Figures/tables: CSVs only.
- Reported findings: README (stale numbers); silent shifters recurring in three contrasts.
- Dependencies: methodology.py, prep outputs.
- Limitations: PCA k=3 is not a composition model; recurring genes include myeloid markers (D08); detector sensitivity 0.14.
- Status: COMPLETED_UNVERIFIED. Validity: no demonstrated biological network signal.
- Publication: negative result.

## 3. Driver-mutation rewiring (VHL, PBRM1, BAP1, SETD2)

- Question: does rewiring distinguish driver status?
- Dataset: TCGA-KIRC somatic mutation table (nonsilent calls), 40 to 174 mutants per driver.
- Method: `analyze_mutation_contrast.py`, `mutation_specificity.py` (40 vs 40 subsamples, 3 seeds).
- Outputs: `A/legacy/results_mut_*.csv`, `mutation_specificity.csv`, `mutation_rewiring_summary.csv`, `A/driver_mutation_findings.txt` (2026-05-23).
- Verification: counts read from legacy CSVs: VHL 0/0, PBRM1 123/2, BAP1 0/0, SETD2 0/0 rewired/silent. `driver_mutation_findings.txt` (older state) says VHL 588/217; README says the cached state is not synchronized.
- Limitations: no copy-number or methylation (VHL status misclassified, D24); older method state; not in `run_all.py`.
- Status: SUPERSEDED. Validity: not assessable. Publication: no.

## 4. Legacy network-score survival

- Question: does a frozen 60-gene silent-shifter network score predict OS?
- Dataset: TCGA-KIRC, 529 patients, 173 events.
- Method: `survival_analysis.py` (KM, Cox, LR, OOB C-index bootstrap).
- Outputs: A/`survival_report.txt`, `survival_table.csv`, `km_overall_survival.png` (2026-06-26).
- Verification: read from report: univariate HR 1.073 [0.952, 1.209], p=0.248; adjusted HR 1.250, p=0.0016; OOB gain +0.0036 [-0.0152, +0.0135]; log-rank p=9e-5 for a median split of the same score.
- Limitations: median-split significance vs univariate null shows the sign/suppression pattern README mentions; 60-gene set from the older method.
- Status: SUPERSEDED (still run by `run_all.py`). Validity: null. Publication: negative only.

## 5. Legacy CPTAC cross-omic validation of silent shifters

- Files: `cptac_validate.py`, `cptac_pt_validate.py`; outputs in `A/legacy/`.
- Question/result: enrichment of the 60 legacy silent shifters among grade-differential proteins/phosphosites: none (README). PT protein module coherence +0.395, grade association p=0.337.
- Status: SUPERSEDED. Validity: old gene set; zero-fill of missing z-scores in coherence. Publication: no.

## 6. Cell-level pooled single-cell rewiring

- Files: `analyze_scrna.py`, `scrna_neighborhood.py`; outputs in `A/legacy/scrna_*`.
- Question: malignant vs normal PT rewiring in GSE159115 (9,139 malignant cells, 7 patients; 1,941 normal PT cells).
- Reported: 363/800 silent shifters; 798/800 rewired.
- Limitation: cells permuted as independent units; tumor/normal confounded with donor (README states this).
- Status: INVALID as inference (documented by the authors). Publication: no.

## 7a. Patient-level single-cell module coordination

- Question: is within-module mean |corr| higher in malignant patients than in normal donors?
- Dataset: GSE159115 saved panel (`scrna_panel.npz`): 7 malignant patients (192 to 3,443 cells), 3 normal PT donors (553 to 719 cells; SS_2017 and SS_2022 also contribute malignant cells), top-800 variance panel, technical covariates residualized.
- Method: `scrna_patient_level.py` section A: module_coh per unit; exact one-sided Mann-Whitney; within-donor deltas.
- Model/unit: patient or donor is the unit; 7 vs 3, exact p floor 0.0083.
- Outputs: A/`scrna_patient_level_report.md`, `scrna_patient_level_coherence.csv`, `scrna_panel_split_report.md`.
- Verification: recomputed glycolysis (normal 0.082 vs malignant 0.236; 7/7; p=0.0083) and PT_identity (0.153 vs 0.196; 1/7; p=0.192) exactly; matched 190-cell subsampling gives glycolysis p~0.0125, so not a cell-count effect. Hypoxia_HIF p=0.092, OXPHOS p=0.133 not reproduced individually.
- Findings: glycolysis coordination gain in 7/7 tumors; PT-identity coordination not supported.
- Limitations: three donors, shared donors in both groups, depth differences, 10 of 21 glycolysis genes in the variance panel; no multiplicity correction across four modules (D19).
- Status: VALIDATED. Validity: descriptive module-level difference for these individuals. Publication: supplementary with hedging.

## 7b. Patient-level per-gene rewiring and panel split

- Same file, section B; `scrna_panel_split.py`.
- Reported: 491/800 "calibrated" rewired genes; panel split 0.601 vs 0.527.
- Verification: reproduced 491/800; with leave-self-out normal reference, 0/800 (D01).
- Status: INVALID (reference bias). Publication: no.

## 8. Coordination-before-level timing

- Question: along PT to malignant, does glycolytic coordination shift before mean level?
- Method: `scrna_coordination_timing.py`: 26 windows of 800 cells (step 400) on a PT clock from 9 PT genes disjoint from 12 glycolysis genes; within-window and clock permutations; patient bootstrap.
- Outputs: A/`scrna_coordination_timing_report.md`, `.png`; copy in `results/coordination_timing_2026-07-01/` with LaTeX.
- Reported: Delta -0.056, Area +0.073, Null-B p=0.203, bootstrap CI for Area [-0.267, +0.325], percentile 46 versus random sets: "does not survive".
- Verification: report read; not re-run.
- Status: COMPLETED_UNVERIFIED. Validity: honest negative; inconclusive at n=11 units. Publication: supplementary negative.

## 9. Tumor-to-myeloid ligand-receptor analysis

- Question: do PT-low malignant cells show greater ligand-receptor potential toward macrophages?
- Dataset: GSE159115; 7 patients (>= 100 tumor and >= 30 macrophage cells); 43 of 44 candidate pairs measured, 26 with >= 5% detection.
- Method: `ligand_receptor_pt_myeloid.py`, `lr_pairs.py`; patient-level correlation of malignant PT score with LR score; exact permutation of seven patient scores.
- Outputs: A/`ligand_receptor_pt_myeloid_*` (2026-07-01); archived run `results/run_2026-07-01_184250/` (single step, git hash null).
- Reported: top LGALS9-CD44 r=-0.942, q=0.085 among 26; macrophage fraction r=-0.484 with PT.
- Limitations: n=7; ligand LGALS9 detected in 7% of cells; q 0.085 after 26 pairs is the only pair under 0.1.
- Status: COMPLETED_UNVERIFIED. Validity: hypothesis-generating. Also provides malignant-cell PT scores for 7 patients (-0.525 to +0.250), which is the only tumor-intrinsic PT evidence in the repo. Publication: no.

## 10. `bulk_module_test.py` (first bulk PT/HIF test)

- Question: are the single-cell modules associated with grade, stage, drivers, and OS in TCGA?
- Output: A/`bulk_module_report.md`, `bulk_module_scores.csv` (2026-06-26).
- Reported: PT-identity HR 0.64 after clinical and purity proxy (p=1e-8); hypoxia_glycolysis HR 0.81 (counter to the literature); VHL mutants have higher PT.
- Limitations: residualize-then-test, no multiplicity correction despite the plan, in-sample C only, no PH test; not in `run_all.py`.
- Status: SUPERSEDED by #11, #12. Publication: no. This is the file where the PT result first appeared (commit a220317, 2026-05-24).

## 11. Aim-1 module axes

- Question: how does PT identity co-vary with HIF, glycolysis, mTOR stress, EMT, angiogenesis, immune, stromal?
- Dataset: TCGA-KIRC, n=518 tumors with complete covariates.
- Method: `module_axes.py`: Pearson and partial correlations (age, sex, grade, stage, infiltration score), a metabolic-amplitude covariate, BH over 16 tests.
- Output: A/`module_axes_report.md`, `module_axes.csv` (regenerated 2026-11-05 10:14).
- Findings (report): PT with hif_target +0.473, glycolysis +0.412, angiogenesis +0.474, emt -0.229 (adjusted); immune +0.311 / stromal -0.311 (tautology).
- Verification: not recomputed.
- Limitations: D15.
- Status: COMPLETED_UNVERIFIED. Validity: correlations are descriptive; amplitude conclusion not established. Publication: descriptive.

## 12. TCGA PT survival ladder and network head-to-head

- Question (plan's primary): is PT differentiation prognostic for OS beyond clinical covariates and purity, and does a per-patient LIONESS coordination score add anything?
- Dataset: TCGA-KIRC; 529 patients (173 events); complete-case cohorts 483 (164 events) with ABSOLUTE.
- Input/preprocessing: `modules.build_tcga_cache`, ABSOLUTE via `purity.py`, `survival_table.csv`.
- Method/model: unpenalized Cox, HR per SD; matched LR tests; OOB bootstrap C-index (300); Schoenfeld PH; stage-stratified sensitivity (`survival_full.py`).
- Outputs: A/`survival_full_report.md`, `survival_full_table.csv`; copy in XPS/`rna_analysis/`.
- Verification: recomputed M3 (no-FBP1) HR 0.637 [0.551, 0.736], n=483, 164 events, C 0.751; M3b 0.635; M5 PT 0.637 [0.492, 0.825]; HR without purity 0.648 (n=518). OOB gain, stratified model and LIONESS rows read from report: pt_coord adjusted HR 1.229 alone, 0.870 [0.718, 1.055] with PT mean; gain +0.0001 [-0.0133, +0.0079].
- Findings: PT differentiation protective; network coordination adds nothing.
- Limitations: not pre-specified (D03); stage and purity violate PH (D20); admixture alternative (D02); M5 FBP1 collinear.
- Status: VALIDATED. Validity: robust association in one cohort; interpretation open. Publication: main result with hedging.

## 13. CPTAC external replication

- Dataset: CPTAC ccRCC discovery, 110 tumors, 21 deaths; 75 `.N` normal-adjacent excluded.
- Method: `cptac_external.py` with `cptac_io.py`; Cox univariate and adjusted (age, sex, grade_high, stage_high), PH test.
- Outputs: A/`cptac_external_report.md`, `cptac_external_table.csv`.
- Verification: recomputed no-FBP1 RNA adjusted HR 0.586 [0.347, 0.990] p=0.0457 (n=104, 21 events); full PT 0.577; protein 0.683 [0.397, 1.173] p=0.167; univariate p~0.07.
- Limitations: D07.
- Status: VALIDATED. Validity: direction replicates; precision low. Publication: main (as a replication of direction).

## 14. Buttner head-to-head

- Method: `buttner_headtohead.py`: reconstruct a PT-similarity score (Spearman to the mean adjacent-normal profile), nested Cox, OOB gain.
- Output: A/`buttner_headtohead_*`, `buttner_score.csv` (2026-06-28, stale).
- Reported: Buttner HR 0.625; PT module added over Buttner +0.0041 [-0.0206, +0.0176].
- Limitations: D18; stale.
- Status: COMPLETED_UNVERIFIED. Publication: no.

## 15. Therapeutic axes (IMmotion mapping)

- Method: `therapeutic_axes.py`: PT-no-FBP1 partial correlation with 12 axes; family BH; CPTAC replication of key axes.
- Output: A/`therapeutic_axes_report.md`, `.csv` (regenerated 2026-11-05).
- Findings: PT with FAO +0.72, hif_target +0.485, myeloid -0.20; CPTAC myeloid r -0.321 (p 6.7e-4), vegf_ligand_hypoxia +0.190 (p 0.048), endothelial and T-effector not replicated.
- Limitations: overlapping gene sets (VEGFA, DDIT4 etc.), composition (D02).
- Status: COMPLETED_UNVERIFIED. Validity: descriptive. Publication: supplementary.

## 16. Four-state PT classifier and `classifier_states`

- Files: `pt_state_classifier.py`, `classifier_states.py`; outputs 2026-06-28 and 07-01.
- Reported: states PThi_VEGFhi 169, PTlo_MYELOIDhi 161, PTlo_MYELOIDlo 104, PThi_VEGFlo 95; Cox HRs vs PThi_VEGFlo.
- Limitations: D16; stale; no multiplicity correction.
- Status: COMPLETED_UNVERIFIED (stale). Publication: no.

## 17. PT vs published IMmotion/JAVELIN signatures

- Method: `published_signature_alignment.py`.
- Output: A/`published_alignment_report.md` (regenerated 2026-11-05).
- Findings: PT vs IMmotion myeloid r -0.353 (p=1.7e-4, n=109) in CPTAC.
- Status: COMPLETED_UNVERIFIED. Publication: supplementary.

## 18. RNA PT vs published purity (ABSOLUTE, CPE)

- Method: `purity.py`, `purity_analysis.py` -> XPS/`rna_analysis/`.
- Findings (report): PT-ABSOLUTE linear R2 0.0043 (n=498), spline CV R2 0.071; CPE 0.012 and 0.103; ABSOLUTE-CPE r=0.820; full vs no-FBP1 r=0.9966.
- Verification: recomputed ABSOLUTE missingness (35 patients with lower PT) and the Cox HR; other values read.
- Status: COMPLETED_UNVERIFIED. Validity: shows that these purity estimates do not capture the PT axis; does not measure benign PT. Publication: supplementary.

## 19. Frozen H&E RNA labels

- Question: define fixed RNA targets before image modeling.
- Data: TCGA-KIRC 533 patients; `ccrcc_analysis/freeze_hne_labels.py` (now read-only verifier), `results/hne_pt_morphology/pt_morphology_labels.csv`, `label_definitions.json`.
- Method: mean of gene-wise z-scored log2 TPM (`modules.module_score`).
- Verification: recomputed PT no-FBP1, FAO, EMT, myeloid exactly (max diff 0.0); SHA-256 `c4d705b7...` equals the code constant; created 2026-07-02, images arrived 2026-11-04.
- Findings: PT~FAO r=0.725; PT~myeloid -0.132; PT~EMT -0.016; hif_target~vegf_ligand_hypoxia 0.961.
- Limitations: D02, D14, D24, D25.
- Status: VALIDATED. Publication: yes as a target definition, with the D02 caveat.

## 20. XPS embedding extraction

- Question: tile embeddings for 510 selected TCGA-KIRC DX slides with frozen Phikon-v2.
- Dataset: manifest `results/hne_pt_morphology/gdc_slide_manifest.csv` (510 patients; 509 DX1, one DX2).
- Method: random 1000 thumbnail-mask tiles of 448 px level-0 (resized to 224 at about 0.5 microns per pixel), CLS token, fp16 on GPU.
- Outputs: `data/embeddings/*.h5` (ignored), `input_audit/embedding_audit.json`, `bag_inventory.csv`, `mean_embeddings.npz`.
- Verification: structural audit by the repo (510,000 finite 1024-d vectors; unique coordinates; MPP in range, 0.465 to 0.505 effective); I read one bag and the audit JSON; the ZIP hash was checked by the coordinator.
- Limitations: D05, D21; no tumor selection; no pen/blur QC.
- Status: COMPLETED_UNVERIFIED. Validity: usable, provenance incomplete. Publication: with limitations stated.

## 21. H1 image recovery of the RNA PT score

- Question: do frozen-encoder tile bags predict the RNA PT no-FBP1 score under site-held-out CV?
- Dataset: 510 patients, 18 TSS sites, one slide per patient.
- Method: gated attention MIL with PT and ABSOLUTE auxiliary heads (hidden 256, attention 128, dropout 0.25, lr 1e-4, 30 epochs with patience 5, 500 tiles per bag, 4 test draws) vs mean-pool ridge; 5 folds x 5 repeats of whole sites; inner validation holds out sites (`train_mil.py`, `cv.py`).
- Model/unit: patient (= slide); site clusters in the bootstrap.
- Outputs: XPS/`oof_abmil.csv`, `fold_predictions_*.csv`, `h1_recovery.csv`, `h1_baselines.csv`, `ridge_recovery.csv`, `null_recovery.csv`, `cv_assignments.csv`, `fold_balance.csv`, `h1_overview.png`.
- Verification: reproduced Spearman 0.4789 (CI 0.4103 to 0.5390), R2 0.2408 exactly; per-repeat 0.445 to 0.481; ridge 0.457; MIL minus ridge +0.022 [-0.013, +0.065] (report). Baselines read from the report (grade rho 0.104, stage 0.177, site -0.149, ABSOLUTE 0.043, ABSOLUTE spline 0.246, grade+stage+site+purity 0.277); partial rho after linear covariate removal 0.467 (my computation).
- Findings: the PT score is recoverable from H&E tile means across held-out sites; attention adds little over pooled ridge.
- Limitations: D05, D06, D09, D10, D11; benign PT fraction not excluded as the learned signal (D02).
- Status: VALIDATED. Validity: internal recoverability; no external validation. Publication: main, hedged.

## 22. H2 image prognosis (exploratory) and primary H2

- Question: does the OOF image PT score add prognostic information beyond age, sex, grade, stage and purity?
- Method: nested unpenalized Cox, LR test, OOB delta C (500), PH tests, seven sensitivities (`evaluate.py::h2_beat_grade`, `h2_sensitivities`).
- Outputs: XPS/`h2_exploratory.*`, `h2_sensitivities.*`.
- Verification: reproduced image HR 0.654 (n=464, 160 events); RNA HR 0.637; joint model image 0.793 (p 0.0185), RNA PT 0.713; LR for image beyond RNA PT p=0.0196. Delta C +0.0199 (-0.0218, 0.0447) read from the report.
- Primary H2 (with exact-slide purity): not run, BLOCKED (no validated slide purity).
- Limitations: D04.
- Status: VALIDATED for the exploratory models; primary BLOCKED. Validity: association yes; PT-specificity no. Publication: exploratory only.

## 23. H3 coupling and disagreement

- Method: six-head MIL (`--model abmil-multi`), Pearson couplings of OOF heads vs RNA; disagreement residual versus grade/stage.
- Outputs: XPS/`h3_coupling.*`, `h3_head_recovery.*`, `disagreement_cases.csv`.
- Verification: recomputed PT~FAO RNA 0.7195, image 0.9163; PT~myeloid -0.111 vs -0.152; PT~EMT -0.009 vs +0.140; per-head rho PT 0.487, EMT 0.419, FAO 0.313, myeloid 0.129.
- Limitations: D12.
- Status: VALIDATED. Validity: no support for coupling reproduction. Publication: no.

## 24. GrandQC artifact sensitivity

- Question: do GrandQC-flagged artifact tiles change ridge PT recovery?
- Dataset: 76 geometry-validated patients with raw slides and GrandQC masks (15 sites).
- Method: `artifact_sensitivity.py`; paired ridge on original vs filtered means, same site folds.
- Outputs: RAW/`artifact_sensitivity_pilot_completed/`, `grandqc_pilot_completed/`.
- Reported: rho 0.455 vs 0.450; difference -0.005 [-0.025, +0.019]; 65,942 of 76,000 vectors retained.
- Verification: read only.
- Limitations: n=76, selected by file availability; masks do not identify benign tissue.
- Status: COMPLETED_UNVERIFIED. Validity: inconclusive. Publication: supplementary.

## 25. Retained-cohort availability analysis

- File: `retained_cohort_analysis.py`; output RAW/`cohort_analysis/`. Reports that 197 of 510 slides are on the drive with size matched, and site total-variation distance 0.154.
- Status: COMPLETED_UNVERIFIED. Publication: no.

## 26. Exact-slide purity: CTM, DLRCC, annotation packet, pathology review queue

- Goal: obtain slide-level tumor/benign/PT fractions for the primary H2.
- Files: `renal_texture_model.py`, `automated_renal_audit.py`, `slide_annotations.py`, `annotation_sampling.py`, `prepare_annotation_packet.py`, `prepare_pathology_review.py`; docs under RAW/`annotation_methodology/`; queue `XPS/pathology_review_queue.csv`.
- Verification: reviewer annotation GeoJSON: 25 files, 0 features; `pathology_review_queue.csv` slide_purity empty, `not_reviewed`; no model weights downloaded (`model_source_audit.md`). CTM's released annotation source contains 499 of 510 project patients (per the audit's range-request metadata; I did not re-fetch it).
- Status: PARTIAL for tooling, BLOCKED for results (needs human review or a validated segmentation). Publication: no results to publish.

## 27. RNA ceiling for H2

- Method: `evaluate.py --rna-ceiling` -> `results/hne_pt_morphology/rna_ceiling_report.md`.
- Verification: same Cox as #12 on the 510-slide cohort; HR 0.637 etc. reproduced by me on n=464.
- Status: VALIDATED. Publication: comparator.

## 28. Information-bound note

- File: `writeup/network_information_bound.tex`. Argues, via the data-processing inequality, that network statistics derived from X cannot carry more information about Y than X, and that module scores are linear functionals of X.
- Status: not an analysis. Validity: correct as a population-level statement; irrelevant to finite-sample efficiency, as the note itself says. Empirical support: PT coordination adds nothing (#12).

## 29. Treated-cohort interaction (IMmotion151/150, JAVELIN)

- Files: `IMMOTION_DATA_ACCESS.md`, `immotion_access_email.md`.
- Status: BLOCKED (controlled access; no data in the repo; the request is a draft).

## 30. Extensions E1 to E9

- File: `RESEARCH_EXTENSIONS.md` (planning, 2026-06-28): E1 amplitude control (not completed; `module_axes`/`pt_state` use a self-inclusive covariate), E2 composition/intrinsic deconvolution (not implemented), E3 state stability (not run), E4 FAO sub-study (not run), E5 treatment mapping (partly #15, #17), E6 treated cohort (#29), others planning.
- Status: PLANNED.

---

## What the hypoxia-centred question can draw on (for opus_f)

- Data present: TCGA-KIRC RNA (533), CPTAC RNA/protein/phospho (110 tumors + 75 normals), frozen labels `hif_target` and `vegf_ligand_hypoxia` (r=0.961), OOF image predictions for six heads (hif_target rho 0.27, vegf_ligand_hypoxia 0.34), ABSOLUTE/CPE purity, TCGA grade/stage/survival, somatic mutations (nonsilent calls), GSE159115 single cell.
- Data absent: VHL copy number/methylation, HIF-1 vs HIF-2 isoform-specific signatures, immune deconvolution, spatial data, exact-slide composition, any treated cohort.
