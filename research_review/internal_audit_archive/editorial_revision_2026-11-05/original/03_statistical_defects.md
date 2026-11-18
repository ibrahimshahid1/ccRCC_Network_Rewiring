# 03 Statistical defect report (sonnet_a)

Audit date 2026-11-05. HEAD `e9af89c`. Everything below was checked against files on disk. "Recomputed" means I re-derived the number from a saved table or output in a throwaway script (scratchpad, not in the repo). "Not attempted" means I did not try. No repository file outside `research_review/` was modified.

Severity scale used here:
- CRITICAL: a headline number or claim that the repo states as established is wrong or cannot be interpreted as stated.
- HIGH: the claim may be right but the evidence does not support it as written, or the central estimand is not identified.
- MEDIUM: a real weakness that changes the strength of a conclusion but not its direction.
- LOW: documentation, hygiene, or small bias with an immaterial expected effect.

"Local" in the last field means opus_f can run the remedy under the coordinator limits (11 cores, 18 GB RAM, under 2 GB new data, no downloads over 200 MB, no cloud).

Throwaway scripts used for the recomputations are in the session scratchpad (`/private/tmp/claude-501/-Users-ibrahimshahid-Documents-Github-ccRCC-Network-Rewiring/db36d260-afbe-4373-a786-3c312124dedd/scratchpad/`): `h1.py`, `h2b.py`, `surv.py`, `sc.py`, `sc2.py`, `permnull.py`, `cptac_norm.py`. opus_f can re-create them from the descriptions below.

---

## Summary table

| ID | Sev | One line |
|---|---|---|
| D01 | CRITICAL | Patient-level single-cell "calibrated 491/800 rewired" is an artifact of a self-inclusive reference; leave-self-out gives 0/800 |
| D02 | CRITICAL | PT score cannot be separated from benign kidney (normal PT) admixture; the repo has no measurement that can |
| D03 | HIGH | "Pre-specified primary endpoint" in ANALYSIS_PLAN.md was written after the result; the primary definition then changed again at HEAD |
| D04 | HIGH | H2 "beyond grade" is exploratory only, and the image score is not PT-specific (image HR 0.654 vs RNA HR 0.637; image adds to RNA PT) |
| D05 | HIGH | XPS embedding extraction is unreproducible (no encoder revision, weights hash, environment, tile QC) |
| D06 | HIGH | No image-independent validation; encoder pretraining overlap with TCGA is documented by the repo but not resolvable here |
| D07 | HIGH | CPTAC "external replication" has 21 events, 4.2 events per parameter, p=0.0457 after a preprocessing fix and a primary-definition switch |
| D08 | HIGH | Network hypothesis: method sensitivity is 0.14 at HEAD, recurrence list is dominated by myeloid genes, README benchmark and contrast tables are stale |
| D09 | MEDIUM | Repeated-CV predictions are averaged to one score; the 5 repeats contain only 5 near-identical site partitions |
| D10 | MEDIUM | All reported intervals for the image models are conditional on saved OOF predictions; no model refit |
| D11 | MEDIUM | Single permutation seed; observed null rho is -0.111 with a CI that excludes 0, so the "CI above 0" gate is weak |
| D12 | MEDIUM | H3: PT-FAO image coupling r=0.916 is a shared-trunk artifact, and RNA PT-FAO coupling is expected from shared tissue source |
| D13 | MEDIUM | Multiplicity: ANALYSIS_PLAN.md families are not implemented as written; several families have no correction at all |
| D14 | MEDIUM | PT gene set provenance: hand-curated, FBP1 control nearly vacuous (r=0.9966), "frozen before outcomes" not verifiable |
| D15 | MEDIUM | module_axes: immune/stromal exact tautology, self-inclusive amplitude covariate, overlapping gene sets in one BH family |
| D16 | MEDIUM | Four-state classifier is not a 2x2 and its artifact is stale |
| D17 | MEDIUM | Stale artifacts and README/PROVENANCE numbers that disagree with files on disk |
| D18 | MEDIUM | Buttner head-to-head compares two normal-tissue estimators; "equivalent" is claimed without an equivalence test; tie handling |
| D19 | MEDIUM | Single-cell design 7 vs 3: shared donors, p-value floor, four modules without correction |
| D20 | MEDIUM | ABSOLUTE complete-case selection removes patients with low PT; PH violation for purity not remedied |
| D21 | MEDIUM | Tile sampling: random thumbnail-mask tiles, no tumor selection, no QC filter, variable sampling fraction |
| D22 | MEDIUM | No unit tests for any statistical analysis code; earlier tests were deleted |
| D23 | MEDIUM | run_all.py does not cover the H&E study or several analyses; the only archived run is a single step with no git hash |
| D24 | MEDIUM | Hypoxia measurement for the next hypothesis: HIF/VEGF sets overlap (r=0.961), no HIF-1 vs HIF-2, no VHL or CNV |
| D25 | LOW | Label z-scoring uses the full cohort including test folds |
| D26 | LOW | 23 patients (mostly site CW) have no eligible DX slide |
| D27 | LOW | Annotation packet owner key and metadata are committed to git |
| D28 | LOW | Dead code `h1_beyond_covariates`; grade named ISUP in plan but Fuhrman in data; `tss_group` "other" used as a Cox stratum |
| D29 | LOW | TOST equivalence margin and no multiplicity on the call |

---

## D01 (CRITICAL). Patient-level single-cell per-gene rewiring uses a reference that contains the null group

- Where: `ccrcc_analysis/scrna_patient_level.py` lines 113 (`C_norm_pool = M.corr_matrix(Xn_r)`), 166 (`Zpool = M.fisher_z(C_norm_pool)`), 174 (`R_norm = ... rewiring_vs_pool(Cn[d])`), 176 (`pat_p`).
- Defect: each normal donor's "rewiring" is computed against a pooled normal reference that includes that donor's own cells (about one third to one half of the pool). Each malignant patient is compared to a pool that contains none of their cells. The "donor-variability null" is therefore pulled toward zero by construction. The 7 vs 3 exact Mann-Whitney then calls genes whose malignant values exceed that biased null. AUDIT_2026-08-16.md section B2 raised this; it was not fixed.
- Evidence (recomputed, `sc2.py`, same 800 genes, same technical residualization, same skeleton):
  - Self-inclusive reference (as in the repo): 491/800 genes with BH q <= 0.10. This reproduces `ccrcc_analysis/artifacts/scrna_patient_level_report.md` exactly. Mean rewiring: malignant 18.78, normal 12.55.
  - Leave-self-out reference for each normal donor (pool of the other two donors): 0/800 genes at q <= 0.10. Mean normal-donor rewiring rises to 17.99, essentially equal to malignant 18.78.
  - The exact p-values take 17 distinct values (self-inclusive) or 22 (leave-self-out). The smallest possible one-sided p for 7 vs 3 is 1/120 = 0.0083. BH over 800 genes with this p-value grid is a counting artifact.
  - The leave-self-out pool uses fewer normal cells, so it is noisier and so conservative. The truth lies between the two. What the data support is "not interpretable", not "0".
- Affected results and where repeated: README.md (resolution log items 1 and 7: "falls to a calibrated 491/800 at the patient level"), METHODS_DECISIONS.md section 1+6, PROVENANCE.md, `ccrcc_analysis/artifacts/scrna_patient_level_report.md`, `scrna_panel_split_report.md` ("naive 0.601 vs split 0.527": `scrna_panel_split.py::patient_rewired_fraction` lines 45-60 builds the same self-inclusive `Cpool` and so inherits the defect), `writeup/project_summary.tex`, PROJECT_REPORT_2026-08-24.md sections 5.3 and 12.
- Not affected: the module coordination table in section A of the same report (no reference is involved); see D19.
- Remedy: compare every unit (malignant or normal) to a reference that excludes that unit's own donor; use matched reference sizes (subsample the pool to equal cell counts); or abandon per-gene claims at n=7 vs 3 and report only module-level patient summaries. Retract the "calibrated estimate" sentence either way.
- Local: yes (minutes; `scrna_panel.npz` is on disk).

## D02 (CRITICAL). The PT score is not separable from benign proximal-tubule admixture, and nothing in the repo measures it

- Where: `ccrcc_analysis/modules.py` line 20 (`PT_IDENTITY`), `results/hne_pt_morphology/pt_morphology_labels.csv` (frozen target), `ccrcc_analysis/purity.py`, `results/hne_pt_morphology/runs/xps_2026-11-04_v1/rna_analysis/rna_purity_report.md`.
- Defect: the target for the whole morphology study is a bulk RNA score of ten proximal-tubule genes. A high value can mean (a) tumor cells retain PT differentiation, or (b) the RNA aliquot contained more benign kidney, or both. Benign proximal tubule is also a visible H&E structure, so an image model could learn composition. The repo's controls (ABSOLUTE and CPE purity, immune/stromal infiltration score) do not estimate benign PT. The repo itself says so (`CONTINUATION_REPORT.md`: "Neither estimate identifies benign proximal-tubule contamination").
- Evidence (recomputed):
  - `rna_purity_report.md`: linear R2 of PT on ABSOLUTE is 0.0043 (n=498), but spline cross-validated R2 is 0.071 (ABSOLUTE) and 0.103 (CPE). The relationship is nonlinear, and a purity estimate based on DNA tumor fraction does not index benign PT.
  - CPTAC transcriptomics (`cptac_norm.py`): on the same no-FBP1 gene set, scored against the tumor-only mean and SD, tumors have mean 0.00 and SD 0.62; the 75 adjacent-normal samples have mean 5.51 (about 8.9 tumor SDs above). If the whole tumor-to-tumor PT variance were benign admixture, the implied SD of the admixture fraction would be 0.62/5.51 = 0.11, a modest and plausible value. This is a first-order bound, not a measurement, because mixing is not linear on a log scale. It shows the magnitude of admixture needed is small.
  - PT and FAO are both normal-kidney-high. In CPTAC, FAO is 2.3 tumor SDs higher in adjacent normal; r(PT, FAO) is 0.76 in tumors and 0.83 pooled with normals. In TCGA r = 0.725. A shared tissue source predicts this coupling without any tumor-intrinsic coupling.
  - The repo does contain some tumor-intrinsic evidence: `ligand_receptor_pt_myeloid_patient_scores.csv` has the malignant-cell-only PT score for 7 patients, ranging from -0.525 to +0.250. That shows tumor cells differ in PT score between patients, but it cannot be mapped to the bulk contribution (7 patients, no deconvolution).
  - Exact-slide purity is not available: `pathology_review_queue.csv` has `slide_purity` empty and `slide_purity_review_status = not_reviewed`; the 25 reviewer annotation GeoJSON files in `annotation_methodology/review_packet_v1/reviewer/annotations/` contain 0 features (recomputed); the 700 features elsewhere in the packet are sampling frames and points with no class. `packet_receipt.json` says `tumor_labels_created: 0`.
  - Cross-block pairing: TCGA RNA is from a frozen block (TS/BS) and the DX slide is another FFPE block (AUDIT_2026-08-16.md section C), so slide composition is not the composition that generated the label. Not testable here.
- Affected results: every PT result in README.md (sign audit), module_axes, therapeutic_axes, survival_full (the headline HR 0.64), cptac_external, and the H&E H1/H2/H3 results.
- What the repo can and cannot separate: it can separate PT from immune/stromal infiltration and from DNA-based tumor purity (weakly). It cannot separate PT differentiation from benign PT fraction. A donor-aware deconvolution with a malignant/benign/immune/stromal reference using GSE159115 is described as a next step (CONTINUATION_REPORT.md item 5, `model_source_audit.md` BayesPrism section) but is not implemented.
- Remedy (for opus_f): (1) a tumor-versus-adjacent-normal-anchored admixture bound in TCGA (TCGA-KIRC has 72 adjacent normals in `samples.csv`); (2) deconvolution with GSE159115 PT-A, malignant, and immune/stromal references excluding the 10 PT genes from the reference signature, validated on held-out donor mixtures; (3) within-tumor PT-score analysis in GSE159115 malignant cells; (4) state the claim as "PT-score axis, composition-and-differentiation not separated" until (1) to (3) exist.
- Local: (1) and (3) yes; (2) a simple non-negative least squares version is feasible, BayesPrism is not installed (R is available; installation size unknown, not attempted).

## D03 (HIGH). "Pre-specified" primary endpoint was specified after it was seen, and then changed

- Where: ANALYSIS_PLAN.md ("Primary endpoint ... Pre-specified as the single primary test (no correction needed)"), `ccrcc_analysis/survival_full.py` lines 132-138, `cptac_external.py` lines 112-117 (the first three Cox sections).
- Evidence (git, `git log --follow -- ANALYSIS_PLAN.md`): the file was added in commit `01bd9a6` (2026-07-17); its text refers to "concern 8" of the remediation round (June 26). The PT-identity HR 0.64 was first computed in commit `a220317` (2026-05-24, `bulk_module_test.py`), more than a month earlier. The PT gene list in `a220317` (`bulk_module_test.py`) is the same 11 genes as in HEAD `modules.py` (compared by reading both lists, not by an automated diff), so no gene-level fishing is visible, but "pre-specified" is inaccurate; the claim is a post hoc primary.
- Further drift at HEAD: the plan names the 11-gene PT module with an immune/stromal purity proxy as primary. HEAD uses the 10-gene no-FBP1 score with ABSOLUTE purity (M3 "primary") and demotes the 11-gene score to sensitivity. The no-FBP1 label was chosen on 2026-07-01 (`label_definitions.json`), after PT survival results were known. The two give HR 0.637 and 0.635 (recomputed), so the change is inconsequential for TCGA, but in CPTAC it moves the adjusted result (see D07).
- Honest parts: `results/hne_pt_morphology/runs/xps_2026-11-04_v1/analysis_spec.json` says "retrospective continuation; not a signed or registered amendment" and records `archived_null_inspected: true`. `analysis_decisions.json` records three sensitivity additions made after the main OOF results were seen.
- Affected: README.md status box, ANALYSIS_PLAN.md, PROVENANCE.md "Headline result", PROJECT_REPORT section 10.
- Remedy: relabel the TCGA PT Cox as exploratory-then-confirmed-in-CPTAC (not pre-specified) in all documents; fix wording "frozen before TCGA outcomes" in modules.py's header comment, which git cannot support (PT_IDENTITY and its first TCGA test are in the same commit day). For the manuscript, the only legitimately confirmatory analyses are those with a dated spec before the data: the H1 gate in `analysis_spec.json` (created 2026-11-05 10:01, before the real-label OOF files at 10:02 to 10:20).
- Local: yes (text only).

## D04 (HIGH). H2 ("prognostic beyond grade") is not tested as designed, and the image score is not a PT-specific prognostic marker

- Where: `hne_pipeline/evaluate.py` `h2_beat_grade` (line 220), `real_section` (line 410+); results in `runs/xps_2026-11-04_v1/results_report.md`, `h2_exploratory.csv`.
- Evidence (recomputed from `oof_abmil.csv`, `h2b.py`; n=464 complete cases, 160 events):
  - Reproduced the report: image HR/SD 0.654 with age, sex, grade_high, stage_high, ABSOLUTE; baseline C 0.731, full C 0.751.
  - The RNA label alone with the same covariates gives HR 0.637 and C 0.751. The image prediction, which recovers RNA PT with rho 0.48 and R2 0.24, carries a hazard ratio almost as strong as the RNA score it is trained to predict.
  - Both in one model: image HR 0.793 (p=0.0185), RNA PT HR 0.713 (p=0.0001); LR test of image beyond RNA PT and covariates: chi2 = 5.45, p = 0.0196. So the image score has prognostic information that the PT label does not contain. That is evidence the image score is partly a generic morphology/aggressiveness marker, not a PT-axis readout.
  - Out-of-bag delta C-index: +0.0199, 95% interval (-0.0218, 0.0447) (reproduced figure from the report; I did not re-run the bootstrap).
  - The primary H2 (with exact-slide purity) is unavailable, so every H2 number is a secondary or exploratory sensitivity. The baseline uses binary grade G3/G4 and binary stage III/IV; the 4-level grade Cox did not converge (G1 has zero deaths; `h2_sensitivities.csv`). Stage violates proportional hazards in every H2 model (Schoenfeld p = 0.0006 for `stage_high` in the ABSOLUTE model; stage-stratified sensitivity HR 0.663 is the right companion), and `purity_absolute` p = 0.039.
  - The LR p-value of 1.0e-6 treats the OOF image score as a fixed covariate; it ignores the estimation error of the image model. It is conditional.
- Interpretation boundary: "image PT adds an association with survival that survives grade, stage, and ABSOLUTE purity in a retrospective TCGA cohort" is supported. "Morphology encodes a molecular dedifferentiation axis beyond grade" is not, because the dominant alternative (image captures general aggressiveness or benign-tissue content) is not excluded.
- Remedy: report the nested model with RNA PT in it as the main H2 contrast; add an image-purity-head and grade-only OOF predictor as covariates; present ΔC as the effect size with its interval and avoid p-value-first language.
- Local: yes.

## D05 (HIGH). The XPS embedding extraction cannot be reproduced

- Where: `data/imports/ccrcc_outputs_2026-11-04/ccrcc_outputs/xps/hne_pipeline/03_extract_embeddings.py` (the code that ran), `.../xps/hne_pipeline/requirements.txt`, `.../wsi_tiling.py`, the bag attributes.
- Evidence (verified):
  - Bag attributes in `data/embeddings/TCGA-3Z-A93Z.h5` (and the writer in the XPS snapshot, `write_bag`) are only `encoder`, `file_id`, `file_name`, `mpp`, `tile_l0`. No encoder revision, weights hash, torch/transformers version, or QC version. `input_audit/embedding_audit.json` says `patients_missing_provenance: 510`.
  - The XPS script calls `AutoModel.from_pretrained("owkin/phikon-v2")` with no `revision`, in fp16 on GPU, and takes the CLS token only. The XPS requirements file is unpinned (`torch>=2.0`, `transformers>=4.40`).
  - The XPS snapshot of `train_mil.py` (SHA-256 `eb2eb33...`) is a different program from the one that produced the saved OOF files (`d9120f0b...`). The saved real-label runs were executed on this Mac on 2026-11-05 (CPU device in `oof_abmil.json`), after the XPS embeddings. The reconstruction `provenance/executed_train_mil.py` hashes to `d9120f0b...`, which equals the `source_sha256` recorded inside every `oof_*.json` at run time. A reconstruction that reproduces a digest recorded at run time is the original bytes, so I accept it as verified.
  - The XPS run's own MIL output was a random-patient-fold shuffled-label run (the archived `oof_abmil_perm0.csv`); it differs from the repo's site-fold `oof_abmil_perm0.csv` (diff non-empty). The repo's site-fold null was re-run on 2026-11-05.
  - HEAD adds a pinned revision (`ENCODER_REVISION = 2ae989a9...`) and weight-hash recording in `hne_pipeline/03_extract_embeddings.py` lines 38-48, but README of the run states these future extraction changes have not been exercised on a real SVS/GPU. I confirmed this is consistent: no bag on disk has those attributes.
- Consequence: the encoder weights, the numerical precision, and the exact library versions used for the 510 bags are unknown. The H1 result describes "whatever the HF default Phikon-v2 was on 2026-11-04".
- Remedy: record as a permanent limitation. If the identity of the checkpoint matters, re-embed a small random subset (for example 20 bags, which exist as raw slides on the mounted drive) with the pinned revision and compare to the stored vectors (cosine per tile); that checks drift without claiming the old provenance. 
- Local: the comparison is feasible (20 slides, CPU or MPS, a few GB working space); the HF weights are about 1.2 GB for ViT-L and require a download over the 200 MB rule, so this needs coordinator approval. Not attempted.

## D06 (HIGH). No independent image validation; the pretraining-exposure caveat is stated but cannot be tested here

- Where: `analysis_spec.json` ("encoder_pretraining_overlap: TCGA/CPTAC used in self-supervised pretraining; downstream internal CV only"), `CONTINUATION_REPORT.md` last paragraph.
- Evidence: the cohort is TCGA-KIRC only; site-held-out CV (verified sound, see section "Checked and sound") separates supervised training from testing but not the frozen encoder's pretraining exposure. I did not verify the Phikon-v2 pretraining corpus (literature agent owns it). No CPTAC or other image cohort is in the repo (CPTAC is used for RNA/protein only).
- Consequence: H1 supports "a mapping from frozen-encoder tile means to the RNA PT score generalizes across TCGA tissue source sites". It does not support "independent validation", "external validation", or "unseen by the encoder".
- Remedy: label all image results "internal, site-held-out". For independence the only options are a non-TCGA image cohort with RNA (not available locally) or an encoder demonstrably not pretrained on TCGA (would need a download of a model over the limit). Not locally fixable; document.

## D07 (HIGH). CPTAC external replication is thin and moved with preprocessing and a definition switch

- Where: `ccrcc_analysis/cptac_external.py` (`run_cox` line 53, `main` lines 91-117), `cptac_io.py`, `artifacts/cptac_external_report.md`.
- Evidence (recomputed from `cptac_external_table.csv`, `surv.py`): n=104 with complete covariates, 21 deaths, five estimated parameters, so 4.2 events per parameter. Adjusted no-FBP1 PT HR/SD 0.586 [0.347, 0.990], p = 0.0457 (reproduces the artifact); full PT 0.577, p = 0.0449; univariate p about 0.06 to 0.07; protein no-FBP1 adjusted HR 0.683 [0.397, 1.173], p = 0.167 (not significant). Schoenfeld PH p = 0.079 for the PT term. Time variable has a negative value (min -9 days), filtered by `os_time > 0`.
- What changed at HEAD: the pre-HEAD artifact (computed with normal-adjacent `.N` samples included in the z-scoring, bug B1 in AUDIT_2026-08-16.md) gave adjusted HR 0.702 [0.423, 1.164], p = 0.17. The fix in `cptac_io.py::tumor_rows` is correct and its test passes. After it, the primary p crosses 0.05 narrowly and the "primary" definition is switched from the 11-gene to the 10-gene score. The effect size barely moved (0.70 to 0.58); the interval is wide in both. So the correct statement is "direction and rough magnitude replicate with large uncertainty", not "significant external replication".
- CPTAC patient IDs are C3L/C3N, TCGA are TCGA-xx; no ID-level overlap (recomputed by inspecting ID prefixes). Sample-level biological overlap cannot be proven from the files.
- Also: the CPTAC HR is for the RNA score fit separately in each cohort (z-score within cohort); no coefficient transfer.
- Remedy: report as estimates with intervals, no p-value emphasis; add a Firth or penalized Cox as a check for sparse events; report the pre-fix artifact alongside.
- Local: yes.

## D08 (HIGH). Network-rewiring method evidence is weaker than the README says, and its recurring "silent shifters" are mostly immune genes

- Where: `methodology_benchmark/methodology.py`, `benchmark.py`; `ccrcc_analysis/artifacts/results_*.csv`; `silent_shifters_aggressiveness.csv`; README.md "Synthetic Ground-Truth Benchmark" and "TCGA aggressiveness contrasts".
- Evidence:
  - Benchmark re-run at HEAD (`benchmark.evaluate()`, 22 s): benchmark score 0.473, AUROC 0.8035, sensitivity 0.1426, null FPR 0.0166, DE-FCR 0.0028, composition FCR 0.0102; gates pass. README.md reports score 0.5684, sensitivity 0.3333, null 0.0230 (the pre-standardized-margin state, final row of `methodology_benchmark/results.tsv`). PROVENANCE.md has the HEAD values (0.017, 0.003, 0.010, AUROC 0.803). So at HEAD the silent-shifter call recovers about 14% of planted genes. A null result in survival or CPTAC from this detector is therefore weak evidence that no signal exists.
  - The benchmark was developed against fixed seeds with repeated inspection (README states this); it is not an untouched test.
  - README.md real-data table (grade 200/1200 rewired, 36 silent; stage 323/40; concordant 250/13; tumor vs normal 1099/8) does not match the CSVs on disk (grade 204/72, stage 170/57, concordant 190/36, tumor vs normal 1096/62; counted from the `rewired` and `silent_shifter` columns of `results_*.csv`). README also says only FPR3, SLC16A3, SNORD17 are called in all three contrasts; `silent_shifters_aggressiveness.csv` has 7 genes with recurrence 3: CYBB, CD163, FPR3, USH1C, ALPK2, BIRC7, NXPH4. CYBB and CD163 are myeloid markers, which points to immune-composition rather than gene-intrinsic rewiring (PCA with 3 components removed is a generic correction, not a composition model).
  - Grade/stage/concordant label permutation is not stratified by patient, site, or covariate.
- Remedy: update the README table from the CSVs; report sensitivity 0.14 as the method's power; add a bootstrap-over-samples or split-half stability of the silent-shifter list; test the recurrence list against a myeloid/immune gene set (hypergeometric).
- Local: yes (contrasts take minutes; the benchmark takes 22 s).

## D09 (MEDIUM). Averaged repeated-CV predictions treated as one independent prediction per patient

- Where: `hne_pipeline/train_mil.py` lines 266-280 (`totals / counts`), `evaluate.py` `h1_recovery`.
- Evidence (recomputed, `h1.py`): the headline rho 0.4789 is the Spearman of the mean over 5 repeats. Single-repeat rho: 0.476, 0.445, 0.452, 0.481, 0.458 (mean 0.462); stacked 2550 rows rho 0.461. Only 5 distinct site partitions exist across the 5 repeats (greedy size-balanced assignment with random tie-breaking, `cv.py` lines 8-37); the two largest sites BP (139) and B0 (105) are always their own single-site test fold, so 244 of 510 patients (48%) are tested by models trained on the same other-site pool in every repeat. Fold sizes 88 to 139.
- Consequence: averaging 5 models gives an ensemble prediction with slightly higher rho than any single fit; the effective number of independent fits is much smaller than 25. The ensemble estimate (0.479) is legitimate as the performance of the ensemble, but should be reported with the per-repeat range (0.445 to 0.481) and described as an ensemble.
- Remedy: report ensemble and mean single-repeat estimates; use a fold-structure that includes more distinct site groupings (leave-one-site-out for sites with at least 20 patients, which has 7 sites in the data).
- Local: the report change yes; leave-one-site-out re-training of the MIL on CPU is about 5 min per 25 fits in the saved run, so feasible.

## D10 (MEDIUM). Conditional intervals

- Where: `evaluate.py` `spearman_ci` (line 59) and `h2_beat_grade` bootstrap (lines 257-276).
- Evidence: the H1 interval resamples whole TSS sites from saved predictions: 0.410 to 0.539 (reproduced exactly). A plain patient-level bootstrap gives 0.413 to 0.546 (`h1.py`), so site clustering matters little here. Neither refits the model. H2 delta C resamples patients and refits only the Cox layer with fixed OOF image scores (as the report states).
- Consequence: intervals understate uncertainty in the MIL fit (initialization, tile draw, inner-validation site choice). The report labels them conditional, which is honest; headline sentences elsewhere (CONTINUATION_REPORT table) drop the qualifier from the cell text.
- Remedy: nested bootstrap is expensive; a feasible alternative is repeated site-split resampling of the full pipeline for the ridge comparator (about 0.1 s per fit, thousands of fits) and a smaller number (for example 30) of MIL refits to show seed variance.
- Local: ridge yes; MIL partly (each full 25-fit run was about 5 minutes on CPU in the saved metadata: `oof_abmil.json` elapsed 317 s).

## D11 (MEDIUM). Single-seed permutation diagnostic and a weak H1 gate

- Where: `train_mil.py` line 233, `evaluate.py` `null_section` (line 388) and gate at line 421.
- Evidence: the one shuffled-label run has rho = -0.111, CI (-0.214, -0.025), R2 = -0.011, n=510 (reproduced from `null_recovery.csv`). It does not estimate a null distribution. A permutation null for a cheap proxy (`permnull.py`: mean-pooled embeddings, standardized ridge with alpha 1e4, repeat-0 site folds, 200 label permutations) gives mean -0.017, SD 0.058, 2.5th to 97.5th percentile (-0.135, 0.091). The observed MIL null rho of -0.111 sits at about the 7th percentile of that ridge null, so it looks like chance; the real-label rho 0.46 to 0.49 is more than 8 null SDs above it. This is a proxy for the ridge pipeline only, with a fixed alpha I picked after seeing outer-fold results, so do not quote it as the MIL null.
- Consequence: the H1 gate ("lower 95% CI above 0") is passed by any positive association and by a negative-bias-free reference; it is not a test against the null expected from site-held-out CV. The gate does pass with a wide margin, so H1 is not in doubt.
- Remedy: 100 or more permuted MIL runs is about 5 s per fit times 25 fits times 100; rather use the ridge pipeline (the report shows MIL minus ridge delta rho 0.022, CI -0.013 to 0.065 so ridge is competitive) for an empirical null and p-value, and a handful of MIL permutations for confirmation.
- Local: yes.

## D12 (MEDIUM). H3: coupling of model outputs and a shared tissue source

- Where: `evaluate.py` `h3_coupling` (line 348), `runs/xps_2026-11-04_v1/h3_coupling.csv`, `train_mil.py` (`abmil-multi` shares one trunk).
- Evidence (recomputed from `oof_abmil-multi.csv`): PT~FAO RNA r = 0.7195, image r = 0.9163; PT~myeloid RNA -0.111, image -0.152; PT~EMT RNA -0.009, image +0.140 (sign flips, CI of the difference spans zero in the report). Per-head recovery: PT 0.487, EMT 0.419, FAO 0.313, myeloid 0.129. The FAO head's correlation with the RNA FAO label (0.313) is lower than its correlation with the image PT head (0.916), so most of the FAO output is the PT output. One shared trunk makes predicted heads collinear by construction; the report calls the coupling "amplified, not quantitatively reproduced", which is correct.
- Consequence: nothing in H3 tests whether the image preserves the molecular coupling; only that heads on one trunk are collinear. The RNA PT~FAO coupling itself (r = 0.72) is consistent with a shared normal-PT source (D02): no gene overlap exists between the sets (checked), but gene-pair correlations between the two sets average 0.43 (`modules.py` gene sets, TCGA cache).
- Remedy: train single-head models separately and compare coupling of independently trained predictions; add a negative control pair with no expected coupling.
- Local: yes (several minutes per head on CPU).

## D13 (MEDIUM). Multiplicity: declared families differ from what runs

- Where: ANALYSIS_PLAN.md vs code.
- Evidence:
  - Family A (`module_axes.py` line 88-90): BH over 16 tests as declared (8 axes by unadjusted/adjusted). The third column (adjusted for metabolic amplitude) carries p-values but is outside the family.
  - Family B (`bulk_module_test.py`): the plan says BH within the family; the script has no BH (grep finds none) and is not in `run_all.py`. Its report is still in `artifacts/bulk_module_report.md`.
  - `pt_state_classifier.py`, `published_signature_alignment.py`: no correction across the four-state Cox terms, amplitude table, mediation ladder; `therapeutic_axes.py` has family-wide BH (line 72).
  - `scrna_patient_level.py`: four modules reported with unadjusted exact p (section A); the plan says secondary modules are "descriptive", which is accurate, but README's headline picks the one that reaches the p-value floor.
  - H&E: three H2 purity variants plus seven named sensitivities plus H1 baselines, all uncorrected; the spec labels them exploratory.
  - The CPTAC replication p-values are uncorrected (declared).
- Remedy: add a single multiplicity table per family with the number of tests actually run; move amplitude-adjusted tests into the family or label them descriptive.
- Local: yes.

## D14 (MEDIUM). PT score provenance and the FBP1 control

- Where: `modules.py` line 20; `results/hne_pt_morphology/label_definitions.json`; `freeze_hne_labels.py`.
- Evidence:
  - Genes (10 in the frozen label): LRP2, CDHR5, SLC22A5, GATM, GLYAT, MIOX, CUBN, SLC34A1, ALDOB, PCK1. The commit `a220317` message says the module was "defined from the single-cell network-rewiring analysis"; `scrna_neighborhood.py` (commit `d9dcb5c`) hard-codes a 27-gene `PT_identity` set in `PROGRAMS`, and the list used in TCGA is an 11-gene subset (including FBP1) with no recorded selection rule. I find no TCGA or CPTAC outcome used to choose genes (the sequence in git is single-cell program, then bulk test in the next commit), but the selection is not documented, so "a priori" cannot be verified beyond commit order.
  - The reference data involved in definition: GSE159115 normal PT-A cells versus tumor cells (7 tumor patients, 3 normal donors). TCGA-KIRC and CPTAC are therefore independent of gene selection. The H&E study uses TCGA patients both for the label and the CV; there is no data-dependent label construction from the evaluation images.
  - Full 11-gene vs no-FBP1 scores: Pearson r = 0.9966 (`rna_purity_report.md`); HR 0.635 vs 0.637 (recomputed). Removing one of eleven highly correlated genes (within-set mean r about 0.55 across the ten) tests nothing about FBP1-specific circularity. The set is dominated by gluconeogenic and amino-acid-handling PT enzymes (FBP1, PCK1, ALDOB, GATM, GLYAT), so "PT identity" is closer to "PT metabolic program".
  - Label reproduction: recomputing `module_score` on `tcga_module_expr.csv` for PT no-FBP1, FAO, EMT, myeloid gives max absolute difference 0.0 to the frozen file; frozen SHA-256 `c4d705b7...` matches `contracts.FROZEN_LABEL_SHA256`.
  - The per-gene z-scoring uses all 533 patients (see D25).
- Circularity check: PT (no FBP1) and FAO share no genes. PT/HIF/glycolysis/EMT/myeloid sets share no genes with PT either. Overlaps that exist: `hif_target` vs `vegf_ligand_hypoxia` share 7 of 9 genes (label correlation 0.961), `glycolysis` is a strict subset of `hypoxia_glycolysis`, and the angiogenesis, endothelial, and VEGF sets overlap on VEGFA/ANGPTL4/CD34/KDR/FLT1/PECAM1/TEK/ESM1.
- Remedy: sensitivity analyses with an independently published kidney-proximal-tubule signature (small gene-set tables are under the download limit), and with a PCA-based first component of the ten genes; rename to "PT differentiation (metabolic) score".
- Local: yes.

## D15 (MEDIUM). `module_axes.py`: algebraic tautology, self-inclusive covariate, overlapping family members

- Where: `module_axes.py` lines 29 (`AMPLITUDE_AXES`), 63 (`metabolic_amplitude`), 75-90.
- Evidence: immune and stromal adjusted partial correlations are +0.311 and -0.311 with identical q (7.5e-13) in `artifacts/module_axes_report.md`. Because the adjustment covariate is (z(immune) + z(stromal))/2, residualizing one component on the mean gives exactly the negative of the other. These count as two tests in the BH family and are one number. HEAD only renamed `purity_proxy` to `immune_stromal_infiltration_score`; the construction is unchanged. The amplitude covariate is the mean of seven z-scored axes that include `hif_target` and `glycolysis`; adjusting `hif_target` for it removes part of itself (partial correlation +0.473 to +0.162), so "glycolysis is mostly a metabolic-amplitude effect" (README sign audit) is not established by this test. mtor_stress moves from -0.035 to -0.571 after amplitude adjustment, a sign of the same mechanical effect (its genes overlap the amplitude axes via DDIT4 and SLC3A2).
- Remedy: remove the stromal row or the infiltration covariate; leave-axis-out amplitude; deduplicate gene sets; cluster the family (tests are not independent).
- Local: yes.

## D16 (MEDIUM). Four-state classifier is not a 2x2

- Where: `pt_state_classifier.py` lines 82-89; duplicated in `published_signature_alignment.py` lines 83-90.
- Evidence: PT-high tumors are split by VEGF-ligand, PT-low tumors by myeloid; medians are taken on the full cohort. Contrasts such as PThi_VEGFhi vs PTlo_MYELOIDhi differ on two axes. The artifact `pt_state_report.md` (2026-06-28) predates HEAD's changes.
- Remedy: either two continuous axes with interaction, or a true 2x2 on one secondary axis.
- Local: yes.

## D17 (MEDIUM). Stale artifacts and docs

Artifacts older than the code at HEAD (mtimes from `stat`, code changed in the HEAD commit on 2026-11-05):

| Artifact | mtime | Code that produces it | Status |
|---|---|---|---|
| `buttner_headtohead_report.md`, `_table.csv` | 2026-06-28 12:01 | `buttner_headtohead.py` (changed 2026-11-05) | stale (older infiltration covariate name; n=529 events 173) |
| `pt_state_report.md`, `pt_state_table.csv` | 2026-06-28 23:00 | `pt_state_classifier.py` (changed 2026-11-05) | stale |
| `bulk_module_report.md`, `bulk_module_scores.csv` | 2026-06-26 | `bulk_module_test.py` (orphan) | superseded; reports HR 0.81 for hypoxia_glycolysis (counter to literature) |
| `survival_report.txt`, `survival_table.csv` | 2026-06-26 | `survival_analysis.py` (legacy) | superseded; `survival_table.csv` is still the clinical input to `survival_full.py` |
| `silent_shifters_aggressiveness.csv` | 2026-06-28 | `aggregate_aggressiveness.py` | current |
| `scrna_patient_level_*` | 2026-06-26 | `scrna_patient_level.py` | current but see D01 |
| `classifier_states_*` | 2026-07-01 | `classifier_states.py` | not in run_all |
| `module_axes*`, `therapeutic_axes*`, `published_alignment_report.md`, `survival_full*`, `cptac_external*` | 2026-11-05 10:14 to 10:48 | regenerated at HEAD | current |

Documents disagreeing with the files on disk:
- README.md benchmark table and TCGA contrast table (D08).
- README.md status box: "bulk PT HR 0.64 ... survives FBP1 + HIF/glycolysis" and PROVENANCE.md "Headline result ... n=529, 173 events: HR 0.644 [0.554, 0.749], p=7.5e-9, C 0.745 to 0.759, PH-valid (Schoenfeld p=0.30)". HEAD's primary is n=483, 164 events, HR 0.637 [0.551, 0.736], p=1.1e-9, with PH violations for stage (p=0.001) and purity (p=0.04) (`survival_full_report.md`).
- The pre-HEAD `cptac_external_report.md` reported PT protein-module coherence +0.790 (computed with `.N` samples in the z-scoring); the HEAD artifact gives +0.395, which matches the value in README.md and `cptac_pt_validate.py`. The +0.790 should be treated as a contaminated number wherever it still appears (PROJECT_REPORT_2026-08-24.md was written against the older artifact; I did not search it exhaustively).
- `module_axes_report.md` previously claimed `pt_no_fbp1` is used in survival; HEAD rewrote the sentence (AUDIT B4 fixed).
- AUDIT_2026-08-16.md item status at HEAD (checked against code): fixed: B1 (CPTAC `.N` filter), B4 (artifact claim), `train_mil.py` bag-size mismatch and early stopping (B5), Fuhrman/infiltration terminology. Not fixed: A1 (HIF/glycolysis overlap in BH family), A3 (immune/stromal tautology, D15), A4b (`spearman_to_ref` ties, `buttner_headtohead.py` lines 36-37 still double `argsort`), A5 (self-adjustment, D15), A7 second half (symbol-collapse counting at `modules.py` line 116), B2 (D01), B3 (D16), bh() duplicated in four files.
- Remedy: regenerate or label as superseded; add an artifact manifest listing generating commit and input hashes.
- Local: yes.

## D18 (MEDIUM). Buttner head-to-head

- Where: `ccrcc_analysis/buttner_headtohead.py` lines 34-57; `artifacts/buttner_headtohead_report.md`.
- Evidence: the score is the Spearman similarity of each tumor to the mean adjacent-normal profile (`ref = Xn.mean(0)`), which is a normal-tissue-similarity estimator and so is subject to the D02 confound in the same direction as PT. "PT module added over Buttner: +0.0041 [-0.0206, +0.0176]" is an absence of evidence; project_summary.tex calls them "statistically equivalent" without a TOST or equivalence margin on delta C. `spearman_to_ref` ranks with `argsort().argsort()` which gives distinct ranks to ties; the comment "ties ok at G~2e4" is wrong for log2(TPM+1) with many zeros. The artifact is stale (D17).
- Remedy: `scipy.stats.rankdata`; state "no detectable difference, interval X" instead of "equivalent"; add an equivalence bound if the claim is wanted.
- Local: yes.

## D19 (MEDIUM). Single-cell inference at 7 tumors vs 3 donors

- Where: `scrna_patient_level.py` section A (lines 108-150).
- Evidence (recomputed, `sc.py`): reproduces the glycolysis row exactly (normal 0.082, malignant 0.236, k 7/7, exact p 0.0083, P(M>N) 1.00) and PT_identity (0.153 vs 0.196, 1/7, p 0.1917). 7 vs 3 has 120 outcomes, so p = 0.0083 is the floor. SS_2017 and SS_2022 are in both groups (paired) but the unpaired test treats them as independent. Cells per unit range 192 to 3443 (malignant) and 553 to 719 (normal); mean |r| has a positive finite-sample bias of order sqrt(2/(pi n)), larger for small n. Control: subsampling every unit to 190 cells (50 repetitions) gives glycolysis malignant 0.241 vs normal 0.099, median exact p 0.0125; PT 0.206 vs 0.162, median p 0.133. So the glycolysis finding is not a cell-count artifact. Depth differs strongly (normal donors mean UMI 1945 and 2709 vs malignant 4532 to 17491; SS_2022 normal is 7152); only linear regression on log-UMI, genes, MT, ribosomal fraction is applied. Only 10 of 21 glycolysis genes and 16 of 27 PT genes are inside the top-800 variance panel.
- What can be concluded at this size: the 10-gene glycolysis module is more internally correlated in tumor cells than in normal PT cells in 7/7 tumors, with an effect that is also visible within donor (SS_2017 +0.052, SS_2022 +0.305). That is a descriptive, module-level statement about cells from 7 individuals. It is not a test of rewiring, a population-level claim, or specific to a network mechanism (a mean-expression and state shift raises within-module correlation too). Nothing can be said about individual genes. PT_identity coordination: not supported (1/7). Per-patient comparisons would need more than 3 donors.
- Remedy: label as descriptive; use a within-patient pseudobulk or a patient-level mixed model; add donors only if more data exist (GSE159115 has more donors, but filtering to ccRCC and PT-A leaves these; other datasets would need a download).
- Local: yes.

## D20 (MEDIUM). ABSOLUTE complete-case selection and purity PH

- Where: `survival_full.py` lines 132-160; `purity.py`.
- Evidence (recomputed, `surv.py`): the 35 TCGA-KIRC patients with missing ABSOLUTE (of 533; 46 dropped from 529 survival patients) have PT mean -0.45 vs +0.03 in those with ABSOLUTE; event rate 0.20 vs 0.34. So missingness is informative. HR without any purity covariate (n=518, 171 events) 0.648 and with the infiltration score 0.650, with ABSOLUTE 0.637: the effect is stable. `purity_absolute` violates PH (p = 0.040) and is entered linearly; the stage-stratified model is only stratified on stage. 170 RNA-patient ABSOLUTE estimates are matched by sample type only (no vial barcode); strict-vial sensitivity HR 0.659 [0.539, 0.806], n=316, 84 events.
- Remedy: report with and without ABSOLUTE; stratify or spline the purity term; multiple imputation not needed given stability.
- Local: yes.

## D21 (MEDIUM). Tile sampling and QC for the 510 bags

- Where: XPS `wsi_tiling.py` (`tissue_grid`, `sample_tiles`), `embedding_log.tsv`.
- Evidence: tiles are 448 px at level 0 (about 0.5 microns per pixel after 2x downsampling) from a thumbnail-saturation mask (`saturation > max(15, mean*0.5)`, red above green, not black), then 1000 chosen at random without tumor or artifact selection. The minimum tissue-grid count is 1304 tiles, the mean 17,441, so the sampled fraction ranges from about 77% to a few percent. All 510 have exactly 1000 tiles. The mask threshold is relative to the slide's mean saturation, so pale clear-cell regions may be under-sampled on some slides (the raw-slide pilot found clear cytoplasm triggers foreground flags; `MOUNTED_ANALYSIS_REPORT.md`: 5.4% low-foreground flag in 1416 tiles; not extrapolated). Bags include benign kidney, stroma, necrosis, and any non-flagged artifact, which is both a D02 issue and a representativeness issue.
- Evidence the artifact effect is small (not recomputed by me): the GrandQC-filtered paired sensitivity on 76 patients gives rho 0.455 vs 0.450, difference -0.005 [-0.025, +0.019] (report figure only).
- Remedy: none needed for the existing run beyond documentation; a tumor-focused sampling variant requires annotation or a segmentation model (D02).
- Local: documentation only.

## D22 (MEDIUM). Test coverage

- Evidence: 78 tests pass (`pytest -q tests hne_pipeline/tests ccrcc_analysis/tests`: 14 contracts, 7 annotation sampling, 7 raw QC, 35 slide annotations, 15 renal texture). `ccrcc_analysis/tests/` is empty; `hne_pipeline/tests/smoke_test.py` is a synthetic end-to-end script not collected by pytest (passes: its saved output says ALL PASS). `tests/test_silent_shifters.py`, `test_stability_test.py`, `test_tubulointerstitial_state.py` and `walkthrough.md` were deleted in commit `01bd9a6`. No tests cover `methodology.py`, `survival_full.py`, `cptac_external.py`, `scrna_patient_level.py`, `cv.py`'s leakage assertion (apart from the smoke script), or `evaluate.py`.
- Consequence: bugs such as D01 and D15 were never in a test's reach.
- Remedy: tests for leave-self-out reference, fold leakage, Cox on a planted effect, CPTAC `.N` filtering end to end.
- Local: yes.

## D23 (MEDIUM). Run provenance and runner coverage

- Where: `run_all.py` `STEPS` (lines 41-77).
- Evidence: the only archived run, `results/run_2026-07-01_184250/`, contains one step (`ligand_receptor`, 14.6 s) and `git_commit: null`. Not covered by `run_all.py`: `bulk_module_test`, `purity.py`/`purity_analysis.py`, `freeze_hne_labels.py`, `scrna_coordination_timing.py`, `scrna_neighborhood.py`, `analyze_scrna.py`, `analyze_mutation_contrast.py`, `mutation_specificity.py`, `cptac_validate.py`, `cptac_pt_validate.py`, `classifier_states.py`, and the whole `hne_pipeline`. `survival_analysis.py` (legacy, superseded) is still in `STEPS`. `results/coordination_timing_2026-07-01/` is a manual copy.
- Remedy: add the H&E commands to a run manifest (hne_pipeline/README.md already lists them); remove the legacy step or flag it; write a git hash.
- Local: yes.

## D24 (MEDIUM). Measurement limits for the proposed hypoxia investigation (information for opus_f)

- Evidence: `hif_target` (11 genes) and `vegf_ligand_hypoxia` (9 genes) share 7 genes and correlate 0.961 as frozen labels, so they are one axis for practical purposes. `glycolysis` is a subset of `hypoxia_glycolysis`. No HIF-1 vs HIF-2 split, no VHL copy-number or promoter methylation (the mutation contrast uses nonsilent WXS calls only, `analyze_mutation_contrast.py` lines 17-22), no Hallmark Hypoxia or published HIF metagene sensitivity. PT and HIF target score correlate +0.48 (module_axes) and +0.16 after the amplitude covariate; the amplitude covariate itself includes HIF targets (D15). The H&E image heads recover hif_target with rho 0.27 and vegf_ligand_hypoxia 0.34 (CIs above zero), but those come from the multi-head model and are not independent of the PT head. Immune characteristics: bulk RNA modules only; no deconvolution, no spatial data in the repo.
- Local: the analyses are feasible with TCGA/CPTAC RNA and the stored OOF predictions; gene-set tables from MSigDB are small downloads.

## D25 (LOW). Label standardization uses the whole cohort

- Where: `modules.py::module_score` (line 127): per-gene z-score across all 533 patients before averaging.
- Evidence: test-fold labels depend on training-fold gene means and SDs (a linear transformation of each gene). It is the usual transductive normalization, with no outcome information; the effect on Spearman is small. Recorded because the master prompt asks about normalization leakage.
- Remedy: none required; or recompute z-scores within training folds.

## D26 (LOW). Cohort selection

- Where: `hne_pipeline/01_gdc_manifest.py`; `data/pathology/gdc_tcga_kirc/README.md`.
- Evidence: the manifest is the RNA-overlap patients who have exactly one primary-tumor DX slide (510 patients; 509 DX1 and one DX2; one slide per patient so no multi-slide leakage). The other 23 of the 533 RNA patients (15 are site CW, the rest from BP, MM, CJ, MW, B0) have no eligible slide. They do not differ detectably in PT (Mann-Whitney p = 0.25; mean -0.008 included vs +0.168 excluded), age, or stage; event rates 33% vs 26% (not tested; n=23). The rule depends on GDC slide availability and slide count, not on anything downstream. Site CW is entirely absent.
- Status: sound with a note.

## D27 (LOW). Blinding materials committed

- Where: `results/hne_pt_morphology/runs/raw_slides_2026-11-05/annotation_methodology/review_packet_v1/owner_only/` (`owner_key.csv`, `metadata/R001..R025.json`) are tracked in git; `packet_receipt.json` says aliases are hardlinks and "embedded slide metadata can reveal TCGA identity".
- Consequence: reviewer blinding is only as good as separation of the owner directory from the reviewer packet; the repo's own receipt states this. Mild.

## D28 (LOW). Small items

- `hne_pipeline/evaluate.py` line 165 `h1_beyond_covariates` is never called. I computed it (in-sample residualization on grade4, stage4, site one-hot, ABSOLUTE with missing-value indicators): rho = 0.467 (site-bootstrap interval 0.391 to 0.532, B=300), so the image-RNA association is little changed by removing linear effects of those covariates. This is my number, not in the repo outputs.
- STUDY_PLAN.md says "ISUP grade"; the data are TCGA Fuhrman G1 to G4 (the HEAD diff renamed terms in code, not in the plan).
- `analysis_covariates.csv` `tss_group` pools 9 small sites as "other" (MIN_SITE_PATIENTS = 30) and is used as the site stratum in one Cox sensitivity ("stratified by site"), creating one artificial stratum. CV uses the original TSS codes (verified).
- Four duplicate `bh()` implementations (`module_axes.py:38`, `therapeutic_axes.py:34`, `cptac_validate.py`, `ligand_receptor_pt_myeloid.py`), a second `methodology.bh_fdr`.

## D29 (LOW). TOST margin

- `methodology.py` lines 20-24: `EQUIV_SESOI = 0.30` (standardized, per assay), `EQUIV_ALPHA = 0.05`, `EQUIV_MULTIPLICITY = "none"`; the call uses raw TOST p-values; `equiv_qvalue` is reported. The margin is not derived from biology. This is documented; it drives the silent-shifter counts (D08) but not the PT axis conclusions.

---

## Checked and sound (with what I checked)

1. Site-held-out CV has no site or patient crossing a fold. Verified from `cv_assignments.csv` (2550 rows = 510 patients x 5 repeats): maximum folds per site per repeat = 1, maximum sites per patient = 1, each patient appears once per repeat, 18 sites. `cv.py::assert_no_leakage` asserts the same and `train_mil.py` calls it. Inner early-stopping validation also holds out whole sites (`cv.py::inner_holdout`, `train_mil.py` lines 94-97).
2. Training-fold-only transforms: target standardization uses the inner training set only (`train_mil.py` line 95 `mean, sd = ...Y[inner]`); ridge baselines fit scalers and spline knots in the training fold (`evaluate.py` lines 134-150).
3. Test-time bag sampling matches training (BAG_TILES = 500 both; 4 test draws averaged), unlike the earlier version flagged in AUDIT B5.
4. One slide per patient: 510 unique patients in the manifest and the bags (509 DX1, one DX2); no patient appears twice.
5. H1 headline reproduced from `oof_abmil.csv` to all printed digits: Spearman 0.4789, site-cluster bootstrap CI (0.4103, 0.5390), R2 0.2408, n=510. Per-fold rho ranges 0.409 to 0.580 over 25 folds; within-site rho 0.52 to 0.75 for the seven sites with at least 24 patients (A3 0.53, AK 0.75, B0 0.52, B8 0.62, BP 0.54, CJ 0.58, CZ 0.58), so the association is not a between-site effect. Dropping BP, B0, or both changes rho to 0.477, 0.463, 0.460.
6. The frozen label file's hash matches the code constant, and the labels reproduce exactly from the expression cache (D14).
7. The executed training source is byte-verified by hash (D05).
8. TCGA duplicate samples: one primary tumor per patient (533 tumors, 72 normals); no duplicate patient in `survival_full_table.csv`.
9. Survival Cox fits: recomputed M3 (HR 0.637 [0.551, 0.736], n=483, 164 events, C 0.751), M3b (0.635), M5 (PT HR 0.637 [0.492, 0.825] within the PT+HIF+FBP1 model; this one is a within-module contrast), reproduced to three decimals. Schoenfeld tests are present; stage violation handled with a stage-stratified model (HR 0.655). Fits use convergence warnings as errors (`fit_cox`).
10. CPTAC `.N` normal-adjacent rows are now excluded before scoring (`cptac_io.py`, tested in `test_contracts.py`); I confirmed `transcriptomics.csv` has 110 tumors and 75 `.N` rows, and the corrected CPTAC PT HR is reproduced.
11. TCGA vs CPTAC patient independence at the identifier level: CPTAC IDs are C3L/C3N, no TCGA barcodes.
12. The selection of the 510 slides does not depend on PT, survival, or any downstream variable (D26).
13. The glycolysis coordination difference is not a cell-count artifact (D19).
14. The permuted-label real-label separation: the saved ridge pipeline's real rho 0.457 versus a permutation null of SD about 0.06 (D11).
15. Embedding structure of the 510 bags (510,000 finite float32 vectors, 1024-d, 1000 tiles each, unique non-negative coordinates, manifest UUID agreement) was verified by the repo's own `audit_embeddings.py`; I spot-read one bag and read the audit JSON, I did not re-audit all 510 files.
16. The honest status language in `CONTINUATION_REPORT.md` ("retrospective continuation", "conditional site-bootstrap", "exact-slide purity unavailable") matches the files on disk.

## Reproduced vs not attempted

Reproduced (my own computation from saved outputs):
- H1 Spearman, CI, R2, per-repeat, per-fold, per-site, leave-site-out; CV leakage checks.
- H2 image HR 0.654 (n=464, 160 events), RNA HR 0.637, joint model, LR p; TCGA M3, M3b, M5; stage-stratification not re-run.
- CPTAC adjusted Cox for no-FBP1 RNA (0.586, p 0.0457), full PT (0.577), protein (0.683).
- Frozen label equality; PT~FAO r; gene-set overlaps.
- Benchmark at HEAD (all gates).
- Single-cell glycolysis and PT coordination (exact values), matched-cell control, 491/800 and 0/800.
- H3 correlations.
- Selection of 510 vs 23.
- Ridge permutation proxy.

Not attempted:
- Re-running TCGA contrasts (`analyze_contrast.py`) or mutation contrasts; counts were read from saved CSVs only.
- Re-running `scrna_coordination_timing.py`, ligand-receptor analysis, BootStrap OOB C-index gain figures, purity bootstrap R2 intervals, GrandQC/CTM/annotation analyses, `retained_cohort_analysis.py`.
- Re-fitting any MIL model.
- Building tables from raw TPM (`prep_ccrcc.py` not re-run).
- Verification of the Phikon-v2 pretraining corpus, model card, or any literature claim.
- Verifying the ZIP SHA-256 myself (the coordinator recomputed it; I relied on it).
- The mounted drive `/Volumes/DATA` contents (listed as present; not read).
