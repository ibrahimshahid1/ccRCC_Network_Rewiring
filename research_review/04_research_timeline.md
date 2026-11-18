# 04 Research timeline and narrative reconstruction (sonnet_a)

Audit date 2026-11-05. Sources: `git log` (commit times; the early commits are UTC, later ones -04:00 or -05:00), file mtimes (local time, EST), commit messages, and the documents named in each row. Where a date is inferred from an mtime or from a document header rather than a commit, I say so. I reconstruct only what the code and outputs support; where documents and outputs disagree I report that.

## 1. Timeline

| Date | Event | Evidence |
|---|---|---|
| 2025-12-15 to 2026-05-22 | Predecessor project `RRRM2_Kidney_Transcriptome`: spaceflight kidney transcriptome, deconvolution (TMS/Chen MuSiC, DCT subtypes), node2vec and LIONESS network embeddings at n=5 per cell. Its own conclusion: network layer is hypothesis-generating annotation. | git log (`8ecb817` through `125e2a2`); `writeup/scope_report.tex` section 1 |
| 2026-05-23 | Harness built: synthetic planted-truth simulator (`12da22e`), `benchmark.py` + `methodology.py` + `program.md` (`5c3f9df`), autoresearch iterations 1 to 4 (`8a54dd9`, `8d81a83`, `a034764`). TCGA-KIRC and CPTAC downloaders (`eef0577`). First real contrasts: stage and tumor/normal (`f1811f5`), grade/stage/concordant with symbols (`9f80007`). | git log |
| 2026-05-23 | Network results come back negative: CPTAC "silent shifters do not translate to protein/phospho" (`2b25171`); legacy network score "has no prognostic value" in TCGA survival (`9975435`). LaTeX scope report (`4b484a2`). | commit messages; `survival_report.txt` |
| 2026-05-23 to 24 | Pivot to driver-mutation rewiring (`fa9e3c2`). VHL hypoxia enrichment found to be a DE-filter power artifact (`898cf61`). Harness reframed as the contribution (`d1e79be`). Silent-shifter redefined with TOST and composition gate (`9fb7440`), PCA k=1 then k=3 (`aba272c`, `73570bb`). Deconvolution and bMIND-style variants tested; none beat residualization (`88f7898`, `bdfc7b6`). | commit messages; `methodology_benchmark/results.tsv` |
| 2026-05-24 (UTC 09:54 to 20:03) | Single-cell study design memo (`05cc7f9`); GSE159115 fetched (`9084c90`); first scRNA rewiring labelled "confounded" (`62a60e4`), technical-covariate adjustment (`c4d5778`, `3d8c3c2`); neighbourhood biology (`d9dcb5c`): glycolysis coordination higher in malignant cells in 7/7 patients, PT-identity neighbourhood dissolution described. | commit messages |
| 2026-05-24 19:57 | **The PT module is defined from the single-cell network analysis and tested in TCGA bulk the same day** (`a220317`): PT-identity HR 0.66/SD univariate, 0.64 after clinical and purity proxy, p=1e-8, C-index 0.745 to 0.759; hypoxia-glycolysis weak. This is the first look at the PT module's outcome association. | commit message; `bulk_module_test.py` at that commit |
| 2026-05-24 20:02 | CPTAC protein check of the PT module (`ce3b99f`): coherence +0.395; grade association p=0.34 ("honest verdict": underpowered). | commit message |
| 2026-06-12 | Repository re-created (`6e3ea7a` "initial", `1928c16`, `c770d96`). | git log |
| 2026-06-26 (mtimes 10:45 to 13:31) | Remediation of ten known violations: patient-level single-cell inference (`scrna_patient_level.py`), one tumor per patient (538 to 533), standardized TOST margin, BH on equivalence, panel-split control, PH diagnostics, CPTAC external replication, family-wise multiplicity plan. README and ANALYSIS_PLAN written around this. | artifact mtimes; README resolution log. Not committed until `01bd9a6`. |
| 2026-06-28 to 06-30 | Buttner head-to-head (06-28 12:01); therapeutic-axis mapping; four-state classifier (23:00); `RESEARCH_EXTENSIONS.md`; sign audit (06-30) rejects "PT-low = HIF/glycolytic". | mtimes; README status box |
| 2026-06 (undated) | `network_information_bound.tex`: network statistics cannot carry more information than X. | file header "June 2026" |
| 2026-07-01 | Classifier states, coordination-timing test (negative), tumor-to-myeloid LR analysis; `IMMOTION_DATA_ACCESS.md`; archived run `results/run_2026-07-01_184250/` (single step). | mtimes; run metadata |
| 2026-07-02 | H&E study plan written and RNA labels frozen "before any image is touched" (`label_definitions.json` `created_utc 2026-07-02T02:51Z`; `STUDY_PLAN.md`). The study's stated rationale: an image is not a function of the RNA matrix, so it is the first independent information channel. | `results/hne_pt_morphology/` |
| 2026-07-17 | Commit `01bd9a6` consolidates the remediation: docs, analysis scripts, artifacts; deletes old tests and `walkthrough.md`; moves superseded outputs to `artifacts/legacy/`. | git |
| 2026-08-16, 08-24 (document dates) | Internal critique (`AUDIT_2026-08-16.md`) and technical report (`PROJECT_REPORT_2026-08-24.md`); first committed at HEAD. | file headers |
| 2026-11-04 05:55 to 08:13 | Embedding run on the XPS 15: 510 of 510 bags, 264 embedded in this run (about 240 per hour), 49 download retries; archived shuffled-label MIL run with random patient folds. | `xps/spool/download_log.txt`; `embedding_log.tsv` |
| 2026-11-05 ~09:50 to 10:49 (EST) | ZIP imported and hash-recorded; run specification written at 10:01 (after inspecting the archived null, before any real-label prediction); ridge 10:02, site-fold null 10:07, primary MIL 10:13, six-head MIL 10:20; CPTAC loader fix and rerun of axes/survival/CPTAC 10:14 to 10:48; evaluation 10:33; report 10:36; sensitivities added after seeing main OOF results (`analysis_decisions.json`, 10:48). | file mtimes; `analysis_spec.json` (`created_utc 15:01Z`) |
| 2026-11-05 12:17 to 13:44 | Raw-slide mounted-drive QC: 197 of 510 slides on `/Volumes/DATA`; GrandQC masks; 76-case artifact sensitivity; annotation packet templates (no labels). | `MOUNTED_ANALYSIS_REPORT.md`; `packet_receipt.json` |
| 2026-11-05 14:14 | HEAD `e9af89c`: "Implementation of H&E Image Pipeline". | git |

## 2. What the repository currently establishes (items 1 to 8 of the brief)

The statements below are limited to what files on disk support.

### 2.1 Molecular identity and proximal-tubule differentiation

- The "PT identity" score is the mean of ten gene-wise z-scored log2 TPM values (LRP2, CDHR5, SLC22A5, GATM, GLYAT, MIOX, CUBN, SLC34A1, ALDOB, PCK1; plus FBP1 in the 11-gene version). The set is hand-curated, defined from a GSE159115 normal-PT vs tumor-cell comparison (commit message `a220317`), not from TCGA or CPTAC outcomes as far as git shows. Gene selection did not use H&E images or any evaluation patient.
- It is a metabolic (gluconeogenic and transporter) program of normal proximal tubule. In TCGA the score is lower in high grade and high stage (p=2e-5 and 6e-5 in the orphaned `bulk_module_report.md`), and more PT-like tumors survive longer (HR 0.637/SD [0.551, 0.736], n=483, 164 events; recomputed).
- What it measures is not isolated. Benign proximal tubule in the sampled tissue would raise the score; the DNA-based purity estimates explain almost none of it linearly (R2 0.004) and a spline explains about 7% in cross-validation; CPTAC adjacent normals sit about 9 tumor SDs higher; a modest admixture fraction (SD ~0.11 under a linear mixing bound) would suffice to produce the observed tumor-to-tumor variation (D02). The repo cannot tell differentiation from admixture.

### 2.2 FAO and metabolic programs

- PT~FAO is the strongest correlation (TCGA r=0.725, partial 0.717; CPTAC tumors 0.76), with no shared genes. PT~HIF target +0.48, glycolysis +0.43, angiogenesis +0.47 (positive, not negative). After a "metabolic amplitude" covariate the glycolysis and HIF correlations shrink to about zero or +0.16, but the covariate contains those axes (D15), so the amplitude interpretation is unproven. The old "PT-low = HIF/glycolytic" story is rejected by the data in the repo (README sign audit): PT-high tumors express more HIF targets and glycolysis genes, a sign reversal of what the single-cell narrative predicted.
- FAO and PT share a normal-kidney source and are both reduced in tumors; this alone predicts the correlation.

### 2.3 Myeloid and immune associations

- PT~myeloid inflammation r=-0.13 (labels), -0.20 partial (TCGA), -0.32 to -0.39 in CPTAC RNA (p<1e-3, n=109), the one PT axis that replicates in a second cohort with a significant p-value. PT~EMT -0.02 in the frozen labels, -0.22 adjusted. PT~T-effector, endothelial: not replicated in CPTAC. All are bulk module correlations, which mix cell fractions and programs; there is no deconvolution, and the single-cell ligand-receptor analysis (n=7) is hypothesis-generating.

### 2.4 Tumor morphology

- A frozen-encoder (Phikon-v2) mean/attention embedding of 1000 random tissue tiles predicts the RNA PT score with Spearman 0.479 (site-cluster CI 0.410 to 0.539; per-repeat 0.445 to 0.481; R2 0.24) under site-held-out CV (18 TSS sites), above grade, stage, site and ABSOLUTE baselines combined (rho 0.277), and within seven large sites (0.52 to 0.75). Attention MIL beats mean-pool ridge by +0.022 (CI -0.013 to +0.065) so the extra model adds no clear value. Tissue source: TCGA only; encoder pretraining overlap with TCGA is asserted by the repo and unverified by me. Whether the image model reads tumor differentiation, benign kidney, or grade-correlated texture is not resolved: exact-slide annotations do not exist.

### 2.5 Survival

- TCGA: PT differentiation HR 0.637 (n=483); stable to purity covariate choice; stage violates PH (handled by stratification: HR 0.655); OOB delta C +0.0205 [-0.0144, +0.0461], so the discrimination gain over clinical+ABSOLUTE is uncertain. CPTAC: HR 0.586 [0.347, 0.990], 21 events (D07). Image-based: HR 0.654 (n=464); delta C +0.0199 [-0.0218, +0.0447]; adds to RNA PT (HR 0.793, p=0.019, my computation). 

### 2.6 Patient-level single-cell findings

- 7 tumor patients and 3 normal donors (two donors contribute both). Glycolysis-module coordination is higher in malignant cells in all 7 (exact p=0.0083, the floor); PT coordination is not (1/7). The patient-level per-gene "491/800 rewired" claim is an artifact of the reference (0/800 with leave-self-out; D01). What can be concluded at this size: a descriptive, module-level difference for these seven tumors. No gene-level or population-level conclusion.

### 2.7 Network-specific hypotheses investigated

See section 3.

### 2.8 Why the project shifted toward differentiation and morphology

The documents say: co-expression network statistics are deterministic functions of the expression matrix (`network_information_bound.tex`) and empirically added nothing (silent shifters not prognostic, no CPTAC translation, PT coordination adds no C-index gain), while the PT-low/myeloid/EMT continuum was already known in the literature (STUDY_PLAN section 1). H&E is the first channel that is not a function of the RNA matrix. The outputs support the first half of that story (the network layer was null where tested). The second half (that the PT axis is the right target) rests on a result first obtained on 2026-05-24 without a pre-specification (D03). The move to H&E was therefore a post hoc decision driven by a strong exploratory association, not a test-driven hypothesis refinement; the H&E study itself, by contrast, did carry a dated spec before real predictions (partially honest: the spec was written after the archived null was seen and sensitivity analyses were added after results).

## 3. The network hypothesis

### 3.1 The precise hypothesis

Stated across `README.md`, `writeup/scope_report.tex` and `writeup/project_summary.tex`:

> A "silent shifter" is a gene whose co-expression neighbourhood differs between two conditions (rewiring q <= 0.10 on the sum of absolute Fisher-z edge changes over a shared top-120 correlation skeleton) while its mean expression is positively shown to be practically equivalent (TOST, margin 0.30 SD, p <= 0.05). The program asked whether (i) such genes distinguish ccRCC aggressiveness (grade, stage), driver status, or malignant transformation; (ii) they recur across contrasts and replicate in an independent omic layer (CPTAC protein/phospho); (iii) a network score built from them, or a per-patient network coordination score of the PT/glycolysis modules, predicts overall survival beyond clinical variables and beyond the mean-expression module; and (iv) coordination changes precede mean-level changes along the PT to malignant transition.

### 3.2 Evidence by sub-hypothesis

| Sub-hypothesis | Test and result | Verdict | Why this word |
|---|---|---|---|
| (i) bulk silent shifters mark aggressiveness | Contrasts give 72/57/36 silent shifters (grade/stage/concordant) among 1200 genes; 7 genes recur in all three: CYBB, CD163, FPR3, USH1C, ALPK2, BIRC7, NXPH4 (two are myeloid markers). Project's own summary: "collapses under purity adjustment; driver rewiring is a purity artifact". | UNSUPPORTED | No independent evidence that these are network phenomena rather than composition; detector sensitivity 0.14 at HEAD means failure to find structure is weak evidence of absence, so I do not say rejected. |
| (i') driver status | VHL/BAP1/SETD2 0 rewired, PBRM1 123/2 (legacy); VHL "enrichment" was a DE-filter artifact (`898cf61`). | UNSUPPORTED (legacy, no CNV) | Older method state; VHL status mismeasured without CNV. |
| (ii) replication in CPTAC | 60-gene set not enriched in grade-differential proteins/phosphosites. | UNSUPPORTED | Null for the legacy set; the current 7-gene recurrence set was never tested. |
| (iii) silent-shifter network score prognostic | Univariate HR 1.073 [0.952, 1.209], OOB gain +0.0036 [-0.0152, +0.0135]. | UNSUPPORTED | Null with CI including modest gains. |
| (iii') PT-module LIONESS coordination adds to mean | Adjusted alone HR 1.229 (p=0.003); with PT mean 0.870 [0.718, 1.055] p=0.16; OOB gain +0.0001 [-0.0133, +0.0079]; n=483, 164 events. | REJECTED for this operationalisation | An interval that excludes gains above about 0.008 C-index is informative; "rejected" applies only to this 10-gene module and this single-sample LIONESS estimator, and no formal equivalence margin was pre-set. |
| Single-cell: PT coordination loss | 1/7 malignant patients above the maximum normal donor, p=0.19. | UNSUPPORTED | Underpowered at 7 vs 3, but also point estimates are small (0.196 vs 0.153). |
| Single-cell: glycolysis coordination gain | 7/7, p=0.0083 (floor), 0.0125 with equal cell numbers, within-donor +0.052 and +0.305. | SUPPORTED as a descriptive observation | Not a rewiring test: raised within-module correlation can follow from a mean-expression or cell-state shift; 7 tumors only. |
| Single-cell: per-gene patient-level rewiring | 491/800 vs 0/800 with leave-self-out. | INVALID | D01. |
| (iv) coordination precedes level | Area +0.073, Null-B p=0.203, CI [-0.267, +0.325]. | INCONCLUSIVE | Wide interval, 11 units; the authors themselves call it "null/fragile". |
| Tumor-to-myeloid ligand-receptor | LGALS9-CD44 r=-0.94, q=0.085 (n=7). | UNTESTABLE at this n | 7 patients, a single pair under q 0.1 out of 26. |
| Information bound | Theory only. | Not an empirical test | It is correct as a population statement; the note itself concedes finite-sample efficiency and external variables as escape hatches. |

### 3.3 Overall classification

- The hypothesis that co-expression network rewiring provides a clinically or biologically distinct layer of ccRCC information: **unsupported**. Where tested, every prognostic or replication test was null. It is not formally "rejected" because the detector's simulated sensitivity is 14%, the benchmark is a development benchmark, and bulk composition cannot be separated from rewiring with the available adjustments.
- The narrower claim that per-patient PT-module coordination adds prognostic value over mean expression: **rejected** for the stated module and estimator.
- Network-level single-cell conclusions at 7 vs 3: **untestable** at gene or network level; only the glycolysis-module coordination difference survives, as a descriptive observation.
- Documents that disagree with outputs: README (stale benchmark and contrast tables; "calibrated 491/800"), `project_summary.tex` ("Rejected" for H1 on purity grounds, though the adjustment applied was PCA, not purity; "Buttner equivalent" without an equivalence test), PROVENANCE (stale headline Cox), `scope_report.tex` (historical).

## 4. Was the transition to differentiation/morphology hypothesis-driven, exploratory, or post hoc?

- The PT module itself was a priori in the sense that it came from a single-cell comparison before the TCGA bulk test, and no outcome-based gene selection is visible in git.
- The decision to make PT differentiation the project's central axis was post hoc: it followed the first, strong, unplanned TCGA result on 2026-05-24 and the string of null network results of 2026-05-23/24. ANALYSIS_PLAN.md describes it as "pre-specified" in a document first committed on 2026-07-17 (D03).
- The H&E study is the most disciplined part: labels frozen on 2026-07-02 with a SHA-256 enforced in code; a dated analysis spec before real predictions; explicit labels such as "retrospective continuation; not a signed or registered amendment"; unavailable analyses are reported as unavailable. It is nevertheless exploratory with respect to H2, because the primary purity-controlled H2 could not run.
- No analysis of a hypoxia-centred hypothesis exists in the repo; the data and gaps relevant to it are in the last section of `02_analysis_inventory.md` and D24.

## 5. Open contradictions between documents and outputs (for the manuscript author)

1. README "calibrated 491/800" vs recomputed 0/800 with a leave-self-out reference.
2. README benchmark (0.568, sensitivity 0.333) vs HEAD (0.473, 0.143).
3. README contrast counts vs CSVs; README "FPR3, SLC16A3, SNORD17" vs recurrence table.
4. PROVENANCE headline (n=529, HR 0.644, PH-valid) vs HEAD (n=483, HR 0.637, stage and purity violate PH).
5. ANALYSIS_PLAN "pre-specified" vs git order.
6. CPTAC: pre-HEAD HR 0.70, p=0.17 vs HEAD 0.586, p=0.046; both rest on 21 events.
7. STUDY_PLAN "ISUP grade" vs data Fuhrman.
8. The H&E H3 "PT-FAO image r=0.916" vs RNA 0.72: model artifact, not reproduction.
