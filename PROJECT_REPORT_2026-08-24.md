# ccRCC_Network_Rewiring — Deep Technical Project Report

**Date of audit:** 2026-08-24
**Repository:** `/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring` (branch `main`, 98 commits, HEAD `01bd9a6`)
**Auditor's basis:** direct inspection of source files, committed artifacts, data files, LaTeX documents, planning documents, and commit history; plus two executions of project code (the synthetic benchmark and the H&E smoke test) performed during this audit.

This is a technical source document, not a narrative or an application text. Where a claim is verified by running code, that is stated explicitly.

---

## 1. What this project is

### 1.1 Project type

`ccRCC_Network_Rewiring` is a **computational cancer-genomics research project** that spans four categories, all of them genuinely present:

1. **Statistical methodology development** — a two-condition differential-co-expression ("network rewiring") test, developed against a synthetic planted-truth simulator under hard false-positive gates (`methodology_benchmark/`).
2. **Applied multi-cohort computational biology** — that method plus a set of a-priori gene modules applied to TCGA-KIRC bulk RNA-seq, CPTAC ccRCC proteogenomics, and GSE159115 single-cell RNA-seq, with survival modelling, cross-cohort replication, and mapping onto published clinical-trial signatures (`ccrcc_analysis/`).
3. **A formal mathematical analysis** — a 24 KB LaTeX note with theorems and proofs establishing an information-theoretic ceiling on what a co-expression-network statistic can add over the expression matrix it was computed from (`writeup/network_information_bound.tex`).
4. **A computational-pathology / deep-learning study, currently under implementation** — predicting frozen RNA-derived module scores from TCGA-KIRC diagnostic H&E whole-slide images using frozen pathology foundation-model tile embeddings plus a trained attention-MIL head (`hne_pipeline/`).

It is not a collection of disconnected scripts. There is a shared method module (`methodology_benchmark/methodology.py`) imported by six analysis scripts, a shared a-priori gene-set module (`ccrcc_analysis/modules.py`) imported by ten, a single runner (`run_all.py`) that executes 17 pipeline steps and writes a timestamped, hash-stamped provenance snapshot, and a declared analysis plan with pre-registered multiplicity families. It is also not a finished system: the H&E arm has no results yet, and several committed artifacts are internally inconsistent (§12).

### 1.2 The scientific question, as it currently stands

The project began by asking whether *changes in gene co-expression structure* — as opposed to changes in mean expression — identify meaningful biological states in clear-cell renal cell carcinoma. The specific object it chased was a "**silent shifter**": a gene whose co-expression neighborhood changes significantly between two conditions **and** whose mean expression is *positively demonstrated* to be practically equivalent (a TOST equivalence test, not merely "DE not significant").

That question was answered largely in the negative, and the project redirected. The surviving line of work is about a **proximal-tubule (PT) differentiation axis** in ccRCC:

- a small a-priori PT gene module is strongly prognostic in TCGA-KIRC;
- the tumors split along a two-pole axis — differentiated / angiogenic / fatty-acid-oxidation-high versus dedifferentiated / myeloid-inflamed / mesenchymal;
- the PT-low ↔ myeloid pole replicates from TCGA into CPTAC;
- the *network* representation of that axis adds nothing prognostically over the mean-expression version.

The last point, combined with the formal bound in §5.5, is what motivates the current H&E work: an image is not a deterministic function of the RNA matrix, so it is the first genuinely independent information channel the project has had.

### 1.3 Inputs, transformations, outputs

**Inputs (all present locally, `ccrcc_data/` and `data/`):**

| Dataset | Files | Contents |
|---|---|---|
| TCGA-KIRC bulk RNA-seq | `TCGA-KIRC.star_tpm.tsv.gz` (178 MB), `TCGA-KIRC.clinical.tsv.gz`, `KIRC_clinicalMatrix`, `TCGA-KIRC.somaticmutation_wxs.tsv.gz`, `gencode.v36…probemap` | 60,483 genes × 610 samples log2-TPM; AJCC stage; histologic grade; WXS somatic calls; Ensembl→symbol map |
| CPTAC ccRCC | `transcriptomics.csv`, `proteomics.csv`, `phosphoproteomics.csv`, `clinical.csv` | 110 tumors with clinical/survival (21 deaths); the RNA file also contains 75 normal-adjacent `.N` rows |
| GSE159115 scRNA-seq | 14 CellRanger `.h5` files + 3 annotation CSVs + `GSE159115_RAW.tar` | 9,139 malignant cells (7 patients), 1,941 normal PT-A cells (3 usable donors + 1 donor with 3 cells) |
| TCGA-KIRC pathology | `tcga_kirc_slide_metadata.json` (1 MB), three GDC manifests, three label tables | 2,173 slide files; 513 cases with a primary-tumor DX slide; 510 with RNA-label overlap; 434.1 GiB of `.svs` if fully downloaded |
| Literature | `cancer_texts/` (43 PDFs), `literature/ccrcc_research_doi_bibliography.md` | 108-DOI curated bibliography scoped to the current findings |

**Outputs (all committed, `ccrcc_analysis/artifacts/`, `results/`, `writeup/`):** 14 markdown result reports, ~20 result CSVs, 2 PNG figures, 3 compiled LaTeX PDFs, one frozen 533-patient label table for the imaging study, and timestamped run snapshots with parameter/hash manifests.

### 1.4 What distinguishes it from a simpler implementation of the same idea

- The rewiring statistic is not tested against its own p-values on real data first; it is developed against a **planted-truth pseudobulk simulator with three separate adversarial confounder classes** (composition shift, loud DE genes, cell-type markers), each with a hard false-call-rate gate that invalidates a run regardless of score.
- The "silent" half of "silent shifter" is a **positive equivalence test (TOST)** with a per-assay standardized margin, not a failure to reject DE.
- The permutation null is **pooled and standardized across genes** to break the p-value resolution floor that otherwise makes BH correction unable to reject anything at 150 permutations — this was a specific, diagnosed failure (`methodology_benchmark/README.md` sample-size sweep: sensitivity 0.00 at n=50 and n=100 under the naive null).
- Single-cell inference was **re-done at the patient level** after the cell-level version was diagnosed as pseudo-replication, and the report prints both numbers side by side (798/800 vs 491/800) rather than replacing one with the other.
- Survival claims carry **Schoenfeld PH tests, stage-stratified sensitivity refits, and bootstrap out-of-bag ΔC-index** — the last of which is what killed the network-coordination score.
- The project's own prior art (Büttner et al.) was **reconstructed and run head-to-head**, and the honest verdict (equivalent, not superior) is what the writeup reports.
- The information-theoretic ceiling on the whole network approach is **derived and proved**, not hand-waved, and it is the stated reason for the current pivot to imaging.

---

## 2. The technical workflow as it currently exists

There are four connected workflows plus one that is built but not yet fed data.

### 2.1 Workflow A — synthetic method development (fully closed loop)

```
SimConfig ──> simulate.py ──> (X, labels, truth_mask, de_mask, composition_mask, reference)
                                  │
                                  v
                         methodology.run_methodology
                                  │
                                  v
                    score.py  (AUROC, sensitivity, FCRs)
                                  │
                                  v
                    benchmark.py  (9 signal + 9 null runs, 3 gates)
                                  │
                                  v
                  benchmark_score + PASS/FAIL  ──> program.md loop
```

**`simulate.py` (149 lines).** Generates pseudobulk as a Dirichlet mixture of 4 compartments; compartment 0 is malignant and carries 20 background co-expression modules plus one planted rewired module of 30 genes per condition (module A co-expressed in condition A, module B in condition B). 40 DE-confounder genes get a +1.10 mean shift in the malignant compartment of condition B. 55% of genes are cell-type markers with a +2.0 mean boost in their type. Mean malignant fraction is 0.62 in A and 0.45 in B — a deliberate composition confound. `null=True` removes the planted rewiring but keeps every confounder. The simulator returns the true cell-type reference so composition-adjustment variants can be tested.

**`methodology.py` (347 lines) — the core.** Nine stages:

1. **Composition/latent-factor adjustment** (`adjust_composition`). Default `pca`: mean-center, SVD, project out the first 3 left singular vectors. Label-independent by construction. Four experimental alternatives exist and are wired in — `none`, `proportions` (NNLS proportions regressed out), `deconvolve` (subtract non-target mixture, divide by target proportion), `bmind` (shrink the recovered target-compartment residual toward the reference profile with strength `BMIND_SHRINKAGE`).
2. **Correlation** (`corr_matrix`). Population-standardized (`ddof=0`) Gram matrix / n, clipped to [-1, 1].
3. **Skeleton** (`build_skeleton`). Top-120 |correlation| neighbors per gene on the *pooled* matrix, symmetrized by union, diagonal excluded. Built once, held fixed for the observed statistic and every permutation — this is what stops feature selection from re-running inside the observed contrast only.
4. **Edge-sum statistic** (`_edge_sum_stat`). Fisher-z each condition's correlation, take |ΔZ| per edge, zero out non-skeleton edges, sum per gene. Two alternatives are implemented: `lioness` (leave-one-out single-sample node strength, group-mean difference) and `spectral` (degree-normalized eigen-embedding per condition, Procrustes-aligned, per-gene Euclidean displacement). Neither is the default.
5. **Pooled permutation null.** 150 label permutations on the fixed adjusted matrix and fixed skeleton; per-gene standardization by the permutation mean and SD; all 150 × G standardized null values pooled into one empirical distribution; p = (1 + #{pooled ≥ z_obs}) / (1 + 150·G).
6. **BH-FDR** across the panel, `q ≤ 0.10` → "rewired".
7. **Welch DE** on the *original* (unadjusted) expression, BH-corrected, reported as context only.
8. **TOST equivalence.** `EQUIV_MARGIN_MODE="standardized"`: margin_g = 0.30 × pooled within-condition SD of gene g, computed per assay. Both p and BH-q are always returned; the call uses raw p (documented in a comment as a deliberate choice because BH-on-TOST is margin-fragile).
9. **Decision:** `call = (q_rewiring ≤ 0.10) & (p_equivalence ≤ 0.05)`.

**`benchmark.py` (112 lines).** Frozen panel: n ∈ {50, 100, 150} per condition × seeds {0, 1, 2}, both signal and null. Methods that use a reference get one perturbed with σ = 0.35 noise. Score = 0.5·AUROC + 0.5·sensitivity. Three gates at ≤ 0.10: background call rate on null runs, DE-confounder call rate, composition-confounder call rate.

**`program.md`** is the agent instruction file for the autoresearch loop, modelled on Karpathy's `autoresearch`: only `methodology.py` may be edited; `simulate.py`, `benchmark.py`, `score.py` are frozen; a gate failure invalidates a run regardless of score; real ccRCC data is never used to pick knobs. The commit history shows this loop actually ran — iterations 1, 2, 4, 5, 6, 8 are individually committed with their outcomes, including a kept-then-rejected bMIND experiment.

### 2.2 Workflow B — TCGA-KIRC bulk

```
TCGA-KIRC.star_tpm.tsv.gz + clinical + KIRC_clinicalMatrix
        │
        v
prep_ccrcc.py ── strip ENSG versions, dedup index, classify sample type from
        │        barcode code (11 = normal), map stage + grade,
        │        dedup_tumor_keep() → one primary tumor per patient (01A ≺ 01B ≺ 05A),
        │        filter mean log2-TPM ≥ 1.0, keep top-1200 by pooled variance
        v
artifacts/panel.npz  (605 × 1200 float32)  +  artifacts/samples.csv (533 tumor, 72 normal)
        │
        ├──> analyze_contrast.py {grade | stage | concordant | tumor_normal}
        │        → methodology.run_methodology → results_<contrast>.csv
        │        → aggregate_aggressiveness.py → silent_shifters_aggressiveness.csv
        │
        └──> analyze_mutation_contrast.py {VHL, PBRM1, BAP1, SETD2}
                 (mutant = ≥1 non-silent WXS effect; WT restricted to patients in the MAF)
```

A **second, parallel bulk track** bypasses the variance panel entirely and uses a-priori modules:

```
modules.py::build_tcga_cache()  ── stream only GENE_UNIVERSE rows from the raw TPM,
        │                           map to symbols, keep tumors in samples.csv,
        │                           one row per patient → artifacts/tcga_module_expr.csv
        v
module_score(expr, gene_set) = per-sample mean of across-sample z-scores
        │
        ├──> module_axes.py           PT vs 8 axes, unadjusted / partial / +amplitude, family BH
        ├──> therapeutic_axes.py      PT vs 12 IMmotion-style axes, angio split, CPTAC replication
        ├──> pt_state_classifier.py   four-state classifier, state survival, mediation ladder
        ├──> published_signature_alignment.py  exact IMmotion + JAVELIN26 signatures
        ├──> classifier_states.py     PCA dimensionality, consensus clustering, TCGA→CPTAC ARI
        ├──> survival_full.py         Cox ladder M1–M7, PH, bootstrap OOB ΔC, LIONESS head-to-head
        ├──> buttner_headtohead.py    genome-wide PT-similarity reconstruction vs the 11-gene module
        ├──> cptac_external.py        the same modules scored on CPTAC RNA + protein
        └──> freeze_hne_labels.py     → results/hne_pt_morphology/pt_morphology_labels.csv
```

Clinical covariates enter through `artifacts/survival_table.csv`, which is written by the legacy `survival_analysis.py`. That script's *scientific* output is superseded, but it is retained in `run_all.py` (step `survival_legacy`) because six downstream scripts read `os_time / os_event / age / sex_male / grade_high / stage_high` from its table.

### 2.3 Workflow C — GSE159115 single-cell

```
14 CellRanger .h5 + ccRCC/normal annotation CSVs
        │
        v
prep_scrna.py ── keep anno=="Tumor" (malignant) and anno=="PT-A" from normal samples,
        │        CP10K + log1p, require detection in ≥10% of cells in BOTH groups,
        │        top-1500 by pooled variance, carry total_UMI / n_genes / pct_MT /
        │        mean ribosomal expression as technical covariates
        v
artifacts/scrna_panel.npz  (9139×1500 malignant, 1941×1500 normal, patient IDs, tech)
        │
        ├──> analyze_scrna.py            pooled + per-patient cell-level runs (cached; superseded)
        ├──> scrna_neighborhood.py       top-25 neighborhoods of focus genes, gained/lost partners
        ├──> scrna_patient_level.py      PATIENT AS UNIT — the current canonical single-cell analysis
        ├──> scrna_panel_split.py        selection/inference cell split (circularity check)
        ├──> scrna_coordination_timing.py  does 2nd moment lead 1st moment along a PT clock?
        └──> ligand_receptor_pt_myeloid.py  malignant ligand × macrophage receptor, patient as unit
```

`scrna_patient_level.py` (225 lines) is the methodological centerpiece here. It residualizes technical covariates on the pooled matrix, computes a per-unit correlation matrix for each of 7 malignant patients and 3 normal donors, and then (A) tests within-module mean |correlation| malignant-vs-normal with an **exact one-sided Mann-Whitney on 7 vs 3 units**, plus within-donor paired deltas for the two donors (SS_2017, SS_2022) contributing both compartments; and (B) computes per-gene rewiring against the pooled normal correlation matrix for every unit and tests the same way, reporting the patient-level count *next to* the inflated cell-level count.

### 2.4 Workflow D — CPTAC cross-omic

`cptac_external.py` reads only the needed gene columns from the CPTAC RNA and protein CSVs, drops the `Database_ID`/`Patient_ID` header rows, z-scores per feature, averages into module scores, joins CPTAC clinical (`Overall survival, days`, `Survival status`, grade, stage, age, sex), and runs univariate and adjusted Cox with Schoenfeld PH. `therapeutic_axes.py` and `published_signature_alignment.py` score the same modules on CPTAC for correlation replication. `classifier_states.py` does TCGA-centroid → CPTAC assignment and computes adjusted Rand index against de-novo CPTAC clustering.

Two older CPTAC scripts (`cptac_validate.py`, `cptac_pt_validate.py`) test the legacy 60-gene silent-shifter set and an 11-protein PT module; their outputs live in `artifacts/legacy/` and are explicitly marked superseded in `PROVENANCE.md`.

### 2.5 Workflow E — H&E morphology (built, not yet run on data)

```
freeze_hne_labels.py ──> pt_morphology_labels.csv   [DONE, 533 patients, frozen 2026-07-02]
        │                 6 continuous RNA labels + 6 clinical/outcome columns
        v
01_gdc_manifest.py ──> GDC POST API → DX slides joined to labelled patients
        │              → gdc_slide_manifest.csv + gdc_download_manifest.txt
        v
02_tile_slides.py ──> OpenSlide; HSV-saturation tissue mask on a thumbnail;
        │             256 px tiles at ~0.5 µm/px; cap 4000/slide; saves COORDS ONLY + QC png
        v
03_extract_embeddings.py ──> frozen UNI (timm ViT-L, 1024-d) or CONCH (512-d);
        │                    reads tiles on the fly from the SVS; one .h5 bag per patient
        │   [cloud alternative: cloud/embed_streaming.py — stream from
        │    gs://gdc-tcga-phs000178-open, embed, delete the SVS, resumable]
        v
train_mil.py ──> GatedABMIL (Ilse et al. 2018) on frozen embeddings;
        │        5-fold × 5-repeat STRICT patient-level CV; multi-output regression
        │        on 6 labels; optional 7th head on the grade-residualized PT target
        │        → oof_predictions.csv
        v
evaluate.py ──> H1 OOF Spearman + bootstrap CI
                H2 (PRIMARY) Cox: image-PT beyond age+sex+grade+stage; LR test;
                   Schoenfeld PH; 500× bootstrap out-of-bag ΔC-index
                H3 image-space coupling reproduction + image-vs-RNA disagreement residual
                → model_runs/results_report.md
```

**The chain stops at stage 02.** `data/wsi/`, `data/tiles/`, `data/embeddings/`, and `results/hne_pt_morphology/model_runs/` do not exist. The only slide data on disk is a single 27 MB `.svs.partial` from an interrupted 8-slide smoke download on 2026-07-01.

---

## 3. What the project can actually do today

### A. Implemented and demonstrated

| Capability | Evidence |
|---|---|
| **Synthetic rewiring benchmark, end to end** | Executed during this audit: 21.3 s, AUROC 0.8035, null-FPR 0.0166, DE-FCR 0.0028, comp-FCR 0.0102, all three gates PASS. |
| **TCGA bulk contrasts** | `results_{grade,stage,concordant,tumor_normal}.csv`, 1,200 genes each, regenerated 2026-06-26 from one method state. Rewired counts 200 / 323 / 250 / 1099; silent shifters 36 / 40 / 13 / 8. |
| **Driver-mutation contrasts** | Ran; committed result: VHL 0 rewired, PBRM1 123 rewired / 2 silent shifters, BAP1 0, SETD2 0 under composition adjustment. |
| **A-priori module scoring on TCGA and CPTAC** | `tcga_module_expr.csv` (1.6 MB cache), 12+ module definitions in `modules.py`, consumed by 10 scripts. |
| **Survival modelling with diagnostics** | `survival_full_report.md`: PT-identity HR 0.644 [0.554, 0.749] p = 1e-8, C 0.741 → 0.759, PH p = 0.297 for the PT term, stage PH violation caught (p = 0.002) and handled by a stage-stratified refit (HR 0.659). |
| **Patient-level single-cell inference** | `scrna_patient_level_report.md`: glycolysis coordination 0.082 → 0.236, 7/7 patients above every normal donor, exact MWU p = 0.0083; PT-identity coordination 1/7, p = 0.1917. |
| **CPTAC external replication** | `cptac_external_report.md`: PT-identity RNA HR 0.756, protein HR 0.777 (both direction-consistent, both non-significant at 21 events); protein-module coherence +0.790. |
| **Prior-art head-to-head** | `buttner_headtohead_report.md`: reconstructed Büttner score HR 0.625 p = 7.7e-15, C 0.681; both scores reach C 0.759 alone; bootstrap OOB gains +0.0041 and +0.0030, both CIs crossing zero. |
| **State-structure test with a pre-declared decision rule** | `classifier_states_report.md`: PC1 explains 0.46 of axis variance and correlates −0.95 with metabolic amplitude; best k = 3 at PAC 0.245; TCGA→CPTAC ARI 0.33; verdict recorded as "continuum is the honest representation." |
| **Coordination-timing test** | `scrna_coordination_timing_report.md` + `results.json` + figure: Δ = −0.056, Area = +0.073, Null-B p = 0.203, patient-bootstrap CI [−0.267, +0.325], random-set percentile 46. Verdict recorded as null. |
| **Ligand–receptor patient-level analysis** | 43/44 curated pairs measured, 26 with ≥5% detection on both sides; 1 pair (LGALS9→CD44) at BH q ≤ 0.10; random-pair control best-pair p = 0.042, mean-strength p = 0.144. |
| **Provenance-stamped runner** | `run_all.py` produces `results/run_<ts>/{metadata.json, logs/, artifacts/}` with git commit, python version, platform, methodology knobs, and per-input size/mtime/sha256. One such snapshot is committed. |
| **Formal information bound** | `network_information_bound.tex` — 3 theorems, 4 propositions, 1 lemma, 1 corollary, all with proofs; compiled to a 270 KB PDF. |
| **H&E label freeze + pipeline smoke test** | 533-patient label table with a JSON definitions file recording gene membership, per-label gene presence (all 6 labels complete), and `frozen_before_imaging: true`. `smoke_test.py` executed during this audit: ALL 6 checks PASS. |

### B. Implemented but preliminary or approximate

- **The composition adjustment is generic, not identified.** `COMPOSITION_ADJUST="pca"` removes the top 3 sample-space components. The README states plainly that this "does not identify those components specifically as tumor purity or cell composition, and it can remove biological signal as well as confounding signal."
- **The purity proxy is a 20-gene immune+stromal average.** No ESTIMATE, ABSOLUTE, or CPE purity estimate exists anywhere in the repository. It contains no endothelial compartment, in a tumor type defined by its vasculature.
- **The pooled null assumes cross-gene exchangeability of standardized statistics.** Validated only inside the project's own simulator.
- **Single-cell tests run on 7 vs 3 units.** Exact MWU at 7 vs 3 has 120 possible outcomes; the minimum achievable p is 0.0083 — which is exactly the headline glycolysis p-value. BH over 800 such tests operates on a handful of distinct p-values.
- **The Büttner reconstruction uses `argsort().argsort()` for ranks**, which breaks ties by gene index rather than averaging them — on log2-TPM data with a large low-expression block this imposes the same arbitrary ordering on every sample and the reference.
- **CPTAC module scores are z-scored on a contaminated sample set.** Verified during this audit: `transcriptomics.csv` has 187 rows = 2 header rows + 110 tumors + 75 `.N` normal-adjacent. `cptac_external.py::load_omic` drops only the two header rows. Per-gene means and SDs are therefore computed across tumors *and* normals before the `.N` rows fall out downstream.
- **The four-state classifier is not a balanced 2×2.** The PT-high half is split by VEGF-ligand and the PT-low half by myeloid, so `PThi_VEGFhi` and `PTlo_MYELOIDhi` differ on two uncontrolled axes; all three medians are taken on the full cohort and applied within halves.
- **The metabolic-amplitude control includes the axis being tested.** `metabolic_amplitude` is the mean of 7 z-scored axes, two of which (`hif_target`, `glycolysis`) are themselves reported as adjusted for it — so part of the reported shrinkage (glycolysis +0.412 → −0.049) is mechanical.
- **The MIL head is untuned.** Fixed 50 epochs, no validation split, no early stopping, across 25 fits; bag size differs between training (2,000 tiles) and inference (4,000).

### C. Partially implemented

- **`bulk_module_test.py`** (187 lines) is orphaned: absent from `run_all.py`'s `STEPS`, superseded by `modules.py` as of commit `a220317`, but its output `bulk_module_report.md` is still committed and still reads as current. It is the only artifact reporting the driver-mutation × module tests, and two of its results (hypoxia/glycolysis HR 0.81; VHL-mutant tumors higher on *both* hypoxia/glycolysis and PT-identity) run counter to the ccRCC literature and are consistent with the amplitude confound the later `module_axes.py` partially identified. The report was never withdrawn.
- **The alternative rewiring statistics** (`lioness`, `spectral`) are fully implemented and reachable via a knob, but no committed result table uses them.
- **The alternative composition adjustments** (`proportions`, `deconvolve`, `bmind`) are implemented and were benchmarked (commits `88f7898`, `bdfc7b6`); none is the default and none produces a committed result.
- **`mutation_specificity.py`** runs matched 40-vs-40 subsampled driver contrasts across three seeds with majority voting; its cached `.npy` arrays and `mutation_specificity.csv` are in `artifacts/legacy/` and were generated under an older method state.
- **`survival_analysis.py`** is scientifically superseded but structurally load-bearing — it is the only producer of `survival_table.csv`.
- **`analyze_scrna.py`** computes at most two missing cached runs per invocation and must be re-run until all 8 caches exist; the caches are present, but its cell-level inference is superseded by `scrna_patient_level.py`.

### D. Currently under active implementation

**The H&E morphology study.** This is unambiguously the live frontier, and the evidence for "active" rather than "aspirational" is concrete:

*Exists now:* the frozen 533-patient label table with a JSON provenance record (2026-07-02); two independent manifest builders (`ccrcc_analysis/pathology_manifest.py`, which produced the committed 510-slide/48-slide/8-slide manifests and the 434.1 GiB size accounting; and `hne_pipeline/01_gdc_manifest.py`, the GDC-API version); the tiling script; the embedding script; a cloud streaming driver with a written GCP cost architecture (L4 spot VM in-region with the open TCGA bucket, embeddings kept, slides deleted per-slide, resumable); the ABMIL implementation; the full H1/H2/H3 statistical harness; a GPU-free smoke test that passes; a 9 KB pre-registered study plan with hypotheses, confound declarations, and both-outcomes-are-publishable framing; and — added most recently, 2026-08-16, still untracked — `cloud/smoke_5_slides.sh`, a 5-slide end-to-end sanity check to run before spending GPU hours.

*Does not exist yet:* any downloaded slide beyond one interrupted 27 MB partial; any tile coordinate file; any embedding bag; any out-of-fold prediction; any H1/H2/H3 result.

The gap is compute and storage, not code. The last two artifacts created (2026-08-16) are a repo-wide audit and a pre-flight GPU sanity script — both consistent with someone about to spend money on the embedding pass.

### E. Planned or documented but not implemented

- **E1–E9 in `RESEARCH_EXTENSIONS.md`** (2026-06-28). E1 (amplitude control) and E3 (state stability) were subsequently implemented (`module_axes.py`, `classifier_states.py`). **E2 (deconvolution to separate tumor-intrinsic from compositional effects) is not implemented** — no CIBERSORTx, BisqueRNA, or per-tumor cell-fraction table exists. **E4 (the FAO sub-study)** exists only as a correlation row (+0.717 → +0.628) in `therapeutic_axes.py`; the proposed single-cell patient-level FAO coordination test and the CPTAC FAO-protein test are not written. **E7 (DepMap/PRISM/GDSC vulnerability layer)** is entirely unimplemented. **E8 (the one fair, pre-specified shot at network added-value for state separation)** is unimplemented.
- **E6, the treated-cohort interaction test.** `IMMOTION_DATA_ACCESS.md` verifies against primary sources that IMmotion151 (`EGAS00001004353`) and IMmotion150 (`EGAS00001004343`) per-gene expression is controlled-access via the Genentech DAC, that JAVELIN's route is unconfirmed, and that published signature scores are insufficient because the project's own PT score cannot be recomputed from someone else's summary numbers. The interaction model (`PFS ~ arm * PT_state + covariates`) is pre-registered in that document, and a request email is drafted in `immotion_access_email.md`. There is no evidence in the repository that the request was sent or answered.
- **Copy-number data.** `DATASET_OPPORTUNITIES.md` names 9p/CDKN2A/B loss as fetchable but absent. Confirmed: the repository has no CNV file. Driver status is therefore defined purely from non-silent WXS calls, with no 3p loss, no promoter methylation, no CNV — so "VHL wild-type" certainly contains HIF-activated tumors.
- **`ORTHOGONALIZE_TO_GRADE`** is implemented in `train_mil.py` and `evaluate.py` (the H2b grade-residual head) but defaults to `False` and has never run on real data.
- **The seven "required work before scientific release" items** at the end of the README, of which items 1–4 were largely completed in the June remediation and items 5–7 (external simulation families, an additional external cohort, pinned environment / CI / input hashes) were not.

---

## 4. What was actually built

This is the substantive technical work represented by the repository. All of it is authored by Ibrahim Shahid; the commit history has a single author, and where external tools do part of the computation the division is stated in §15.

**A confounder-adversarial simulator with planted ground truth.** Not a generic multivariate-normal generator: it is a Dirichlet mixture over four compartments in which rewiring is planted *inside the malignant compartment only*, and three distinct confounder classes — a between-condition composition shift, malignant-compartment DE genes, and non-malignant cell-type markers — are planted alongside it specifically so that a method that detects them instead of the rewiring fails a gate. The design decision that the gates are *absolute* (a gate failure invalidates a run regardless of its score) is what converts the optimization loop from p-hacking into method development, and it is written down as rule 2 in `program.md`.

**A differential-co-expression detector, iterated against that benchmark.** The commit history records the individual experiments and their outcomes: Fisher-z stabilization before differencing (iter 1, kept), a pooled standardized permutation null to break the p-value resolution floor (iter 2, kept), top-k 30 → 120 for skeleton coverage (iter 4, kept), PCA composition removal at k = 1 then k = 3 (iters 5–6, kept), and a bMIND-style Bayesian-regularized deconvolution (iter 8, **tested and rejected** — the commit message says so). The diagnosis behind iter 2 is the substantive one: `methodology_benchmark/README.md` documents that the baseline had sensitivity 0.00 at n = 50 *and* n = 100 despite AUROC 0.92–0.96, because 150 gene-specific permutations cannot produce a p-value small enough to survive BH; pooling standardized nulls across genes is the fix.

**Redefinition of the target estimand.** Commit `9fb7440` ("Redefine silent shifter: composition confound + gate, TOST equivalence") replaced "rewired and not significantly DE" with "rewired and *positively demonstrated* to be mean-equivalent." This is a real statistical distinction — absence of evidence versus evidence of absence — and it was implemented with a proper two-one-sided-test, later upgraded to a per-assay standardized margin with the Lakens 2017/2018 rationale recorded in `METHODS_DECISIONS.md`.

**Diagnosis and correction of two self-inflicted false findings.**
- Commit `69d26cd` reported "VHL dominates at matched power"; commit `898cf61`, the next one, is titled *"Driver-mutation findings: VHL silent-shifter hypoxia enrichment is a DE-filter power artifact."* The finding was retracted by its author within the same working session.
- Commit `62a60e4` is titled *"Single-cell ccRCC rewiring — first pass (confounded, labelled as such)"*, followed by `c4d5778` (technical-covariate adjustment, re-run) and `3d8c3c2` (translation-axis regression). The confounded result was committed *marked as confounded* rather than deleted or presented.

**A ten-item remediation pass with a written decision memo.** `METHODS_DECISIONS.md` records, per concern, the decision and the literature justifying it — Squair et al., *Nat Commun* 2021 for patient-level pseudobulk aggregation; Lakens 2017/2018 for standardized equivalence bounds. The concrete implementations: `dedup_tumor_keep()` with an explicit, documented, barcode-ordered rule (538 → 533, and the report notes the headline HR is unchanged at 0.644); a per-assay standardized TOST margin; BH-adjusted equivalence reported alongside raw; `scrna_patient_level.py` as a complete re-implementation of the single-cell inference at the correct unit; `scrna_panel_split.py` as a selection/inference cell split; `ANALYSIS_PLAN.md` declaring multiplicity families and a single primary endpoint *before* re-running; Schoenfeld PH tests on every Cox; `cptac_external.py` as an external cohort; `PROVENANCE.md` as a one-method-state manifest; and `run_all.py` as the reproducible runner.

**Reconstruction of prior art for a head-to-head.** `buttner_headtohead.py` rebuilds Büttner et al.'s genome-wide PT-similarity score as a per-tumor Spearman correlation to the mean normal-adjacent kidney profile over 17,321 expressed genes, verifies that it replicates (HR 0.625, p = 7.7e-15), and then asks — with bootstrap out-of-bag ΔC-index, not in-sample C — whether the 11-gene module adds anything over it. The answer recorded in the writeup is that it does not (+0.0041, CI crossing zero), and the writeup says so: *"the prognostic novelty is parsimony + mechanism, not better prediction."*

**Killing the project's own central construct.** `survival_full.py` model M6 shows the LIONESS per-patient PT-coordination score is nominally significant on its own (HR 1.255, p = 0.0019). M7 adds mean expression and the coordination term goes to HR 0.908, p = 0.35. The bootstrap OOB ΔC-index over clinical + purity + PT-mean is −0.0003 [−0.0100, +0.0059]. The network score — the thing the whole project was named for — adds nothing, and this is the reported result.

**A formal proof of the ceiling.** `network_information_bound.tex` formalizes the pipeline as a Markov chain Y → X → R → W → F → Δ and proves I(Y;Δ) ≤ I(Y;F) ≤ I(Y;W) ≤ I(Y;R) ≤ I(Y;X) with equality only at a sufficient statistic. It supplies the supporting quantitative results rather than resting on the DPI alone: Var(Δz) ≈ 1/(n₁−3) + 1/(n₂−3) = 1 at n = 5, i.e. per-edge SNR ≈ 1 before multiplicity; a BH permutation-floor calculation showing single-gene rejection is impossible at that n; a proposition that module eigengenes and gene-set scores are *linear functionals* of X so a contrast on them is identically a DE test; the orthogonal-Procrustes solution; the Levy–Goldberg / NetMF skip-gram = shifted-PMI factorization; and rotation non-identifiability of the embedding. It then states the escape hatch precisely — information is added only by a variable Z that is not a function of X — and names what qualifies (external interactomes, interventional data, or a second modality).

**Acting on that proof.** The H&E study exists because of it. `STUDY_PLAN.md` §1 says so directly: *"An image is not a function of the RNA matrix, so predicting a molecular state from morphology is not bounded by the RNA DPI argument."* The same document contains a pre-committed novelty table that marks three of its own four candidate claims **"Not novel"** and identifies exactly two as novel and testable (PT prognostic *orthogonal to ISUP grade*; image-space reproducing the RNA coupling). H2 is designated the single primary endpoint, and §7 states what a null result would mean and why it would still be reportable.

**Two intercellular / temporal analyses designed specifically to escape the bound, both reported honestly.**
- `lr_pairs.py` curates 44 tumor-ligand → myeloid-receptor pairs from CellPhoneDB/CellChat/Ramilowski consensus biology, with a docstring stating precisely why external LR knowledge is the "honest Z." `ligand_receptor_pt_myeloid.py` (465 lines, the largest analysis script) scores them per patient with the patient as the unit, adjusts descriptively for macrophage fraction, and runs a random-pair null. Result: 1/26 pairs at q ≤ 0.10.
- `scrna_coordination_timing.py` asks whether the second moment (glycolysis coordination) shifts *before* the first moment (glycolysis level) along a PT-differentiation coordinate, with a docstring explaining that comparing two moments of the same X to each other is not a DPI-bounded question because there is no external Y. It builds an orthogonal clock (PT genes verified disjoint from the glycolysis set), equal-cell-count windows to match second-moment estimator bias, two separate nulls (clock permutation and within-window shuffle), size-matched random gene-set specificity, OXPHOS and EMT biological controls, patient bootstrap, and leave-one-unit-out. Verdict recorded in the report: *"Lead does NOT survive the honest design… Report as null/fragile; do not build on it."*

**A repo-wide self-audit.** `AUDIT_2026-08-16.md` (18.7 KB, untracked) is a systematic critique of all 28 scripts plus the committed artifacts, ordered by how much each finding changes a conclusion. Several of its findings are algebraic or empirically verified rather than stylistic — including a proof that `purity_proxy = (z_immune + z_stromal)/2` forces `r(pt, immune | purity) ≡ −r(pt, stromal | purity)` exactly, which is visible in the committed `module_axes_report.md` as +0.311 / −0.311 with identical q-values, and a measured demonstration that the CPTAC `.N` contamination changes the PT-score SD from 0.619 to 0.312. It ends with a 9-item ordered fix list with cost estimates.

---

## 5. Technical depth

### 5.1 The permutation-resolution / multiplicity collision

**Problem.** With B = 150 gene-specific permutations the smallest attainable p-value is 1/151 ≈ 0.0066. After BH across 600–1,200 genes, no gene can reach q ≤ 0.10. The sample-size sweep shows exactly this pathology: AUROC climbs to 0.96 at n = 100 while sensitivity stays at 0.00.

**Why nontrivial.** The obvious fixes are all bad: raising B by the required factor is cubic-ish in cost because each permutation recomputes two correlation matrices; a parametric null for a skeleton-weighted sum of |Δ Fisher-z| over correlated edges has no clean closed form; and per-gene nulls are the only *unimpeachable* option.

**Solution as implemented.** Standardize each gene's observed and permuted statistics by that gene's own permutation mean and SD, then pool all B × G standardized null values into one empirical distribution. This buys ~800× finer resolution at zero additional compute.

**Status: preliminary, and labelled as such.** The pooling assumes standardized null statistics are exchangeable across genes. The README states the assumption "has been evaluated only in the repository's simulator, not established for real transcriptomic data." It is defensible for the benchmark and openly flagged for real data.

### 5.2 Composition confounding in bulk co-expression

**Problem.** A bulk sample is a mixture. Any between-group difference in mixture proportions moves every gene's correlation with every other gene, manufacturing "rewiring" everywhere.

**Why nontrivial.** The confound acts on the second moment, so it cannot be removed by mean-centering. Label-aware correction leaks the labels into the null. Deconvolution needs a reference that is itself noisy and cell-type-incomplete.

**How addressed.** Four candidate adjustments were implemented and tested against a simulator that plants exactly this confound with its own gate. The winner is label-independent pooled PCA removal at k = 3, chosen after the k = 1 version (iter 5) and a multi-factor benchmark (iter 6). bMIND-style regularized deconvolution was implemented and *lost* (iter 8). The `comp_fcr` gate reads 0.0102 in the verified run.

**Status: works on the simulator; approximate on real data.** PCA removal is a generic latent-factor adjustment, not an identified composition model, and can remove signal. It also does not address the *bulk score* confound (§5.4).

### 5.3 Pseudo-replication in single-cell inference

**Problem.** Cell-level permutation treated ~4,941 cells as independent units and produced 798/800 genes "rewired" — a number that is its own refutation.

**Why nontrivial.** Fixing it costs almost all the power: 9,139 malignant cells collapse to 7 patients, and 1,941 normal cells to 3 donors. Two donors contribute both compartments, which is simultaneously an opportunity (paired deltas remove donor confounding) and a problem (the malignant and normal groups are not independent samples).

**How addressed.** `scrna_patient_level.py` computes a correlation matrix per unit, tests with an exact one-sided MWU on per-unit values, adds within-donor paired deltas for SS_2017 and SS_2022, and prints both the cell-level and patient-level counts. `scrna_panel_split.py` separately shows the genome-wide rewired fraction holds under a selection/inference cell split (0.601 naive → 0.527 split) and that the a-priori glycolysis result replicates on held-out cells (p = 0.0083 → 0.0119).

**Status: correct in principle, structurally biased in one place.** The audit identifies that each normal donor's rewiring is measured against a pooled normal reference that *contains that donor's own cells* (~1/3 of them), while each malignant patient is measured against a pool containing none of theirs — pulling the null group mechanically toward zero. This is very likely the main driver of the 491/800 headline. It also runs unpaired MWU in section B on groups that share two donors. The fix (compare each donor to a leave-itself-out pool; use paired tests) is item 5 on the audit's own list, estimated at ~2 hours. Not yet done.

### 5.4 The normal-proximal-tubule admixture confound

**Problem.** The PT-identity score is a mean of z-scored PT genes. A tumor sample's score rises either because the tumor retained PT differentiation *or* because the RNA aliquot contained more benign proximal tubule. The immune+stromal purity proxy cannot distinguish these, because benign kidney is neither immune nor stromal.

**Why it matters more than it looks.** It threatens the project's single strongest result (PT-identity HR 0.644), it makes `buttner_headtohead.py` a contest between two normal-tissue-fraction estimators (the Büttner reference is *literally* the mean normal-adjacent profile), and it propagates into the H&E study as the target label — because benign proximal tubule is one of the most visually obvious things on an H&E slide.

**Current status: unresolved, and correctly identified as the largest open issue.** No published purity estimate (CPE, ABSOLUTE, ESTIMATE) is anywhere in the repository. The audit's proposed remedy — pull a published purity estimate, quantify how much of the PT label it explains, refit H2 with it in the baseline, and add a "predict purity from the slide" head as an explicit null model that H1 must beat — is written down and costed at half a day, before GPU time is spent.

### 5.5 The information-theoretic ceiling

Covered in §4. Its significance here is that it is a **negative result the author derived about his own project's central method**, it is proved rather than asserted, and it changed what the project does next. The empirical companion is the survival head-to-head: the network score's bootstrap OOB ΔC-index of −0.0003 is Theorem 1 measured on real data with the inequality strict.

### 5.6 Cross-block pairing in the multimodal design

TCGA RNA comes from a frozen (TS/BS) block; the DX slides selected for the imaging study are FFPE diagnostic slides from a *different block of the same case*. The two blocks have different tumor/normal composition. This puts a ceiling on H1 and, more subtly, means the composition signal the model can see on the slide is not the composition signal that generated the label. Identified in the audit; not yet addressed in the study plan's design (the plan's declared confounds are site/scanner batch, grade redundancy, attention instability, and multi-slide patients).

### 5.7 Leakage control in the MIL design

The CV splitter partitions **unique patients**, not rows, and `assert_no_leakage` is called before training. Label standardization (`mu`, `sd`) is computed on the training fold only. The optional grade-residual target is refit per training fold — and the smoke test verifies |corr(residual, grade)| < 1e-6 *within train*, which is the actual leakage-relevant check. Bag-level and label-level leakage are both handled correctly. One inconsistency remains: `evaluate.py` fits the headline Cox unpenalized but the bootstrap models with `penalizer=0.1`, so the reported C-index and the ΔC confidence interval come from different estimators.

---

## 6. Technical maturity

The right question for this project is: *what can someone do with it today, and how far can its outputs be carried?*

**As a methods artifact:** mature enough to be re-run and re-derived by a third party. `python methodology_benchmark/benchmark.py` reproduces a gated result in 21 seconds; `run_all.py` regenerates the analysis chain with a hash-stamped manifest. The knobs are all in one place and logged into every run's metadata. What is missing for release: a pinned lockfile (`requirements.txt` is unpinned), CI, and any automated test of the analysis code (`hne_pipeline/tests/smoke_test.py` is the only test file in the repository, and it tests the imaging arm).

**As a scientific result:** the bulk PT-identity survival finding is at the strength of a well-executed reanalysis of a public cohort — a-priori module, pre-declared primary endpoint, PH-checked, stage-stratified sensitivity, external cohort direction-consistent, and honestly benchmarked against prior art as *equivalent rather than superior*. It is not at manuscript strength as it stands, for a reason the project has itself documented: the purity/normal-admixture confound (§5.4) is unresolved, and the CPTAC arm — the only external validation — has a verified preprocessing bug that inflates the SD of exactly the genes with the largest tumor/normal difference. Both are hours of work, not new experiments.

The single-cell glycolysis-coordination result is a clean patient-level finding at the *minimum achievable p-value for its design* (7 vs 3 exact MWU floors at 0.0083). It replicates on held-out cells and agrees with the within-donor paired deltas. It is a real, reportable observation about 7 patients; it is not, and is not claimed to be, a cohort-scale result.

The negative results are the most portable outputs. "The network representation adds no prognostic value over mean expression" and "coordination does not lead level along the PT trajectory" are both established with pre-specified decision rules and adequate controls. Negative results with that discipline are usable directly.

**As a deep-learning study:** the code is complete and the science-critical logic is verified on synthetic data, but **nothing has been trained**. There are no embeddings, no out-of-fold predictions, and no H1/H2/H3 numbers. The honest characterization is: a fully specified, pre-registered multimodal study with a frozen label set, a working GPU-free harness, a costed cloud execution plan, and zero results.

**As a mathematical document:** `network_information_bound.tex` stands alone. It is self-contained, the proofs are complete, and it does not depend on any of the empirical results being correct.

---

## 7. Intended system, development direction, and "done"

### A. What exists now, positioned within the intended system

The intended system is a **multi-layer evidence chain for a ccRCC tumor-state axis**, in which each layer is an independent information channel and the claim strengthens only where layers agree.

| Layer | Status | Role in the intended system |
|---|---|---|
| Calibrated rewiring methodology + gated benchmark | Complete | The method-credibility floor; also the source of the negative that redirected the project |
| Bulk RNA (TCGA) module + survival layer | Complete, one confound unresolved | Defines the PT axis and its prognostic value; supplies the frozen labels for every downstream layer |
| Single-cell layer (GSE159115) | Complete at patient level | Establishes the malignant-transition event (glycolytic coordination gain) and supplies the intercellular LR analysis |
| Proteogenomic layer (CPTAC) | Complete, preprocessing bug present | Cross-omic and cross-cohort replication |
| Treatment-axis mapping (IMmotion / JAVELIN signatures) | Complete for the *prognostic* mapping | Positions the axis relative to trial stratification biology |
| Formal information bound | Complete | Establishes why an additional modality is required rather than more network statistics |
| **Morphology layer (H&E)** | **Code complete, no data processed** | **The first independent modality; the current frontier** |
| Treated-cohort interaction (E6) | Blocked on data access | The only route to the word "predictive" |

The existing components are architecturally load-bearing, not throwaway experiments. `modules.py` is the single definition source shared by TCGA, CPTAC, and the imaging labels. `freeze_hne_labels.py` writes exactly what the imaging pipeline consumes. `evaluate.py`'s H2 mirrors `survival_full.py`'s bootstrap-OOB-ΔC design so the imaging result is directly comparable to the RNA result. `IMMOTION_DATA_ACCESS.md` pre-registers the E6 model against the same frozen `PT_identity_no_FBP1` operationalization. The extension points are real.

### B. What is currently being built

**The H&E morphology study**, specifically the embedding pass.

- *Exists:* frozen labels; two manifest builders; tiling; embedding (local and cloud-streaming variants); ABMIL; CV; the complete H1/H2/H3 harness; a passing smoke test; a costed GCP plan; a 5-slide pre-flight script written 2026-08-16.
- *Unfinished:* download/stream ~510 slides (434 GiB), tile them, embed them with UNI (~tens of L4 GPU-hours, estimated $15–45 on spot), train 25 MIL fits, run `evaluate.py`.
- *How it connects:* the OOF image-PT column joins the frozen label table on the TCGA patient barcode; H2 uses the same clinical covariates and the same bootstrap-OOB-ΔC machinery as the RNA survival analysis, so "does morphology beat grade" is measured on the same scale as "does RNA-PT beat clinical."
- *What it is intended to solve:* whether the RNA-defined PT continuum has a tissue phenotype that is **not** already captured by ISUP grade — i.e., whether a second, non-RNA-derived modality carries the axis. This is the escape hatch from the DPI bound, made concrete.

### C. What remains to reach the intended system

1. **Close the purity/admixture confound** (§5.4) — a published TCGA purity estimate as primary covariate, the current 20-gene proxy demoted to sensitivity, and an explicit slide-purity null model for H1. This is a prerequisite for the H&E study meaning anything, and it is cheap.
2. **Fix the CPTAC `.N` contamination** — a one-line filter at three call sites; it touches the only external validation.
3. **Execute the H&E embedding + training pass** and produce H1/H2/H3.
4. **Repair the patient-level single-cell null** (leave-itself-out pooled reference; paired tests where donors overlap).
5. **Deconvolution layer (E2)** — separate tumor-intrinsic programs from cell-fraction effects, without which "PT-low = myeloid" cannot be upgraded from a composition statement to a signaling statement.
6. **Copy-number data** — 9p/CDKN2A/B, 3p loss, so "VHL pathway status" stops being "non-silent WXS call."
7. **A second external RNA cohort** (ICGC RECA-EU or a GEO ccRCC cohort) for the axis/state work.
8. **E6 data access** — the binding constraint on the only predictive claim.
9. **Release engineering** — pinned environment, input checksums, tests for the analysis code, CI.

### D. What "done" concretely looks like

A completed version of this project is a **multimodal evidence package for a ccRCC proximal-tubule differentiation state**, in which:

- A researcher supplies a ccRCC cohort with bulk RNA (and, optionally, a diagnostic H&E slide) and receives, per patient: a `PT_identity_no_FBP1` score, an amplitude-controlled axis profile across the 12 therapeutic axes, a position on the differentiated-angiogenic ↔ dedifferentiated-myeloid pole, and — where a slide is available — an image-derived PT score computed from frozen foundation-model embeddings by a trained attention-MIL head.
- The prognostic claim carries a purity-adjusted Cox HR with PH diagnostics, an out-of-bag ΔC-index against the clinical baseline, and replication in at least two independent cohorts beyond TCGA.
- The morphology claim carries a definitive answer to H2: either image-PT is prognostic beyond age + sex + ISUP grade + stage with a bootstrap ΔC-index whose CI excludes zero and survives a slide-purity null model, or it is not — and the null is reported as "the continuum is visible on H&E, but only through grade."
- The coupling claim carries the H3 result: whether image-space reproduces the RNA PT↔FAO coupling, and whether the image-vs-RNA disagreement residual is structured with respect to grade, stage, and outcome.
- The mechanistic claim is anchored: PT-identity loss is loss of FAO/oxidative competence, tested in bulk (amplitude- and fraction-controlled), at single-cell patient level, and at CPTAC protein level.
- Everything regenerates from `run_all.py` with a pinned environment, input hashes, and a manifest.
- **If and only if E6 data access succeeds:** a pre-registered `arm × PT_state` interaction on PFS in IMmotion151 with validation in IMmotion150 or JAVELIN — the single test that earns the word *predictive*.

Absent E6, the project's own declared ceiling is a **treatment-relevant tumor state**, not a predictive biomarker; `project_summary.tex` states this explicitly and lists the four things that cannot be claimed.

### E. Alignment between what exists and what "done" requires

Aligned. The existing architecture supports the remaining work by addition rather than redesign:

- The label freeze is exactly the interface the imaging arm needs, and it was created *before* any image was touched, with a JSON record asserting so.
- `evaluate.py` already computes the comparison that "done" requires (image beyond grade, bootstrap OOB ΔC), on the same statistical footing as the RNA analysis.
- `modules.py` is a single frozen definition source, so a new cohort is a new scoring call, not a new gene-set decision.
- `run_all.py`'s step list is a plain data structure; adding an E2 deconvolution step or an H&E step is a two-line change.
- The one place where "done" would require *revising* rather than *adding*: the purity proxy is baked into `survival_full.py`, `buttner_headtohead.py`, `module_axes.py`, `therapeutic_axes.py`, `pt_state_classifier.py`, and `published_signature_alignment.py`. Replacing it with a published purity estimate is a mechanical but repository-wide change, and it would move numbers in every one of those reports.

There is no architectural contradiction between the current implementation and the intended endpoint. The trajectory — bulk → single-cell → proteomic → formal bound → second modality → treated cohort — is coherent, and each pivot was driven by a documented negative result rather than by drift.

---

## 8. Where the technical chain stops today

The project's progression is:

```
scientific question
  → methodology + planted-truth calibration            [COMPLETE, verified by running it]
  → bulk cohort preprocessing                          [COMPLETE]
  → contrasts + a-priori module scoring                [COMPLETE]
  → survival modelling + PH + bootstrap validation     [COMPLETE, one confound unresolved]
  → single-cell patient-level replication              [COMPLETE, null has a known bias]
  → cross-omic / cross-cohort replication (CPTAC)      [COMPLETE, preprocessing bug present]
  → treatment-axis mapping (published signatures)      [COMPLETE for the prognostic mapping]
  → formal bound on the network approach               [COMPLETE, proved]
  ─────────────────── the chain stops here ───────────────────
  → second modality: H&E label freeze                  [COMPLETE 2026-07-02]
  → H&E manifest                                       [COMPLETE — 510 slides identified, 434.1 GiB]
  → H&E slide acquisition                              [NOT DONE — one 27 MB partial file]
  → tiling → embedding → MIL → OOF predictions         [CODE COMPLETE, NEVER RUN ON DATA]
  → H1 / H2 / H3 results                               [DO NOT EXIST]
  → treated-cohort interaction (E6)                    [BLOCKED on controlled-access data]
  → manuscript                                         [3 LaTeX docs exist; none is a submission draft]
```

The functioning chain ends at the completed RNA/protein evidence layer plus the formal bound. The intended chain ends at a validated multimodal state definition with a treated-cohort interaction test.

Documenting a downstream stage is not reaching it: the H&E study has a 9 KB pre-registered plan, a complete pipeline, and a passing synthetic test — and no slide.

---

## 9. What is missing between here and the intended endpoint

Ordered by how much each blocks the endpoint.

### 9.1 An identified tumor-purity / normal-admixture estimate

**Missing:** a published per-tumor purity estimate (CPE, ABSOLUTE, or ESTIMATE) for TCGA-KIRC, and any estimate of benign-kidney fraction.
**Why it matters:** the entire PT axis — its prognostic value, its axis couplings, its treatment mapping, and the frozen imaging label — is currently adjusted only by a 20-gene immune+stromal average that is blind to benign proximal tubule and contains no endothelial component. Without this, "PT-high tumors survive longer" and "morphology recovers PT" both have a live alternative reading: more residual normal kidney.
**Status:** unresolved, explicitly identified, ranked #2 on the author's own fix list at ~half a day.
**Where solved:** inside the project, using an external published estimate.
**Closure looks like:** a refit `survival_full.py` with purity as primary covariate and the current proxy as sensitivity; a reported R² of `pt_identity_no_fbp1` on purity; and, for the imaging arm, an H1 that beats a "predict purity from the slide" null head.

### 9.2 H&E embeddings and a trained model

**Missing:** ~510 slides streamed/tiled/embedded, 25 MIL fits, `oof_predictions.csv`, `results_report.md`.
**Why it matters:** it is the entire second modality — the project's answer to its own DPI bound. Without it the project remains RNA-derived end to end.
**Status:** actively being implemented; code complete, smoke-tested, cloud plan costed, 5-slide pre-flight script written 2026-08-16.
**Where solved:** inside the project, on rented GPU (estimated $15–45 on spot L4 in-region with the open TCGA bucket).
**Closure looks like:** `results/hne_pt_morphology/model_runs/results_report.md` containing an H1 Spearman table with bootstrap CIs, an H2 Cox with LR-test p, PH check and bootstrap OOB ΔC-index CI, and an H3 coupling table — *whichever way H2 lands.*

### 9.3 CPTAC normal-adjacent contamination

**Missing:** a `.N` row filter before z-scoring, at three call sites (`cptac_external.py::load_omic`, `therapeutic_axes.py::load_cptac_rna`, `published_signature_alignment.py::load_cptac_rna`).
**Why it matters:** verified during this audit — 75 of 187 rows are normal-adjacent. Because z-scoring is per gene, the genes with the largest tumor/normal difference get their SD inflated most and are therefore down-weighted inside the module, so TCGA and CPTAC are effectively scoring different weightings of the "same" definition. That defeats the stated purpose of `modules.py`, and it touches the project's only external validation.
**Status:** identified, quantified (PT-score SD 0.312 vs 0.619 correct; r = 0.930 between the two versions), not fixed.
**Closure looks like:** regenerated `cptac_external_report.md`, `therapeutic_axes_report.md`, and `published_alignment_report.md` with tumor-only z-references, and a note stating whether the replication conclusions changed.

### 9.4 A corrected single-cell donor-variability null

**Missing:** a leave-itself-out pooled normal reference; paired tests for the two donors present in both groups.
**Why it matters:** the 491/800 patient-level rewired-gene count is presented as "the calibrated estimate," and the null group is currently compared against a reference containing its own cells while the test group is not.
**Status:** identified in the audit, ranked #5 at ~2 hours; not fixed.
**Closure looks like:** a regenerated `scrna_patient_level_report.md` in which the rewired fraction is computed against a self-excluding reference, with the previous number shown alongside.

### 9.5 Deconvolution (E2)

**Missing:** per-tumor cell-type fractions from the GSE159115 reference; axis re-tests net of the relevant fraction; malignant-cell-intrinsic scoring of each axis.
**Why it matters:** determines whether "PT-low = myeloid" is a tumor-cell program or a cell-count statement. Different biology, different drugs. It is also the only way to interpret the endothelial and myeloid axes.
**Status:** planned in detail (E2), not implemented.
**Where solved:** inside the project, using an external deconvolution tool (CIBERSORTx / BisqueRNA / NNLS) plus the single-cell reference already on disk.

### 9.6 Copy-number status

**Missing:** any CNV file. No 3p loss, no 9p/CDKN2A/B, no promoter methylation.
**Why it matters:** driver status is defined purely from non-silent WXS calls, so "VHL wild-type" contains HIF-activated tumors and every mutant-vs-WT contrast is biased toward the null.
**Status:** named as fetchable in `DATASET_OPPORTUNITIES.md`; not fetched.

### 9.7 Treated-cohort data (E6)

**Missing:** per-patient, per-gene tumor RNA plus arm and PFS/ORR from IMmotion151/150 or JAVELIN Renal 101.
**Why it matters:** it is the only route to the word "predictive." The project has verified there is no public shortcut — unlike IMvigor210, neither IMmotion trial has a public processed-expression release, and published signature scores are insufficient because the project's own PT score cannot be recomputed from someone else's summary numbers.
**Status:** blocked. Access path mapped, DAC identified, interaction model pre-registered, request email drafted. No evidence of a sent request or response in the repository.
**Where solved:** outside the project — a formal data-access application or a collaboration.

### 9.8 Release engineering

**Missing:** pinned lockfile, input checksums enforced (not merely recorded), tests for the analysis code, CI.
**Why it matters:** it does not block any scientific claim, but it does block anyone else reproducing the chain reliably.
**Closure looks like:** a lockfile plus a CI job that runs `benchmark.py` and asserts the gates.

---

## 10. Validation and evidence

| Mechanism | What it validates | What it does not | How convincing |
|---|---|---|---|
| **Planted-truth synthetic benchmark with 3 gates** | That the detector ranks planted rewiring above background (AUROC 0.80) and does not manufacture calls from composition shifts, loud DE genes, or nothing at all (all FCRs ≤ 0.017) | Anything about real transcriptomic data — non-Gaussian marginals, batch effects, realistic correlation structure, unequal variances | Strong for what it covers; it is a *development* benchmark on fixed seeds that were inspected during selection, and the README says so |
| **Sample-size sweep** (`run_benchmark.py`, n = 5→200) | The operating regime: chance at n = 5, strong ranking by n ≈ 50–100 | Real-data power | Useful and honest; it is what retired the project's own n = 5 predecessor |
| **Schoenfeld PH tests** | Whether the Cox proportionality assumption holds per term | Model specification, unmeasured confounding | Applied to every Cox in the current scripts; it *caught* a stage PH violation, which was then handled by stratification |
| **Bootstrap out-of-bag ΔC-index** | Whether a term adds out-of-sample discrimination | Calibration; the confound structure | The single most load-bearing validation in the repository — it is what killed the network-coordination score (−0.0003) and what showed the PT module does not beat Büttner (+0.0041, CI crossing zero) |
| **External cohort (CPTAC)** | Direction and effect-size replication of the PT prognostic effect at RNA *and* protein | Significance (21 events); and it is currently computed on a contaminated z-reference | Weak-to-moderate, and framed as such in the report |
| **Selection/inference cell split** | That the single-cell rewiring fraction is not manufactured by variance-based panel selection | The donor-confounded null (§9.4) | Good, targeted design |
| **Within-donor paired deltas** | The coordination change with donor identity removed, for 2 donors | Generalization beyond those 2 | Small but the cleanest single-cell evidence available in this cohort |
| **Exact one-sided MWU at the patient level** | A distribution-free statement about 7 vs 3 units | Anything finer — the design's p-value floor *is* the reported headline (0.0083) | Appropriate for the design; the discreteness is a real limit |
| **Two independent nulls in the timing analysis** | Null-B (clock permutation) tests timing; Null-A (within-window shuffle) tests that measured coordination is real rather than an estimator artifact | — | Well-designed; it produced a null and the null was reported |
| **Size-matched random gene sets + OXPHOS/EMT controls** | Specificity of the glycolysis timing signal | — | Decisive here: observed Area exceeded only 46% of random size-matched sets |
| **Random ligand–receptor pair control** | Whether curated LR pairs beat random pairs from the same measured gene pool | Direction or causality of signaling | Appropriate; mean-strength p = 0.144, best-pair p = 0.042 |
| **Consensus clustering with pre-declared k-selection + cross-cohort ARI** | Whether discrete states are stable and replicate | — | Well-executed; it returned "continuum," and the continuum was adopted |
| **Prior-art reconstruction (Büttner)** | Whether the new module beats an established score | Whether either is confounded by the same thing (both are normal-tissue-fraction-sensitive) | Rare and valuable to have done at all; its interpretation is limited by §5.4 |
| **`hne_pipeline/tests/smoke_test.py`** | Patient-level CV has no leakage; H1/H2/H3 run and behave on synthetic data with known structure; gated-attention math; grade-residual leakage-safety | Anything about real slides, real embeddings, or the encoder | Executed during this audit: ALL PASS. It is exactly the right pre-GPU test, and it is the repository's only test file |

**Outputs with little or no independent validation:**

- The **silent-shifter gene lists** (`FPR3`, `SLC16A3`, `SNORD17` recurring across all three aggressiveness contrasts). The only cross-omic check ever run on a silent-shifter set was on the *legacy 60-gene* set and was negative; the current sets have never been validated against protein, phospho, or an external cohort.
- The **491/800 patient-level rewired-gene count**, given §9.4.
- The **CPTAC module scores**, given §9.3.
- **Every H&E claim** — no result exists.

**Validation that is not yet relevant:** site/scanner batch checks, attention-map interpretation, and the H2 slide-purity null model all become live only once embeddings exist. They are pre-declared in `STUDY_PLAN.md` §6 rather than deferred silently.

---

## 11. Important technical decisions and project evolution

Reconstructed from 98 commits, three LaTeX documents, five planning documents, and the artifact timestamps.

**Phase 0 — RRRM-2 kidney transcriptome (2025-12-15 → 2026-05-20).** The repository begins as `RRRM2_Kidney_Transcriptome`: NASA GeneLab rodent kidney spaceflight multi-omics (OSD-462 / OSD-771). The commit history covers deconvolution work (MuSiC two-stage, DCT subtype splitting, marker discovery, hybrid single-cell references), node2vec network embedding (2026-01-14), LIONESS, GSEA, contrast-vector frameworks, manuscript versions through v10, a repository statistical audit (2026-04-24), and a remediation pass (2026-05-05). The design had **n = 5 per condition**. None of these files survive in the current tree; the history does.

**The pivot (2026-05-22 → 2026-05-23).** Within two days the project changes subject. `12da22e` adds a synthetic ground-truth benchmark; `5c3f9df` adds the autoresearch harness. The stated reason, in `methodology_benchmark/README.md`, is that a metric based on real-data discovery counts is an automated p-hacking loop, and that the only safe objective is planted truth with hard gates. The sweep then *quantifies* the predecessor's weakness: AUROC 0.52 at n = 5 — "RRRM-2's n = 5-per-cell network results genuinely cannot be trusted" — and identifies the cancer-scale regime (n ≈ 100–600) as where the method has power. **Effect:** the project moved to a cohort where its own method could work, and brought a calibration harness with it.

**Autoresearch iterations (2026-05-23 → 2026-05-24).** Individually committed with outcomes: Fisher-z (kept), pooled null (kept — the fix for the sensitivity-0.00 diagnosis), top-k 30→120 (kept), PCA k = 1 then k = 3 (kept), bMIND deconvolution (**tested, does not win** — the commit says so in its title). **Effect:** a documented, auditable method-development trail in which rejected ideas are visible.

**Redefinition of the estimand (`9fb7440`).** "Silent shifter" moves from "not significantly DE" to "positively equivalent under TOST," and a composition gate is added to the benchmark. **Effect:** the target became a claim that can be positively evidenced rather than an absence of evidence.

**First real-data findings and the first retraction (2026-05-23 → 05-24).** `69d26cd` "VHL dominates at matched power" is superseded the same day by `898cf61` "**VHL silent-shifter hypoxia enrichment is a DE-filter power artifact**." **Effect:** the driver-mutation line was correctly identified as a power/composition artifact; under the final composition-adjusted method VHL, BAP1, and SETD2 all call zero rewired genes.

**Reframing the contribution (`d1e79be`).** The scope report is rewritten so that "the autoresearch harness is the contribution" rather than the ccRCC discoveries. **Effect:** the project stopped claiming discoveries it could not support.

**Single-cell entry with the confound named up front (2026-05-24).** `62a60e4` is committed with "(confounded, labelled as such)" *in the commit title*, then corrected by technical-covariate adjustment and translation-axis regression. `writeup/single_cell_ccrcc_path.md` is the design memo, and it states the trap in advance: single-cell removes the composition confound by construction and reintroduces the sample-size problem, because the unit of replication is the patient, not the cell — "it re-creates the exact n = 5 problem that sank the original RRRM-2 kidney project."

**Repository re-initialization (2026-06-12).** The tree becomes ccRCC-only.

**The remediation pass (2026-06-26).** Ten concerns, a decision memo with literature citations, a written analysis plan with a single pre-specified primary endpoint, a provenance manifest, and one method state for every regenerated artifact. **Effect:** this is where the project's claims became auditable, and it is also where the headline changed: at the patient level the glycolysis-coordination transition is robust (7/7, p = 0.008) but **PT-identity coordination is not** (1/7, p = 0.19).

**The sign audit (2026-06-30).** The project had been operating on the shorthand "PT-low = HIF/glycolytic." `module_axes.py` looks for a scoring or module-definition inversion bug, finds none, and reports that PT-identity correlates **positively** with HIF (+0.473), glycolysis (+0.412), and angiogenesis (+0.474) after adjustment, and that removing FBP1 does not change the signs. **Effect:** hypothesis H5 was rejected; the defensible PT-low pole was redefined as myeloid/stromal/EMT. A later refinement (the metabolic-amplitude covariate) shows glycolysis collapses to ≈ 0 while FAO survives at +0.63 — reframing PT identity as *oxidative/FAO competence* rather than a glycolysis contrast. The audit notes that the amplitude composite contains the axes it adjusts, so part of that shrinkage is mechanical.

**The formal bound (2026-06-29).** After the empirical finding that the network score adds nothing, the question is answered in general: `network_information_bound.tex`. **Effect:** the project stopped trying to make a network statistic out-inform expression and started looking for an external modality. This is the single most consequential decision in the repository's history.

**Escape-hatch attempts, both honest (2026-07-01).** The ligand–receptor analysis (external LR knowledge as the Z) returns 1/26 pairs at q ≤ 0.10. The coordination-timing analysis (two moments of the same X, so not DPI-bounded) returns a documented null. **Effect:** two candidate escapes were tried and reported as weak/null rather than promoted.

**Dataset triage and the imaging pivot (2026-07-01 → 07-02).** `DATASET_OPPORTUNITIES.md` triages what is actually accessible; `IMMOTION_DATA_ACCESS.md` verifies E6 is controlled-access and pre-registers the interaction; `pathology_manifest.py` runs and produces the 510-slide manifest with size accounting; `freeze_hne_labels.py` freezes the labels *before* any image is touched. **Effect:** the project committed to morphology as the independent channel and locked the labels first.

**Pipeline construction (2026-07-16 → 07-17).** `hne_pipeline/` is written and committed: config, manifest, tiling, embedding, cloud streaming, ABMIL, evaluation, smoke test, GCP cost document.

**Self-audit (2026-08-16, untracked).** A repo-wide critique ordered by consequence, containing algebraically-proved and empirically-verified findings, plus a 9-item costed fix list — with §C, the H&E study, flagged as "the one that matters most right now" and an explicit recommendation to spend half a day on purity before spending GPU hours. Written alongside `smoke_5_slides.sh`.

---

## 12. Failures, limitations, and unresolved problems

### Major — these change what the currently implemented portion can claim

1. **Normal-PT admixture is not controlled anywhere** (§5.4, §9.1). Affects every PT result, the Büttner head-to-head's interpretation, and the frozen imaging label.
2. **The purity proxy creates an exact algebraic tautology.** `purity_proxy = (z_immune + z_stromal)/2` forces `r(pt, immune | purity) ≡ −r(pt, stromal | purity)` for any data. Visible in `module_axes_report.md` as +0.311 / −0.311 with identical q = 7.5e-13. Those are one number and its negation, and they inflate the BH family by two perfectly dependent tests.
3. **CPTAC scores are computed on a contaminated z-reference** (§9.3). Verified: 110 tumors + 75 `.N` rows, no filter.
4. **The single-cell donor-variability null is biased by construction** (§5.3, §9.4). Likely the main driver of the 491/800 headline. The same test also runs unpaired MWU on groups sharing two donors, and operates on ~8 distinct achievable p-values across 800 BH-corrected tests.
5. **BH families are built from heavily overlapping gene sets.** `GLYCOLYSIS` is a strict 14/14 subset of `HYPOXIA_GLYCOLYSIS`; `VEGF_LIGAND_HYPOXIA` shares 7/9 genes with `HIF_TARGET`. `module_axes.py` and `therapeutic_axes.py` BH-correct these as if independent. No MSigDB Hallmark or published HIF metagene sensitivity analysis exists anywhere, on the axis the project turns on.
6. **The metabolic-amplitude control is partly self-adjustment** (§5.2, §11). The conclusion "glycolysis is mostly amplitude" is not established by that test as constructed.
7. **A committed artifact contains a false claim.** `module_axes_report.md` states that the leave-one-out PT score is used in survival to avoid tautology. `survival_full.py` computes `pt_no_fbp1` (line 41), z-scores it (line 53), and never puts it in a model — every rung of the ladder, the stratified sensitivity model, and all three `boot_gain` calls use full `pt_identity`. `buttner_headtohead.py` likewise. Given r(pt_identity, FBP1) = +0.777 and FBP1 being 1/11 of the module, this is not cosmetic. Verified during this audit.
8. **`bulk_module_report.md` is a stale artifact presenting counter-literature results as current** (§3C). Its `hypoxia_glycolysis` HR 0.81 and its "VHL-mutant tumors are higher on both hypoxia/glycolysis and PT-identity" are both consistent with the amplitude confound identified later, and the report was never withdrawn. Its source script is orphaned from the runner.
9. **The README's headline benchmark table is stale.** Verified during this audit: the current committed default (`EQUIV_MARGIN_MODE="standardized"`) yields benchmark_score **0.4730**, sensitivity **0.1426**, AUROC 0.8035, gates PASS. The README's table (score 0.5684, sensitivity 0.3333, null 0.0230, DE 0.0056, comp 0.0273) reproduces **exactly** under `EQUIV_MARGIN_MODE="absolute"` — i.e. the pre-remediation setting. `PROVENANCE.md`'s gate figures (0.017 / 0.003 / 0.010, AUROC 0.803) do match the current default. So one document is current and the other is not, and they disagree about the project's headline methods number.
10. **Driver status has no copy-number component** (§9.6).

### Secondary — worth fixing, do not change the current interpretation

- `spearman_to_ref` uses `argsort().argsort()`, breaking ties by gene index rather than averaging; on log2-TPM with a large low block this induces spurious positive correlation inside the tied block. The inline comment "ties ok at G~2e4" is not right.
- `df[~df.index.duplicated(keep="first")]` on Ensembl→symbol collapse appears in four files with no count reported and no aggregation rule.
- The four-state classifier is not a balanced 2×2 (§3B); duplicated verbatim in `published_signature_alignment.py`.
- `pt_state_classifier.py` line 68 asserts that a single amplitude factor can only induce same-sign couplings, so the opposite-signed myeloid arm is "amplitude-robust by construction." That holds only if the latent factor loads positively on every module; a factor with opposite-sign loadings on PT and myeloid produces exactly the observed pattern. As written it is not a proof.
- `pt_state_classifier.py` applies no multiplicity correction across the four-state Cox terms, the amplitude table, or the mediation ladder.
- `evaluate.py` fits the headline Cox unpenalized and the bootstrap models with `penalizer=0.1`.
- `train_mil.py`: 2,000 tiles at train vs 4,000 at test for an attention-pooling layer; fixed 50 epochs, no validation split, no early stopping, across 25 fits.
- `scrna_patient_level.py` residualizes technical covariates on the pooled normal+malignant matrix; since group correlates with UMI/gene count/MT%/ribo, the estimated slopes are group-confounded.
- `bulk_module_report.md` prints `mean X (high) vs Y (low)` under a label reading `"grade G1/G2 vs G3/G4"` — value order reversed relative to the label.
- Four byte-identical or near-identical `bh()` implementations across `module_axes.py`, `therapeutic_axes.py`, `cptac_validate.py`, and `ligand_receptor_pt_myeloid.py`.
- `.gitignore` still carries the RRRM-2 header and paths.
- No pinned environment; no CI; the only test file covers the imaging arm.

### Expected incompleteness — absent because development has not reached them

- H&E slides, tiles, embeddings, OOF predictions, and H1/H2/H3 results.
- E2 deconvolution, E4 FAO sub-study, E7 DepMap layer, E8 network-value test.
- E6 treated-cohort data (blocked externally, not by the author).
- A second external RNA cohort.
- A manuscript. Three LaTeX documents exist — `network_information_bound.tex` (complete and self-contained), `project_summary.tex` (a complete internal summary), and `scope_report.tex` (superseded, May 2026) — but no submission draft.

**Already known and being addressed:** every item in the "Major" list except #7 and #9 appears on the author's own `AUDIT_2026-08-16.md` fix list with a cost estimate and an ordering; #7 *is* item 6 on that list. Item #9 (the README/PROVENANCE benchmark disagreement) is newly identified in this audit.

---

## 13. Actual technical ambition

The project is building a **multimodal, cross-cohort evidence chain for a single tumor-state axis in ccRCC**, where each layer is an independent information source and the claim is only allowed to strengthen where layers agree.

The components exist because of a specific chain of reasoning that is documented in the repository:

1. A network statistic needs calibrated error rates before it means anything → the gated synthetic harness.
2. Applied to real bulk data, the network layer's discoveries dissolve under composition adjustment → the a-priori module layer replaces the discovery layer.
3. The surviving signal is a PT differentiation axis, and it is prognostic → the survival layer with PH, bootstrap OOB, and prior-art head-to-head.
4. But the network *representation* of that axis adds nothing → proved in general by the information bound.
5. Therefore the next real evidence must come from outside the expression matrix → single-cell intercellular signalling (weak), coordination timing (null), and finally **morphology**.
6. And the only test that would earn the word "predictive" needs treated-cohort data → E6, mapped, pre-registered, and blocked on access.

When the chain is complete, what becomes possible that is not possible now: placing a ccRCC tumor on a differentiation axis from **either** its RNA **or** its diagnostic slide, with a quantified answer to whether the image adds prognostic information beyond what a pathologist's ISUP grade already encodes, and with the axis's molecular coupling structure shown to survive the modality change.

**How much of that ambition is in the repository today:** roughly the first five steps, completed and documented, plus a complete but unexecuted sixth. The RNA/protein evidence layers are done. The formal bound is done. The morphology layer is built and untested. The treated-cohort layer is blocked externally.

**Is current development moving toward it:** yes, and the last three months of activity are consistent with exactly one thing — preparing to execute the embedding pass. The July work built the pipeline; the August work audited the repository for what would invalidate the imaging result and wrote a pre-flight GPU sanity script.

**Alignment between intent and structural capability:** aligned, with one caveat that the author has already identified. The architecture supports the endpoint by addition. The caveat is §5.4/§9.1: if the frozen PT label is substantially a normal-tissue-fraction measurement, then H1 can succeed for the wrong reason and H2's increment has a live alternative explanation. The project knows this — the audit says so and recommends spending half a day on purity before spending GPU hours — but the fix is not yet made, and it is the one place where a current artifact (the frozen label) would need revisiting rather than extending.

---

## 14. Project scale

| Measure | Value |
|---|---|
| Commits | 98 (2025-12-15 → 2026-07-17), single author |
| Tracked files | 185 |
| Project Python files (excl. `.venv`) | 46 |
| Project Python LOC | ~6,955 |
| — `ccrcc_analysis/` | 28 files, ~3,900 LOC |
| — `methodology_benchmark/` | 6 files, ~950 LOC |
| — `hne_pipeline/` | 8 files, ~640 LOC |
| — `run_all.py`, `ccrcc_data/` | 3 files, ~350 LOC |
| Markdown documents | 45 (9 root-level planning/method docs; 14 generated result reports) |
| LaTeX documents | 3 (`network_information_bound.tex` 24 KB, `project_summary.tex` 14 KB, `scope_report.tex` 17 KB), all compiled to PDF |
| Committed result CSVs | ~20 |
| Committed figures | 2 PNG (KM curve, coordination-timing panel) |
| A-priori gene modules defined | 21 across `MODULES` (9), `THERAPEUTIC` (8), `PUBLISHED` (4) |
| Curated ligand–receptor pairs | 44 candidate (43 measured, 26 with ≥5% bilateral detection) |
| Bibliography | 108 DOIs; 43 local PDFs |
| TCGA-KIRC | 60,483 genes × 610 samples → 533 tumors + 72 normals; 1,200-gene panel; 529 with survival, 173 events |
| CPTAC ccRCC | 110 tumors, 21 deaths; RNA + protein + phospho + clinical |
| GSE159115 | 14 CellRanger H5; 9,139 malignant cells / 7 patients; 1,941 normal PT cells / 3 usable donors; 1,500-gene panel, 800 used |
| TCGA-KIRC WSI | 2,173 slide files; 513 DX cases; 510 RNA-overlap (434.1 GiB); pilot48 = 20.5 GiB; smoke8 = 1.4 GiB |
| Frozen imaging labels | 533 patients × 6 continuous + 6 clinical columns |
| Methodology knobs | 16, all logged into every run's `metadata.json` |
| Benchmark evaluation panel | 3 sample sizes × 3 seeds × {signal, null} = 18 simulations per run; 21.3 s |
| Rewiring statistics implemented | 3 (`edge_sum` default, `lioness`, `spectral`) |
| Composition adjustments implemented | 5 (`pca` default, `none`, `proportions`, `deconvolve`, `bmind`) |
| `run_all.py` pipeline steps | 17 + benchmark |
| Test files | 1 (`hne_pipeline/tests/smoke_test.py`, 6 checks) |
| Repository size | 1.9 GB working tree (607 MB `.git`) |

---

## 15. External dependencies vs. project work

**NumPy / SciPy.** Perform SVD, NNLS, t-distribution CDFs, exact Mann-Whitney, Pearson correlation, and least squares. The project defines the estimand (skeleton-weighted edge-sum of Fisher-z differences), the null construction (fixed skeleton across permutations, per-gene standardization, cross-gene pooling), the equivalence procedure and its per-assay margin, the composition-adjustment forms, and the decision rule. `bh_fdr`, `build_skeleton`, `_edge_sum_stat`, `lioness_node_strength`, `_spectral_embed`, `_procrustes`, `equivalence_margin`, `equivalence_pvalue`, and the AUROC-by-Mann-Whitney-U implementation are written in the repository.

**lifelines.** Fits Cox models, runs Schoenfeld PH tests, and computes concordance. The project defines the model ladder (M1–M7), the covariate sets, the primary-vs-secondary endpoint structure, the LR-test comparisons, the stage-stratified PH remedy, and — importantly — the **bootstrap out-of-bag ΔC-index procedure**, which is written from scratch in `survival_full.py::boot_gain`, `buttner_headtohead.py::boot_gain`, and `evaluate.py::h2_beat_grade`. That procedure is what produced the project's most decisive negatives.

**scikit-learn.** Provides KMeans, silhouette, and adjusted Rand index for `classifier_states.py`. The project defines the consensus-clustering resampling scheme (R = 600 at 80% subsample), the PAC-based k-selection rule declared in advance, the amplitude-controlled feature space, and the TCGA→CPTAC centroid-transfer replication test.

**UNI / CONCH (MahmoodLab, HuggingFace, gated).** Frozen encoders producing tile embeddings; **no encoder training occurs**. The project defines the tiling policy (256 px at ~0.5 µm/px, HSV-saturation tissue mask, 4,000-tile cap, coordinates-only storage so tile images never hit disk), the bag construction (all of a patient's slides concatenated), the attention-MIL head, the multi-output regression target set, the strict patient-level CV, the leakage assertions, the train-fold-only standardization, and the entire hypothesis and statistical structure.

**PyTorch / timm / h5py / OpenSlide / Pillow.** Autograd, model loading, bag storage, whole-slide I/O, image handling. The `GatedABMIL` module (Ilse et al. 2018 gated attention, multi-output regression head) is implemented in the repository, as are the CV splitter, the leakage assertion, and the leakage-safe grade-residual target.

**GDC API, UCSC Xena, GEO, the `cptac` package, Google Cloud Storage.** Data sources and transports. The project writes the queries and filters, the barcode-parsing and sample-type logic, the patient-level de-duplication rule, the 10x H5 reader, the annotation joins, the gene-panel construction, and the manifest/stratification logic (`pathology_manifest.py`'s quadrant-stratified pilot selection with a size-vs-margin ranking is the project's own design).

**Published biology and methods.** IMmotion150/151 and JAVELIN Renal 101 signature *definitions* are transcribed from the papers; Büttner et al.'s scoring concept is *reconstructed* (as a genome-wide Spearman similarity to the mean normal-adjacent profile) rather than obtained; Squair et al. 2021 and Lakens 2017/2018 supply the rationale for two remediation decisions; Levy–Goldberg/NetMF and the orthogonal-Procrustes solution are cited and re-proved in the LaTeX note; Ilse et al. 2018 supplies the attention formulation; Karpathy's `autoresearch` supplies the harness structure. The gene-module contents, the module-scoring convention, the axis taxonomy, the LR pair curation, and every mapping between them are the project's.

**AI-assisted development.** The repository contains an autoresearch instruction file written for a coding agent, and `agents_instruction.md` existed in the predecessor project. Where an agent contributed implementation, the technical substance still lies in the problem definition, the simulator design and its adversarial confounder classes, the absolute-gate rule that makes the loop method development rather than p-hacking, the estimand redefinition, the diagnosis of the permutation-floor/multiplicity collision, the identification and retraction of the VHL artifact, the ten-concern remediation and its literature-grounded decisions, the derivation of the information bound, and the decision to pivot to an independent modality because of it. Those are the load-bearing contributions, and the commit history records them as sequential decisions with stated reasons.

---

## 16. Evidence useful for future recommendation letters and applications

Factual items only, with locations.

**Technical independence**
- Wrote the autoresearch harness's integrity rules (`methodology_benchmark/program.md`) — including "the gates are absolute" and "never tune against real data" — before running the optimization loop, and the commit history shows the loop was run under them.
- Diagnosed, unprompted, that the predecessor RRRM-2 design (n = 5 per condition) could not support its network claims, then *quantified* it with a sample-size sweep showing AUROC 0.52 at n = 5, and moved the work to a cohort scale where the method has power.
- Wrote a repository-wide self-audit (`AUDIT_2026-08-16.md`) covering all 28 scripts and the committed artifacts, ordered by consequence, with a costed 9-item fix list.
- Built the entire H&E study — hypotheses, confound declarations, pipeline, cloud cost architecture, statistical harness, smoke test — as a self-designed extension, not an assigned task.

**Technical depth**
- Derived and proved an information-theoretic bound on the project's own central method (`writeup/network_information_bound.tex`): 3 theorems, 4 propositions, 1 lemma, 1 corollary, with proofs, including the DPI chain, the differential-correlation variance result, the BH permutation-floor calculation, the linear-functional-contrasts-are-DE proposition, and the skip-gram = shifted-PMI factorization.
- Diagnosed and fixed a permutation-resolution / multiple-testing collision (sensitivity 0.00 despite AUROC 0.96) by pooling per-gene-standardized permutation statistics.
- Designed a pseudobulk simulator in which rewiring is planted inside one compartment while three distinct confounder classes are planted alongside it, each with its own invalidating gate.
- Re-implemented single-cell inference at the correct experimental unit (7 patients / 3 donors, exact MWU, within-donor paired deltas) after diagnosing cell-level permutation as pseudo-replication, citing Squair et al. 2021.
- Implemented, from scratch, the bootstrap out-of-bag ΔC-index procedure used in three separate scripts as the decisive incremental-value test.
- Designed the coordination-timing analysis with an orthogonal clock (verified gene-disjoint), equal-cell-count windows to match second-moment estimator bias, two distinct nulls, size-matched random-set specificity, and biological controls.

**Persistence and debugging**
- The single-cell arm required four sequential corrections: a first pass committed *labelled as confounded*, then technical-covariate residualization, then translation-axis (ribosomal) regression, then a full re-implementation at the patient level.
- The composition confound required five implemented adjustment strategies benchmarked against each other before settling on the simplest one that passed the gates; the most sophisticated (bMIND-style regularized deconvolution) lost and was committed as a recorded negative.
- The sign audit: rather than accepting a convenient shorthand ("PT-low = HIF/glycolytic") that had propagated through the project, wrote a script specifically to look for a scoring inversion bug, found none, and rejected the hypothesis on the evidence.

**Research and engineering judgment**
- Retracted a positive finding within the same working session: "VHL dominates at matched power" → "VHL silent-shifter hypoxia enrichment is a DE-filter power artifact."
- Reported the network-coordination score — the project's own namesake construct — as adding nothing (bootstrap OOB ΔC = −0.0003).
- Reconstructed the competing prior-art score and reported the head-to-head as *equivalent, not superior*, writing in the summary that "the prognostic novelty is parsimony + mechanism, not better prediction."
- Ran a consensus-clustering analysis with a pre-declared stability rule and adopted its answer ("continuum is the honest representation") against the more publishable alternative of discrete states.
- Reported the coordination-timing analysis as null: "Lead does NOT survive the honest design… do not build on it."
- Pre-committed a novelty table in `STUDY_PLAN.md` marking three of its own four candidate H&E claims **"Not novel"**, and designated as primary the single hardest test (beat ISUP grade).
- Verified against primary sources that neither IMmotion trial has a public expression release and that published signature scores are insufficient for the intended test — a negative finding about data availability, documented rather than worked around.
- Recommended in the self-audit that ~half a day of purity work precede any GPU spend, on the grounds that discovering the label is composition is much cheaper before training than after.

**Initiative**
- Pivoted an entire project's subject matter (rodent spaceflight kidney → human ccRCC) in response to a power analysis of its own method.
- Wrote nine forward research extensions (`RESEARCH_EXTENSIONS.md`) at the same rigor bar as the remediation, each with design, confound controls, statistics, validation, confirm/refute criteria, feasibility, and an explicitly stated honest ceiling — then implemented E1 and E3 and reported both.
- Designed the multimodal architecture (frozen RNA labels → image model → survival comparison on identical statistical footing) and is implementing it incrementally, with the label freeze deliberately performed and timestamped before any image was touched.
- Wrote a costed cloud-execution plan exploiting the fact that TCGA slides already sit in an open GCS bucket, so a same-region GPU VM streams and discards rather than transferring a terabyte.

**Collaboration or mentorship**
- Not determinable from the artifacts. The commit history has a single author (`Ibrahim Shahid <ibrahimthetechguy@gmail.com>`) apart from one 2026-02 Copilot-assisted PR branch in the predecessor project. `immotion_access_email.md` notes that a PI/faculty sponsor and institutional email would materially improve data-access odds, phrased as a gap to address; there is no evidence in the repository of a current mentor or collaborator.

**Tangible outputs**
- A calibrated, gated methodology package that reproduces in 21 seconds.
- 14 generated result reports and ~20 result tables under one documented method state, with a provenance manifest.
- Three compiled LaTeX documents, including a self-contained mathematical note with complete proofs.
- A frozen 533-patient multimodal label set with a JSON definitions/provenance record.
- A complete, smoke-tested computational-pathology pipeline with a costed cloud execution plan.
- A 510-slide GDC manifest with size accounting and stratified pilot/smoke subsets.
- A 108-DOI curated bibliography.
- A repository-wide technical audit with a prioritized fix list.
- A drafted, routed data-access request with a pre-registered analysis for the blocked test.

---

## 17. Factual characterizations for later use

1. Built a differential-co-expression ("network rewiring") detector and developed it against a self-designed pseudobulk simulator with planted ground truth and three adversarial confounder classes, each behind a hard false-call-rate gate; the current configuration reproduces AUROC 0.80 with all gates passing in 21 seconds.
2. Diagnosed that the detector's permutation p-value floor collided with Benjamini–Hochberg correction (sensitivity 0.00 despite AUROC 0.96) and fixed it by pooling per-gene-standardized permutation statistics across genes.
3. Applied the method plus a set of a-priori literature-curated gene modules to TCGA-KIRC (533 tumors), CPTAC ccRCC (110 tumors, RNA + protein), and GSE159115 single-cell RNA-seq (9,139 malignant cells from 7 patients, 1,941 normal proximal-tubule cells from 3 donors), and established a prognostic proximal-tubule differentiation axis (Cox HR 0.644 per SD, C-index 0.741 → 0.759, PH-checked, stage-stratified sensitivity HR 0.659, direction-consistent in CPTAC at both RNA and protein).
4. Re-implemented the single-cell analysis at the patient level after diagnosing cell-level permutation as pseudo-replication, and reported the resulting change in the headline: glycolysis-module coordination rises in 7/7 patients above every normal donor (exact MWU p = 0.008), while PT-identity coordination does not (1/7, p = 0.19).
5. Carried out a ten-item methodological remediation with a written decision memo, a pre-declared analysis plan with multiplicity families and a single primary endpoint, and a provenance manifest binding every regenerated artifact to one method state.
6. Reported a series of decisive negatives against the project's own hypotheses: the per-patient network-coordination score adds no prognostic value over mean expression (bootstrap out-of-bag ΔC = −0.0003); the 11-gene module does not beat a reconstructed genome-wide prior-art score (+0.0041, CI crossing zero); discrete tumor states are not consensus-stable and do not replicate TCGA→CPTAC (PAC 0.245, ARI 0.33), so the continuum was adopted; glycolytic coordination does not measurably lead glycolytic level along the differentiation trajectory.
7. Wrote and proved a formal information-theoretic bound showing that any statistic deterministically derived from an expression matrix cannot carry more information about an outcome than the matrix itself, together with the supporting variance, multiplicity-floor, and linear-functional results — and used it to redirect the project toward an external modality.
8. Designed and implemented, on that basis, a computational-pathology study predicting frozen RNA-defined module scores from TCGA-KIRC diagnostic H&E slides via frozen foundation-model tile embeddings and a trained attention-MIL head, with labels frozen and timestamped before any image was processed, a pre-registered primary hypothesis (image-derived PT axis prognostic beyond age, sex, ISUP grade, and stage), strict patient-level cross-validation with verified leakage control, and a costed cloud execution plan. **The pipeline is code-complete and smoke-tested; no slides have been embedded and no results exist yet.**
9. Produced a repository-wide technical audit of all 28 analysis scripts and the committed artifacts, including an algebraic proof that the project's own purity proxy forces two of its reported correlations to be exact negatives of each other, and a measured demonstration that 75 normal-adjacent samples contaminate the z-score reference in the project's only external validation cohort.
10. Redirected the project from a rodent spaceflight kidney transcriptome study (n = 5 per condition) to human ccRCC after quantifying, with a synthetic sample-size sweep, that the network method is at chance below n ≈ 20 per group.

---

## 18. Canonical project fact sheet

**Project** — `ccRCC_Network_Rewiring`

**Project type** — Computational cancer-genomics research spanning statistical-methodology development, applied multi-cohort bioinformatics, a formal mathematical analysis, and an in-progress computational-pathology / deep-learning study.

**Primary objective** — Determine whether a proximal-tubule differentiation axis in clear-cell renal cell carcinoma constitutes a reproducible, prognostic, treatment-relevant tumor state, and whether that axis is visible in a modality independent of the RNA matrix it was defined from.

**Current state** — RNA, proteomic, and single-cell evidence layers complete and internally documented; formal information bound complete and proved; H&E morphology pipeline code-complete and smoke-tested with **zero slides processed and no results**; treated-cohort predictive test blocked on controlled-access data. Several committed artifacts are internally inconsistent (§12) and are catalogued in the project's own August 2026 audit.

**What currently exists** — Gated synthetic benchmark + rewiring method (verified reproducing in this audit); TCGA-KIRC preprocessing with patient-level de-duplication; four bulk contrasts + four driver contrasts; 21 a-priori gene modules and a shared scoring layer; Cox survival ladder with PH diagnostics, stage-stratified sensitivity, and bootstrap out-of-bag ΔC-index; prior-art head-to-head; patient-level single-cell inference with panel-split and paired-donor checks; CPTAC RNA + protein external replication; treatment-axis mapping onto exact IMmotion/JAVELIN signatures; consensus-clustering state-stability test; ligand–receptor and coordination-timing analyses (both reported weak/null); a proved information-theoretic bound; a provenance-stamped runner; a frozen 533-patient imaging label set; a complete H&E pipeline with cloud execution plan; a 108-DOI bibliography; a repository-wide self-audit.

**What is currently under implementation** — The H&E morphology study's execution phase: stream/tile/embed ~510 diagnostic slides (434 GiB) with frozen UNI embeddings, train 25 attention-MIL fits under patient-level CV, and produce H1/H2/H3. Most recent activity (2026-08-16): a repo-wide audit and a 5-slide pre-flight GPU sanity script.

**Intended completed system** — A multimodal evidence chain in which a ccRCC tumor is placed on a differentiation axis from RNA and/or a diagnostic H&E slide, with the prognostic claim purity-adjusted and replicated across ≥ 2 external cohorts, the morphology claim resolved against ISUP grade with an explicit slide-composition null model, the molecular coupling shown to survive the modality change, and — conditional on data access — a pre-registered `arm × PT_state` interaction in a treated trial cohort.

**Definition of "done"** — H1/H2/H3 answered either way with pre-specified statistics; PT axis adjusted by a published purity estimate rather than a 20-gene proxy; CPTAC scores recomputed on a tumor-only reference; single-cell null corrected to a self-excluding reference; tumor-intrinsic vs compositional effects separated by deconvolution; a second external RNA cohort added; everything regenerating from `run_all.py` under a pinned environment with enforced input hashes. "Predictive biomarker" is earned only via E6; without it, the declared ceiling is "treatment-relevant state."

**Inputs** — TCGA-KIRC STAR TPM (60,483 × 610) + clinical + grade matrix + WXS somatic calls; CPTAC ccRCC RNA/protein/phospho/clinical (110 tumors, 21 deaths); GSE159115 14 CellRanger H5 + annotations; TCGA-KIRC GDC slide metadata (2,173 files, 510 RNA-overlap DX slides, 434.1 GiB); 43 literature PDFs.

**Core process** — Preprocess → composition/latent-factor adjust → build a fixed pooled top-k co-expression skeleton → per-gene Fisher-z edge-sum rewiring statistic → pooled standardized permutation null → BH → TOST expression-equivalence → silent-shifter call; **in parallel**, score a-priori modules → partial correlations with family-wide BH → Cox survival with PH diagnostics and bootstrap out-of-bag ΔC-index → cross-cohort and cross-omic replication; **and, in progress**, freeze RNA labels → tile slides → frozen foundation-model embeddings → attention-MIL under patient-level CV → out-of-fold predictions → H1/H2/H3.

**Outputs** — 14 markdown result reports, ~20 result CSVs, 2 figures, 3 compiled LaTeX PDFs, a frozen 533-patient label table with JSON provenance, three GDC slide manifests, timestamped run snapshots with parameter/hash manifests, a 108-DOI bibliography, and a repository-wide audit document.

**Major components** — `methodology_benchmark/` (simulator, method, benchmark, scoring, sweep, agent loop instructions); `ccrcc_analysis/` (28 scripts: preprocessing, contrasts, modules, survival, single-cell, CPTAC, state classification, LR, timing, label freeze, pathology manifest); `hne_pipeline/` (config, manifest, tiling, embedding, cloud streaming, ABMIL, evaluation, smoke test); `run_all.py`; `writeup/` (3 LaTeX documents); planning documents (`ANALYSIS_PLAN`, `METHODS_DECISIONS`, `PROVENANCE`, `RESEARCH_EXTENSIONS`, `DATASET_OPPORTUNITIES`, `IMMOTION_DATA_ACCESS`, `STUDY_PLAN`, `AUDIT_2026-08-16`).

**Key technologies and methods** — Differential co-expression; Fisher-z transformation; top-k correlation skeletons; label-permutation nulls with cross-gene pooling; Benjamini–Hochberg; TOST equivalence with standardized SESOI; PCA/NNLS/deconvolution-based composition adjustment; LIONESS single-sample networks; spectral embedding with Procrustes alignment; node2vec (predecessor project); Cox proportional hazards; Schoenfeld residual tests; bootstrap out-of-bag concordance; exact Mann-Whitney at the patient level; partial correlation; consensus clustering with PAC; adjusted Rand index; multiple-instance learning with gated attention; pathology foundation models (UNI ViT-L 1024-d, CONCH 512-d); OpenSlide tiling; data-processing inequality; skip-gram = shifted-PMI factorization. Python 3.12, NumPy, SciPy, pandas, lifelines, scikit-learn, PyTorch, timm, h5py, OpenSlide, LaTeX.

**My major technical contributions** — See §17.

**Strongest demonstrated capabilities** — A gated, reproducible synthetic-benchmark harness that runs in 21 seconds and refuses runs that manufacture calls from confounders; a prognostic module result with full survival diagnostics, external-cohort direction replication, and an honest head-to-head against reconstructed prior art; patient-level single-cell inference that corrects a pseudo-replication error and reports both numbers; a proved information-theoretic bound on the project's own method; a complete, leakage-verified multimodal study design with labels frozen before any image was touched.

**Major current limitations** — Normal-proximal-tubule admixture is not controlled anywhere, and it threatens the strongest result and the imaging label; the purity proxy creates an exact algebraic tautology between two reported correlations; CPTAC scores are z-scored on a set containing 75 normal-adjacent samples; the single-cell donor null compares the null group against a reference containing its own cells; BH families are built from heavily overlapping gene sets; the metabolic-amplitude control includes the axes it adjusts; one committed artifact makes a false claim about which PT score the survival models use; one stale artifact presents counter-literature results as current; the README's headline benchmark table corresponds to a superseded knob setting; no copy-number data.

**Major unfinished components** — H&E slide acquisition, embedding, training, and results; deconvolution layer (E2); FAO sub-study (E4); DepMap vulnerability layer (E7); network added-value test for state separation (E8); treated-cohort interaction (E6, externally blocked); a second external RNA cohort; pinned environment / CI / analysis-code tests; a manuscript.

**Validation performed** — Planted-truth benchmark with three absolute gates; sample-size sweep; Schoenfeld PH tests on every Cox; bootstrap out-of-bag ΔC-index (three scripts); external CPTAC replication at RNA and protein; selection/inference cell split; within-donor paired deltas; exact patient-level Mann-Whitney; two independent nulls plus random-set specificity and biological controls in the timing analysis; random-pair control in the LR analysis; consensus stability plus cross-cohort ARI for state definition; reconstruction and head-to-head against prior art; a 6-check GPU-free smoke test for the imaging arm (all passing).

**Current development frontier** — Executing the H&E embedding pass; pre-flight sanity script written 2026-08-16, alongside a repository-wide audit whose top recommendation is to resolve the purity confound before spending GPU hours.

**Intended endpoint** — A validated multimodal ccRCC tumor-state definition, resolved against ISUP grade on morphology, replicated across cohorts and modalities, with a pre-registered treated-cohort interaction as the single test that would earn the word "predictive."

**Most important next technical steps** — (1) Pull a published TCGA purity estimate; quantify how much of `pt_identity_no_fbp1` it explains; refit the survival models and the H2 baseline with it. (2) Filter CPTAC `.N` rows before z-scoring at three call sites and regenerate the three affected reports. (3) Run `smoke_5_slides.sh`, then the full embedding pass, then `train_mil.py` and `evaluate.py`. (4) Correct the single-cell donor null to a self-excluding reference and use paired tests where donors overlap. (5) Either use `pt_no_fbp1` in `survival_full.py` / `buttner_headtohead.py` or correct the artifact claim. (6) Reconcile the README benchmark table with the committed knob setting.

**Tangible artifacts and results** — Listed under §16, "Tangible outputs."

**Useful quantitative context** — 98 commits over 8 months; 46 Python files, ~6,955 LOC; 45 markdown documents; 3 compiled LaTeX PDFs; 21 gene modules; 533 TCGA tumors / 110 CPTAC tumors / 11,080 single cells from 7 patients + 3 donors; 510 identified diagnostic slides totalling 434 GiB; 108-DOI bibliography; benchmark AUROC 0.8035 with all gates passing in 21.3 s; headline Cox HR 0.644 [0.554, 0.749] at n = 529 with 173 events.

---

## 19. Concise descriptions

**One sentence.**
`ccRCC_Network_Rewiring` is a computational cancer-genomics project that developed a gated, planted-truth-calibrated differential-co-expression method, used it and a set of a-priori gene modules to establish and stress-test a prognostic proximal-tubule differentiation axis across TCGA-KIRC, CPTAC, and single-cell ccRCC data, proved an information-theoretic ceiling on what any such RNA-derived network statistic can add, and is now building out a computational-pathology arm — code-complete and smoke-tested, no slides yet processed — to test whether that axis is visible on H&E beyond ISUP grade.

**Three sentences.**
The project is intended to become a multimodal evidence chain for a ccRCC proximal-tubule differentiation state, in which the axis is defined from RNA, replicated across cohorts and omic layers, recovered independently from diagnostic H&E morphology, and — conditional on controlled-access trial data — tested for treatment-effect modification. What has been built so far: a differential-co-expression detector developed against a self-designed confounder-adversarial simulator under absolute false-call-rate gates; a complete bulk/single-cell/proteomic analysis layer producing a prognostic PT module (HR 0.644, PH-checked, direction-replicated in CPTAC) alongside a series of decisive negatives about the project's own hypotheses, including that the network representation adds nothing over mean expression; a proved information-theoretic bound explaining why; and a fully implemented, leakage-verified H&E pipeline with labels frozen before any image was touched. What remains: executing the embedding and training pass (no slides processed, no imaging results exist), resolving an unaddressed normal-tissue-admixture confound that threatens both the RNA result and the imaging label, fixing a verified preprocessing contamination in the only external validation cohort, adding a deconvolution layer to separate tumor-intrinsic from compositional effects, and securing treated-cohort data for the one test that would earn the word "predictive."

**Technical paragraph (~180 words).**
`ccRCC_Network_Rewiring` asks whether changes in gene co-expression structure identify meaningful tumor states in clear-cell renal cell carcinoma. The implemented core is a per-gene Fisher-z edge-sum rewiring statistic over a fixed pooled top-k skeleton, with a cross-gene-pooled permutation null, PCA composition adjustment, and a TOST expression-equivalence filter, developed against a pseudobulk simulator that plants rewiring inside one compartment alongside composition, differential-expression, and marker confounders, each behind an absolute false-call-rate gate. Applied to TCGA-KIRC, CPTAC, and GSE159115, the network-discovery layer largely dissolved under composition adjustment; what survived is a proximal-tubule differentiation axis that is prognostic (HR 0.644, PH-checked, CPTAC direction-replicated at RNA and protein) but whose *network* representation adds nothing over mean expression — a result the project then generalized into a proved information-theoretic bound. That bound motivates the active development direction: a computational-pathology arm predicting frozen RNA module labels from TCGA-KIRC diagnostic H&E via frozen foundation-model tile embeddings and attention-MIL, whose primary pre-registered test is whether an image-derived PT axis is prognostic beyond ISUP grade. That pipeline is code-complete and smoke-tested; no slides have been embedded.

---

*Prepared 2026-08-24 from direct inspection of the repository at commit `01bd9a6`, plus two verification runs (`methodology_benchmark/benchmark.py`, `hne_pipeline/tests/smoke_test.py`) executed during the audit.*
