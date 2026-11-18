# 01 Repository audit (sonnet_a)

Audit date: 2026-11-05. Auditor: `sonnet_a`. Scope: discover and report; nothing outside `research_review/` was modified. Defects with IDs (D01 to D29) are in `03_statistical_defects.md`; per-analysis entries are in `02_analysis_inventory.md`; the narrative and the network-hypothesis verdict are in `04_research_timeline.md`.

Convention: "recomputed" means I re-derived the number from a saved table or output with a throwaway script in the session scratchpad. "Not attempted" means I did not try it. A file existing is not treated as evidence that an analysis ran.

---

## 1. Repository state

| Item | Value (verified with git) |
|---|---|
| Branch | `main` |
| HEAD | `e9af89c89eceb2eb2af77cbfc9093ff9390deef9`, "Implementation of H&E Image Pipeline", 2026-11-05 14:14:24 -0500, author ibrahim |
| Previous commits | `01bd9a6` (2026-07-17, "Remediation: add docs, scripts, and artifacts"), `c770d96` (2026-06-12), `1928c16` (2026-06-12), `6e3ea7a` ("initial", 2026-06-12) |
| Total history | 98 commits per PROJECT_REPORT; the log shows an older lineage (RRRM2_Kidney_Transcriptome, spaceflight kidney transcriptome deconvolution, 2025-12-15 to 2026-05-22) followed by the ccRCC work from 2026-05-22 onward |
| Working tree | clean for tracked files; the only untracked path is `research_review/` (created by the coordinator) |
| Uncommitted changes to tracked files | none |
| Tracked files | 487 |
| Ignored but present locally | `CODE_NOTES.md` (explicitly gitignored; exists on disk), `ccrcc_data/` (TCGA, CPTAC, GSE159115), `data/` (embeddings, tiles, imports, external), `**/checkpoints/` (75 `.pt` files in the XPS run), `ccrcc_analysis/artifacts/panel.npz`, `scrna_panel.npz`, `_scrnacache`, `_mutcache`, `*.h5` |
| Test baseline | `.venv/bin/python -m pytest -q tests hne_pipeline/tests ccrcc_analysis/tests`: 78 passed (re-run by me) |
| Environment | `.venv`, Python 3.12.14; scanpy, anndata, gseapy absent (not needed for the saved single-cell cache) |

## 2. The latest commit (`e9af89c`)

Size: 333 files, +137,005 and -1,424 lines. Roughly half of the files are run outputs, annotation-packet templates, and tests; the code and numerical artifacts that matter are listed below.

### 2.1 What it adds

1. A complete H&E morphology pipeline in `hne_pipeline/` (about 7,400 lines): manifest and download (`01_gdc_manifest.py`, `download_gdc_slides.py`, `embed_and_delete.py`, `ledger.py`), embedding extraction (`03_extract_embeddings.py`, `wsi_tiling.py`), embedding audit (`audit_embeddings.py`, `contracts.py`), site-held-out CV (`cv.py`), attention-MIL and ridge training (`train_mil.py`), evaluation (`evaluate.py`), figure rendering, and a second tier of raw-slide QC and annotation tooling (`raw_slide_qc.py`, `grandqc_audit.py`, `artifact_sensitivity.py`, `retained_cohort_analysis.py`, `automated_renal_audit.py`, `renal_texture_model.py`, `slide_annotations.py`, `annotation_sampling.py`, `prepare_annotation_packet.py`).
2. Run outputs for the XPS embeddings: `results/hne_pt_morphology/runs/xps_2026-11-04_v1/` (OOF predictions, H1/H2/H3 tables, report, provenance) and `results/hne_pt_morphology/runs/raw_slides_2026-11-05/` (mounted-drive QC, GrandQC sensitivity, annotation packet, cohort analysis).
3. Purity machinery (`ccrcc_analysis/purity.py`, `purity_analysis.py`) that matches published ABSOLUTE and Aran CPE estimates to the selected RNA specimen.
4. The shared CPTAC loader `ccrcc_analysis/cptac_io.py` that excludes normal-adjacent `.N` rows before any scoring, plus `PT_DIFFERENTIATION_FULL` and `PT_DIFFERENTIATION_NO_FBP1` in `modules.py`.
5. Two internal review documents (`AUDIT_2026-08-16.md`, `PROJECT_REPORT_2026-08-24.md`) that predate the commit in content but were first committed here.

### 2.2 Which numerical artifacts changed and why (compared with `HEAD~1`)

| Artifact | Before | After | Cause |
|---|---|---|---|
| `cptac_external_report.md` / `_table.csv` | PT-identity RNA adjusted HR 0.702 [0.423, 1.164], p=0.17; protein 0.661 p=0.143; HIF/glycolysis 1.732 p=0.019; protein coherence +0.790 | no-FBP1 RNA adjusted 0.586 [0.347, 0.990] p=0.0457; full PT 0.577 p=0.0449; protein no-FBP1 0.683 p=0.167; HIF/glycolysis 1.807 p=0.013; coherence +0.395 | CPTAC z-scoring previously included 75 normal-adjacent `.N` samples (AUDIT B1). I confirmed the table's old/new PT score correlation is 0.930, matching the audit's figure. Primary definition also switched to no-FBP1. |
| `survival_full_report.md` / `_table.csv` | n=529, 173 events; purity proxy (immune+stromal) covariate; PT HR 0.644 [0.554, 0.749], C 0.759 | n=483, 164 events; ABSOLUTE purity covariate; no-FBP1 PT HR 0.637 [0.551, 0.736], C 0.751; full PT 0.635; M5 PT HR 0.637 [0.492, 0.825]; OOB delta C +0.0205 [-0.0144, +0.0461] | Covariate changed from a 20-gene immune/stromal score to published ABSOLUTE purity (46 patients lost). One patient (TCGA-DV-A4W0) changed specimen in the table (2.5 z-units; the other 528 patients' scores changed by under 0.02 z). The PT HR is stable to the covariate choice (0.648 without purity, 0.650 with the infiltration score; recomputed). |
| `module_axes_report.md`, `published_alignment_report.md`, `therapeutic_axes_report.md` | "purity" wording | "infiltration" wording; CPTAC replication correlations moved slightly (for example PT vs immotion_myeloid r -0.391 to -0.353, p 2.7e-5 to 1.7e-4) | Terminology rename plus the CPTAC `.N` fix. TCGA numbers unchanged. |
| `therapeutic_axes.csv` | 12 axis correlations | same to about 1e-15 | Floating-point noise only; no scientific change (checked the full diff). |

Scientific effect of the commit: it did not overturn the TCGA PT-prognosis result, it made the CPTAC replication borderline instead of clearly null (D07), it demoted the immune/stromal "purity proxy" to an infiltration score, and it opened a second line of work (image prediction of the RNA PT score) whose results were generated on the same day.

### 2.3 What the commit did not change

The immune/stromal tautology in `module_axes.py`, the self-adjusting amplitude covariate, the four-state classifier, the single-cell reference bias (D01), the double-`argsort` ranking in `buttner_headtohead.py`, and the stale README tables (D08, D15 to D18). Two code files were renamed in terminology only (`purity_proxy` to `immune_stromal_infiltration_score`).

## 3. Document inventory and reliability

| Document | What it is | Reliability at HEAD |
|---|---|---|
| `README.md` | Method description and status. Status box dated 2026-06-26 and 2026-06-30. | Method text is accurate. The benchmark table, the TCGA contrast tables, the 491/800 "calibrated" statement and "PT-identity survives FBP1 + HIF" are stale or flawed (D01, D08, D17). Mutation table reports legacy cached results (the README says so). |
| `ANALYSIS_PLAN.md` | Multiplicity families and endpoints. | Calls the PT Cox "pre-specified"; git shows the result existed first (D03). Family B is not implemented (D13). |
| `METHODS_DECISIONS.md` | Remediation decisions with citations. | Accurate on intent; the patient-level single-cell design it adopts has the D01 defect. |
| `CODE_NOTES.md` | Long design notes, gitignored, local only. | Pre-remediation (says duplicates not collapsed). Not authoritative. |
| `PROVENANCE.md` | Manifest and headline result. | Headline result (n=529, HR 0.644, PH p=0.30) is the pre-HEAD value; benchmark numbers match HEAD (0.017/0.003/0.010). |
| `RESEARCH_EXTENSIONS.md` | Forward plan E1 to E9. | Planning only. E1 (amplitude control) and E2 (composition) are the right gates and are not completed. |
| `DATASET_OPPORTUNITIES.md`, `IMMOTION_DATA_ACCESS.md`, `immotion_access_email.md` | Dataset triage and a controlled-access request (IMmotion151/150, JAVELIN). | Planning. No treated-cohort data is in the repo. |
| `AUDIT_2026-08-16.md` | Internal critique of the code. | Mostly accurate. Status of its items at HEAD is in D17. Its prediction that normal-PT admixture is the main issue is borne out by my D02 evidence. |
| `PROJECT_REPORT_2026-08-24.md` | 116 KB technical description at HEAD `01bd9a6`. | Out of date on the H&E study ("built, not yet run"). Treat as a description of the repository before the embeddings existed. I did not verify its 800 lines individually. |
| `writeup/scope_report.tex`/`.pdf` | Autoresearch harness and bulk silent-shifter application, May 2026. | Historical; concludes with a cautionary negative about co-expression rewiring. |
| `writeup/project_summary.tex`/`.pdf` | Summary at June 2026 with a hypothesis table (H1 to H7). | Contains stale numbers (HR 0.70 in the FBP1 model, "calibrated 491/800", Buttner "equivalent"). |
| `writeup/network_information_bound.tex`/`.pdf` | Theory note: data-processing inequality for network statistics. | A theoretical statement, not an empirical result; the note itself says finite-sample priors can add information. |
| `writeup/single_cell_ccrcc_path.md` | Design memo; warns single cell is "deep in cells, shallow in patients". | Prescient: the later 7 vs 3 design is exactly the trap it describes. |
| `results/coordination_timing_2026-07-01/` | LaTeX report and script for the timing test. | Matches the artifact `scrna_coordination_timing_report.md`; negative. |
| `results/hne_pt_morphology/STUDY_PLAN.md` | H&E study plan (thesis, H1 to H3). | Not updated after results. Uses "ISUP grade"; data are Fuhrman. Primary H2 as designed was never run. |
| `results/hne_pt_morphology/runs/xps_2026-11-04_v1/CONTINUATION_REPORT.md`, `results_report.md` | The run's own narrative and tables. | Accurate against the files I recomputed (H1, H2, H3, RNA survival, fold sizes, nulls). Appropriately hedged. |
| `results/hne_pt_morphology/runs/raw_slides_2026-11-05/MOUNTED_ANALYSIS_REPORT.md` | Raw-slide QC and artifact sensitivity. | Plausibly accurate; I did not rerun it (subset n=76). |
| `hne_pipeline/README.md` | Commands. | Consistent with code. |

## 4. Pipeline status classification

| Pipeline | Class | Evidence |
|---|---|---|
| `methodology_benchmark/` (simulator, harness, `methodology.py`) | Active (development harness) | Re-run at HEAD (22 s): score 0.473, AUROC 0.8035, sensitivity 0.143, gates pass (D08). |
| Bulk silent-shifter contrasts (`analyze_contrast.py`, `aggregate_aggressiveness.py`) | Completed; inactive; conclusion negative | Artifacts of 2026-06-26/28 exist. Not re-run by me. |
| Driver-mutation rewiring (`analyze_mutation_contrast.py`, `mutation_specificity.py`) | Abandoned/superseded | Outputs moved to `artifacts/legacy/` in `01bd9a6`; not in `run_all.py`; VHL/BAP1/SETD2 0 rewired, PBRM1 123/2 in the legacy files. |
| Legacy survival network score (`survival_analysis.py`) | Superseded by `survival_full.py` but still in `run_all.py` | HR 1.073 p=0.25 univariate; OOB gain +0.0036 [-0.0152, +0.0135]. |
| Legacy CPTAC validation (`cptac_validate.py`, `cptac_pt_validate.py`) | Superseded | Outputs in `legacy/`. |
| Cell-level single-cell (`analyze_scrna.py`, `scrna_neighborhood.py`) | Superseded (pseudoreplicated) | `legacy/scrna_*`. |
| Patient-level single-cell (`scrna_patient_level.py`, `scrna_panel_split.py`) | Active; per-gene part invalid (D01) | Artifacts 2026-06-26. |
| Single-cell timing and ligand-receptor (`scrna_coordination_timing.py`, `ligand_receptor_pt_myeloid.py`, `lr_pairs.py`) | Completed; negative / exploratory | 2026-07-01. |
| PT module analyses (`modules.py`, `module_axes.py`, `survival_full.py`, `cptac_external.py`, `therapeutic_axes.py`, `published_signature_alignment.py`, `pt_state_classifier.py`, `classifier_states.py`, `buttner_headtohead.py`, `bulk_module_test.py`) | Active core: `modules`, `module_axes`, `survival_full`, `cptac_external`, `therapeutic_axes`, `published_signature_alignment`. Stale: `buttner`, `pt_state_classifier`, `classifier_states`. Superseded: `bulk_module_test`. | mtimes in D17. |
| H&E labels, manifest, covariates (`freeze_hne_labels.py`, `pathology_manifest.py`, `01_gdc_manifest.py`) | Completed; frozen | v1 label hash verified; labels recomputed exactly. |
| H&E extraction on XPS (`03_extract_embeddings.py` + `wsi_tiling.py`) | Completed (510/510 bags); provenance incomplete | D05. |
| H&E modeling and evaluation (`cv.py`, `train_mil.py`, `evaluate.py`) | Active; H1 completed; H2 primary blocked; H3 secondary done | Reproduced H1 and H2. |
| Raw-slide QC/annotation (`raw_slide_qc.py`, `grandqc_audit.py`, `artifact_sensitivity.py`, `retained_cohort_analysis.py`, `automated_renal_audit.py`, `renal_texture_model.py`, `slide_annotations.py`, `annotation_sampling.py`, `prepare_*`) | Experimental; partial. No human annotations exist. | Reviewer GeoJSON: 25 files, 0 features. 197 of 510 raw slides are on the mounted drive. |
| Cloud (`hne_pipeline/cloud/`) | Abandoned/unused (12-line stub, README, smoke script) | No cloud jobs run (coordinator brief forbids). |
| `run_all.py` | Active but incomplete (D23) | Covers 18 steps; excludes H&E and 11 scripts. |

## 5. Do the artifacts on disk match the code at HEAD?

Method: compared `stat` mtimes of each artifact with the mtime and last-commit of its generating script, and recomputed values where cheap.

- Regenerated at HEAD (2026-11-05 10:14 to 10:48): `module_axes*`, `therapeutic_axes*`, `published_alignment_report.md`, `cptac_external*`, `survival_full*`. The run log `runs/xps_2026-11-04_v1/*_stdout.txt` and `regression_tests.txt` (14 passed at that time) corroborate that they were run in the same session as the H&E analysis. I recomputed the headline Cox values in `survival_full` and `cptac_external` from the saved tables and they agree.
- Predate HEAD code changes (stale): `buttner_headtohead*` (06-28), `pt_state_*` (06-28), `classifier_states_*` (07-01).
- Orphaned: `bulk_module_report.md` (06-26), `survival_report.txt`, `survival_table.csv` (06-26; the latter is still an input to `survival_full.py`).
- Unchanged code and artifacts, consistent with each other by date: contrasts (`results_*.csv`, 06-26 13:30), `scrna_patient_level_*` (06-26 10:53), `scrna_panel_split_report.md` (06-26), `ligand_receptor_*` and `scrna_coordination_timing*` (07-01).
- README tables out of date relative to `results_*.csv`: D08.
- Benchmark: PROVENANCE.md matches HEAD; README does not (D08).
- The only archived runner output, `results/run_2026-07-01_184250/`, is a single step with `git_commit: null` (D23).
- H&E run: every saved OOF file carries SHA-256 of labels, manifest, covariates, CV assignments, and the executed training source; `evaluate.py` refuses to run if they mismatch. The covariates, labels, and CV hashes match across `analysis_spec.json`, `oof_abmil.json` and the current files (recomputed hash for labels: `c4d705b7...`). The source of `train_mil.py` at HEAD differs from the executed source; the executed bytes are preserved and hash-verified in `provenance/` (D05).
- The saved `oof_abmil_perm0.csv` in `runs/xps_2026-11-04_v1/` was regenerated on the Mac with site folds; the XPS-side `oof_abmil_perm0.csv` (random-patient folds) is a different file (diff non-empty).

## 6. Environment reproducibility of the XPS extraction

Verified, not assumed:
- Bag attributes: `encoder`, `file_id`, `file_name`, `mpp`, `tile_l0` only. `input_audit/embedding_audit.json`: `patients_missing_provenance: 510`, with its own limitation list ("Legacy extraction has no encoder commit, weights hash, or runtime record").
- XPS `requirements.txt` has unpinned `torch>=2.0`, `transformers>=4.40`; `from_pretrained` without `revision`.
- No environment lock exists for the extraction machine (Windows, judging by `[WinError 10054]` in `xps/spool/download_log.txt`, 49 retries).
- The XPS log shows 510 of 510 bags written, 510 "ok", tile counts all exactly 1000, `n_tissue` min 1304, mean 17,441.
- Slides came from two sources: 197 copied from the existing drive (md5-verified before copy per `embed_and_delete.py::copy_verified`) and 313 from GDC (md5 at download). The log does not list per-slide md5 results; I did not re-verify.
- The Mac analysis environment, by contrast, is recorded: `environment.json` and `environment.lock.txt`, with `environment_lock_check.json` listing no discrepancies.

## 7. Network hypothesis (short; full treatment in `04_research_timeline.md`)

The precise hypothesis the repository tested: gene-level "silent shifters" (co-expression neighbourhood changes with unchanged mean expression, TOST-equivalent) differentiate ccRCC aggressiveness, driver status, or malignant transformation, replicate across omic layers, and per-patient network coordination of the PT/glycolysis modules adds prognostic information beyond mean expression.

Classification:
- Gene-level silent-shifter biomarkers and their replication/prognosis: UNSUPPORTED (null in survival, CPTAC, driver contrasts; recurrence dominated by myeloid genes). Not formally rejected, because the detector's simulated sensitivity at HEAD is 0.14.
- Per-patient PT-module network coordination adds prognostic information beyond mean expression: REJECTED for this operationalisation (adjusted HR 0.870 [0.718, 1.055], OOB delta C +0.0001 [-0.0133, +0.0079], n=483).
- Single-cell PT-identity coordination loss: UNSUPPORTED (1/7, p=0.19). Glycolysis coordination gain: supported descriptively (7/7, p=0.0083, floor) at 7 vs 3, not specific to a network mechanism.
- Coordination-before-level timing: INCONCLUSIVE (negative, wide interval).
- Per-gene patient-level rewiring fraction (491/800): INVALID (D01).
- Tumor-to-myeloid ligand-receptor hypothesis: UNTESTABLE at n=7 patients (hypothesis-generating only).

## 8. Items checked and found sound (condensed)

Site and patient separation in CV; one slide per patient; H1 reproduction; frozen-label reproduction; executed-source hash; TCGA dedup; Cox convergence guards; `.N` fix; patient-ID independence of TCGA and CPTAC; selection of the 510; the glycolysis coordination result not being a cell-count artifact. Evidence for each is in `03_statistical_defects.md` section "Checked and sound".

## 9. Gaps this audit could not close

- Phikon-v2 pretraining composition and the model card (literature agent owns it); the repo asserts TCGA/CPTAC overlap in `analysis_spec.json` and `CONTINUATION_REPORT.md`. I could not check this and make no claim about it.
- I did not re-run `prep_ccrcc.py`, the TCGA contrasts, the mutation contrasts, the single-cell timing and ligand-receptor scripts, the GrandQC/CTM/annotation scripts, or any MIL training.
- I did not read all 800 lines of `PROJECT_REPORT_2026-08-24.md` line by line; I read the sections on scope, workflows, evidence, and failures and compared their claims to the files.
- The mounted drive `/Volumes/DATA` appears to be present but I did not read from it.
- The ZIP SHA-256 was recomputed by the coordinator, not by me.
