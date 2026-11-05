# November 5, 2026 pipeline continuation

The overnight embeddings are usable for a retrospective internal analysis. All 510 expected
patient bags passed structural and manifest checks: 510,000 finite float32 vectors, 1,024
features per tile, 1,000 tiles per patient. Every bag's coordinates were nonnegative and
unique, source UUID/name matched the selected manifest, logged tile count matched the HDF5,
and the frozen v1 label hash matched the original. Six thumbnail overlays were visually
inspected as a sample; this is not full-slide or tumor-versus-benign pathology validation.

The ZIP was extracted without replacing active source code into
`data/imports/ccrcc_outputs_2026-11-04/`. All 1,082 members, the XPS/mac source snapshots,
logs, QC images and original null run are preserved. `import_summary.json` records the
archive SHA-256; the full member receipt is beside the extracted files. The archive's only
MIL predictions were a random-patient-fold shuffled-label diagnostic, not a completed
real-label analysis. The new analyses use the repaired site-separated folds.

## What the new analysis found

| Analysis | Finding | Interpretation |
|---|---|---|
| H1, primary attention MIL | Spearman 0.479, conditional site-bootstrap 95% CI 0.410–0.539; R² 0.241; n=510 | Recorded H1 gate passes |
| Mean-pool ridge | Spearman 0.457; R² 0.236 | Much of the signal is present in simple pooled features |
| MIL minus ridge | Δρ 0.022, 95% CI -0.013–0.065 | No clear improvement from attention over ridge in this conditional comparison |
| MIL minus grade/stage/site/ABSOLUTE baseline | Δρ 0.199, 95% CI 0.117–0.301; n=469 | PT recovery exceeds this clinical baseline on matched cases |
| Nonlinear ABSOLUTE-only baseline | Spearman 0.246; image Δρ 0.229, CI 0.127–0.330; n=479 | A nonlinear purity model is stronger than a linear purity model, but does not recover all the image signal |
| Exploratory image survival, + ABSOLUTE | HR/SD 0.654, 95% CI (0.555, 0.772); LR p=1.01e-06; n=464, 160 events | Association persists with available clinical/purity controls |
| Exploratory image incremental discrimination | OOB ΔC 0.0199, 95% interval (-0.0218, 0.0447) | Incremental discrimination is uncertain; interval includes zero |
| Primary purity-controlled H2 | Unavailable | Exact selected-slide purity has not been measured/validated |
| H3 PT–FAO | RNA r=0.720; image r=0.916 | Direction agrees; prediction coupling is amplified, not quantitatively reproduced |

![H1 overview](h1_overview.png)

Each model used five outer folds × five repeats, with entire original TSS sites held out.
Inner validation also held out sites. Fold sizes range from 88 to 139 because the two largest
sites contain 139 and 105 patients; the 18 original sites were not collapsed into `other`.
There were 25 outer fits each for primary MIL, ridge, secondary six-head MIL and shuffled MIL.
The six-head PT estimate was not substituted for the prespecified primary model.

Bootstrap intervals condition on saved OOF predictions, rather than refitting the complete
model pipeline. The single shuffled run has ρ=-0.111 and negative predictive R²; one seed
does not establish a permutation p value or a calibrated empirical null distribution.

## Purity and RNA survival

Published inputs are immutable and hash-tracked. ABSOLUTE covers 498/533 RNA patients and
479/510 image patients; CPE covers 532/533 and 509/510. The source DNA vial matches the
selected RNA vial for 328 RNA patients (314 with images). Another 170 RNA estimates use
published legacy primary-sample records without vial-level DNA barcodes. Those are explicitly
flagged; strict-vial analyses exclude them. No missing ABSOLUTE estimate is filled with CPE.
Aran CPE/components match the selected RNA vial, and the original `IHC` field is labeled H&E.
Across 497 paired estimates, ABSOLUTE–CPE Pearson r is 0.820, but CPE averages 0.110 higher;
their calibration differs and one is not substituted for the other.

No-FBP1 RNA PT remains associated with survival after clinical + ABSOLUTE adjustment:
HR 0.637 [0.551, 0.736], n=483, 164 events. The CPE sensitivity gives HR 0.649, and the
strict-vial sensitivity HR 0.659 [0.539, 0.806], n=316, 84 events. Stage violates proportional
hazards, so stage-stratified sensitivities are retained. The stage-stratified image model
with ABSOLUTE gives HR 0.663 [0.561, 0.783]; the converged nonlinear-purity image sensitivity
HR 0.641 [0.540, 0.761]. These do not supply exact-slide purity or establish external validity.

Linear PT R² is 0.0043 for ABSOLUTE and 0.0122 for CPE, but spline cross-validated R² is
0.0714 and 0.1034. The relationship is nonlinear and cannot be summarized by the linear
association alone. Neither estimate identifies benign proximal-tubule contamination.

![Purity relationships](purity_relationships.png)

CPTAC assays now use one tumor-only loader before scoring; normal-adjacent `.N` rows and
metadata rows are excluded in every assay. No-FBP1 is the primary definition, full PT a
sensitivity. RNA direction replicates in a small-event cohort, while the protein estimate
is imprecise. These RNA/protein analyses do not validate the H&E model externally.

## Implemented pipeline fixes

- Safe, collision-resistant archive extraction, member hashes and import receipt.
- Frozen v1 label verification; the old label generator cannot overwrite the endpoint.
- Separate full/no-FBP1 signatures, shared CPTAC loader, and consistent Fuhrman/infiltration terminology.
- Provenance-tracked ABSOLUTE/CPE inputs, explicit specimen matching and strict-vial sensitivity.
- Whole-site outer/inner CV, saved assignments, training-fold preprocessing and paired complete-case baselines.
- Explicit H1 gate; unavailable exact-slide controls remain unavailable; retrospective choices remain labeled.
- Matched-case unpenalized Cox tests, consistent score SDs, OOB success counts and PH sensitivities.
- Rejection of nonconvergence and decreasing nested likelihoods. Four-level grade Cox results are withheld
  because G1 has no deaths; the orthonormal spline basis represents the same model with stable computation.
- Persistent GDC manifests/downloads, size/MD5 validation, SQLite ledger, verified atomic HDF5 commits,
  source-slide deletion only after bag commitment, and isolated smoke paths with failure exit codes.
- Pinned future encoder commit and recorded weight/runtime/input hashes; new tissue/focus/ink heuristics
  and MPP checks. These future extraction changes have not been exercised on a real SVS/GPU here.
- Hash-locked tested analysis environment. The installed packages match the lock; the original XPS
  extraction environment remains unknown. No cloud resources or paid jobs were started.

The executed training source was reconstructed by reversing subsequent integrity-only changes and its
bytes match the digest in all four run records; see `provenance/`. Model checkpoints and cached means
are local ignored data. The active code adds integrity checks without changing the fitted MIL algorithm.

## What to do next

1. Start the label-free 25-slide pathology pilot in `pathology_review_queue.csv`, covering all 18 TSS sites.
   Reviewers need the exact selected slide UUIDs and should remain blinded to RNA/outcomes. Assess
   tumor, benign kidney/PT, necrosis and artifacts separately. The blank fields are a template, not data.
2. Establish a reviewed annotation or validated segmentation method and measure exact-slide purity
   across the analysis cohort. Use a new dated run/version for the completed purity-controlled H2 test.
   Do not select only disagreement extremes for this baseline; that would bias the cohort.
3. Review `disagreement_cases.csv` separately to understand prediction failures. Thumbnail overlays
   alone cannot diagnose tumor-intrinsic differentiation or benign-cell admixture.
4. Validate image-to-RNA recovery and incremental prognosis in an independent image cohort. Additional
   architecture tuning on TCGA should not replace that validation; mean-pool ridge is already competitive.
5. If benign PT fraction is the scientific target, build a donor-aware malignant/benign/immune/stromal
   single-cell reference, exclude signature genes from fitting, and validate on held-out donor mixtures.
   This deconvolution is not implemented or claimed as a completed result here.

The specification predates the new real-label predictions but follows the original embedding/null run.
It is a retrospective continuation, not a signed or registered amendment. Later conservative sensitivity
additions are recorded in `analysis_decisions.json`; the primary model and frozen endpoint were unchanged.

Numerical tables are in `results_report.md`, `h1_baselines.csv`, `h2_exploratory.json`,
`h2_sensitivities.csv`, `h3_coupling.csv`, and `rna_analysis/`. Software validation is recorded in
`regression_tests.txt` and `synthetic_smoke_test.txt`. See `hne_pipeline/README.md` for reproducible commands.

Source context: [PanCanAtlas purity release](https://gdc.cancer.gov/about-data/publications/pancanatlas),
[Aran purity study](https://www.nature.com/articles/ncomms9971),
[H&E terminology corrigendum](https://www.nature.com/articles/ncomms10707), and
[Phikon-v2 model card](https://huggingface.co/owkin/phikon-v2). The model card documents TCGA/CPTAC
self-supervised pretraining overlap; site-disjoint downstream CV does not remove that exposure.
