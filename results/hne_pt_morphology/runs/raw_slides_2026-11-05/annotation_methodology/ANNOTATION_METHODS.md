# Exact-slide annotation and measurement methods

**Scope update:** The user subsequently requested methods that require no qualified reviewer. This document preserves the optional human-reference protocol developed before that update. It is not a gate on the active automated analysis. The active computational workflow and its permitted claims are documented in `AUTOMATED_METHODS.md`.

Version 1, 2026-11-05. **Implemented sampling and measurement software; histological review has not occurred.** This protocol was developed after the existing RNA/image analyses and after the artifact sensitivity. It is not a prospective preregistration of those analyses. The sampling plan was fixed before any new tumor/benign reference labels.

## What has actually been annotated

No tumor, benign kidney, benign proximal-tubule, or malignant-nuclei labels have been created in this continuation. No tumor fraction has been estimated. The existing GrandQC masks classify tissue/artifacts/background, not tumor or benign tissue. The color/focus measurements are diagnostic flags, not accepted tissue labels. Their use and limitations remain in the mounted-analysis report.

The new packet contains 25 empty exact-slide GeoJSON templates. Seven locally available full slides were rechecked against their frozen GDC MD5s and used to export **350 unlabelled counting fields**. Other pilot slides retain empty templates; the packet builder does not read the external drive. No model weights were downloaded and no tumor classifier was run. All reviewer IDs, classifications and count fields remain blank. Generating a sampling rectangle is geometry, not a histological annotation.

## Three different quantities

| Quantity | Definition | What it can establish |
|---|---|---|
| Tumor nuclear-profile fraction | Reviewer-identified neoplastic nuclear profiles divided by all evaluable nuclear profiles, including non-neoplastic epithelium, immune and fibrovascular profiles | Composition in the observed two-dimensional section; not DNA purity or unbiased three-dimensional cell counts |
| Tumor tissue area | Reviewed tumor compartment area divided by an explicitly reported tissue-area denominator | Spatial extent; not the nuclear fraction |
| Benign proximal-tubule area | Expert-identified benign PT compartment area divided by the same stated area denominator | A direct histological admixture sensitivity; normal kidney in general is not specifically PT |

Nuclear and area fractions differ because cell size, cellularity, lumina and stroma differ. The pathology consensus on neoplastic cell percentage specifies nuclei rather than area for that measurement. Its clinical recommendation to select tumor-rich areas concerns molecular testing; **we do not adopt that selection rule for whole-slide composition**. [Dufraing et al., 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6851675/)

Even a validated diagnostic-slide measurement does not prove the composition of the separate tissue aliquot used for RNA or DNA. Exact slide identity is necessary, but section/aliquot mismatch remains.

## Probability sampling implemented now

`hne_pipeline/annotation_sampling.py` implements a finite-population, stratified random field design. The entire native level-0 image rectangle is tiled into nonoverlapping approximately 250 by 250 micrometre frames using separately measured X/Y MPP. Edge frames are clipped, retained and assigned their actual area. No saved embedding-tile selection or RNA/model outcome is used.

A native thumbnail with maximum edge 2048 pixels supplies **only a sampling stratum**. Thumbnail pixels are candidates when mean RGB is below 220/255 and saturation exceeds 0.05; a frame enters the candidate stratum when at least 10% of its corresponding thumbnail pixels satisfy that rule. These are fixed engineering choices, not validated tissue-detection thresholds. The other stratum includes white background and any tissue the rule misses. Neither stratum is discarded.

For each slide, a reproducible simple random sample without replacement selects 40 candidate frames and 10 other frames, or a census if a stratum has fewer frames. Every frame in every nonempty stratum has positive inclusion probability `pi = n_h / N_h`. A second random stream chooses one uniform random area point inside each selected frame. The full frame population, selected indices, coordinates, actual area, inclusion probabilities and random points are saved. This is **stratified random sampling**, not a claim that the actual draw is a systematic grid sample. General design-based microscopy sampling principles are described by [Gundersen and Jensen, 1987](https://doi.org/10.1111/j.1365-2818.1987.tb02837.x).

Native-resolution PNGs include a 25-micrometre context halo and record the inner frame offset. The halo helps resolve boundary nuclei but contributes no counted area. The full slide remains available for difficult context. Original RGB pixels are retained without stain normalization or enhancement.

The seven local slides are an **engineering subset selected by availability**, not representative external validation. The 25-slide availability pilot differs from the original frozen pilot. All 50 fields per local slide are deliberately retained, including apparently empty fields. Review time and precision must be measured before scaling; 350 fields may require substantial effort.

## What the qualified reviewer does

First pass is unassisted by tumor-model proposals and blinded to RNA, PT predictions, survival, molecular purity and provider filename notes. Opaque review IDs separate the reviewer materials from an owner-only identity key. Native SVS metadata can reveal TCGA identity; this is outcome blinding, not guaranteed anonymization. The hardlinked slides must be opened read-only, with annotations saved in separate QuPath project files/GeoJSON. Never rewrite an SVS alias: it shares the source inode.

For nuclei, classify every evaluable nuclear profile whose **centroid** lies in the inner half-open frame `[left,right) x [top,bottom)`. Use full-slide context to place centroids at borders. Record tumor, benign epithelial, other non-tumor, and uncertain-identity nuclei separately. Include immune and fibrovascular nuclei even within a tumor region. Exclude red blood cells, lumina, debris and identifiable necrotic nuclear remnants from viable-nuclei counts. Uncertain identity is a counted unknown profile. If destruction/focus/overlap prevents assessing nuclear profiles, mark the frame not evaluable and leave its counts missing. Never replace a missing field or enter invented zeroes. An assessable empty frame has actual zero counts.

For area, classify the saved random point, without moving it to a more convenient feature. Allowed classes are tumor, benign proximal tubule, other/unspecified benign kidney, stroma/other, necrosis, artifact, background and unknown. The reviewer must finalize a compartment convention before the first accepted labels: for this engineering protocol, benign PT means an identifiable benign PT tubular profile including its enclosed lumen; tumor means the viable malignant epithelial compartment including clear intracellular space, excluding separately identifiable stromal tracts/necrosis. Intervening non-epithelial tissue is stroma/other. Background is outside tissue, not a lumen enclosed by a tissue compartment. If PT identity is not secure, use benign kidney or unknown. These region conventions measure compartment area and must not be reported as epithelial cytoplasmic area. Any change creates a new version, not a silent relabeling.

For dense regions, draw mutually exclusive leaf polygons in native full-resolution pixels. The parent benign-kidney region must have PT polygons subtracted; overlapping parent/child labels are rejected. Dense whole-tissue composition additionally needs an independently outlined, hashed reference tissue footprint and a complete class partition. An outline may be navigated using artifact/tissue proposals, but its completeness requires human review. Selected regions remain selected-region measurements regardless of review status. [QuPath GeoJSON documentation](https://qupath.readthedocs.io/en/stable/docs/advanced/exporting_annotations.html)

## Measurement and uncertainty

For each nuclear category, estimate its total with `sum_h (N_h/n_h) * sum_i count_hi`. Divide the weighted tumor count by weighted all nuclear profiles, not the mean of field fractions. Horvitz–Thompson totals are design-unbiased; their ratio is not exactly unbiased. Unknown identities stay visible: lower tumor fraction assigns them non-tumor, upper fraction assigns them tumor. If any selected field is unreadable, the code withholds a whole-slide nuclear ratio because its missing nuclear density cannot be bounded from known counts.

The code calculates a stratified finite-population residual linearization standard error for the **lower-bound ratio**. It is approximate, conditional on the supplied labels, and is not a confidence interval for the latent true fraction when identities remain unknown. Non-census strata with fewer than two sampled frames cannot support this variance estimate. Degenerate zero sample variance in a non-census sample suppresses the interval instead of suggesting that unseen tumor is impossible. Census zero sampling error does not remove reader error. Cross-patient validation must resample patients, not individual nuclei or tiles.

For random-point area, sum `actual_frame_area / pi` for points assigned to each class. The finite-population selection and uniform point together support area estimation; one point per selected frame may still be imprecise. Report the full vector of estimated class areas, including artifact/unknown/background. The current point-area ratio uses estimated non-background area, including necrosis and artifact; it is a different denominator from the dense-polygon classified-evaluable ratio. The code emits no area confidence interval; classification bounds are not sampling intervals.

`slide_annotations.py` independently checks exact UUID/full filename/native geometry, permitted classes, finite valid polygons, bounds, duplicate IDs, positive-area overlaps, evidence hashes and reference coverage. Polygon area is converted using `MPP_X * MPP_Y`. Its classified-evaluable denominator excludes necrosis, artifact and unknown, which are reported separately. A high unknown area makes that conditional fraction incomplete evidence even when the geometry partitions the supplied footprint. Reviewed status records a human attestation; validated status additionally requires a different reviewer and evidence. Software does not verify credentials or scientific accuracy. Neither module emits a generic purity field or automatically enables primary H2.

## Computational methods audited, and why they are not the reference

The [full source audit](model_source_audit.md) records pinned code, preprocessing, classes, licenses, provider weight checksums, dataset membership and unresolved provenance.

- **CTM, Brummer et al. 2023:** compact ResNet18, six textures including cancer and normal renal tissue. The released annotation-source ZIP contains 499/510 project patients. Checkpoint-specific fitted split membership is unknown. Paper/current-code splits and cropping differ; the released analysis favors cancer for some ambiguous top-two scores. We would preserve raw logits and author postprocessing separately. It has no benign-PT class and supplies tile texture, not nuclear labels. [Paper](https://doi.org/10.1038/s41416-023-02329-4), [authors' release](https://zenodo.org/records/7898308).
- **DLRCC:** a public tumor/normal classifier at a coarser physical scale. Its public diagnostic manifest overlaps 495/510 patients. Patient-level classification validation does not validate area boundaries or cellular composition. It also lacks a benign-PT label. [Official source](https://github.com/cilcmc/dlrcc).
- **BayesPrism:** a possible orthogonal RNA-composition sensitivity after renal donor-held-out pseudobulk validation and PT-gene-exclusion checks. Its read-composition estimates cannot localize the RNA program to this WSI or replace counted nuclei. It has not been run here. [Primary method](https://doi.org/10.1038/s43018-022-00356-3).

A later model layer may speed review, but its outputs must be marked **proposals**. No agreement of two TCGA-exposed models is an independent reference. Softmax/entropy/margins are scores, not calibrated correctness probabilities. Any temperature scaling or abstention rule needs calibration patients separate from final testing. [Guo et al., 2017](https://proceedings.mlr.press/v70/guo17a.html)

## Validation before analysis

Use the seven slides to debug review burden, definitions and software. Any model or rubric decisions informed by their labels make those slides development data. Before expansion, freeze patient-level development/calibration/test assignments, keeping all tiles/slides from a patient together; reserve sites where sample support permits. The 25-slide pilot is not sufficient evidence of reliable performance at all sites or for rare tissue classes.

As an initial reliability budget, independently double-read hsouldten prespecified random fields per local slide (70 fields), retain both original reads, and store adjudication separately. This is a project proposal, not a validated sample-size standard. Keep targeted difficult/model-disagreement fields in a separate challenge set; do not mix them into the probability sample without a new inclusion design. Measure per-class confusion, nuclear-count errors, weighted fraction error, area error, calibration/error-versus-coverage, and reader agreement with patient-level uncertainty. Correlation alone is insufficient; include difference-versus-average agreement analysis. [Bland and Altman, 1986](https://doi.org/10.1016/S0140-6736(86)90837-8)

The qualified reviewer and intended research use must determine acceptance limits before testing. No numerical accuracy threshold has been invented here or described as an established standard. If benign PT and malignant PT-like epithelium cannot be reliably separated, retain unknown/nonidentifiability and determine whether further stains/material are needed. H&E algorithms cannot create that evidence.

Only after that review and measurement validation should exact-slide quantities enter a new versioned RNA-admixture/survival sensitivity. The existing frozen labels and historical outputs remain the reference for the completed analysis. The immediate next step is reviewer feasibility work on the prepared packet; further bulk slide downloads do not resolve the missing reference labels.

## Reproducible artifacts

- `review_packet_v1/packet_receipt.json`: inputs, native slide checksum verification, plans and image hashes; counts and annotations initially empty.
- `review_packet_v1/reviewer/`: opaque slide manifest, frame populations/plans, blank count forms, guide geometries and empty tissue annotation templates.
- `review_packet_v1/owner_only/`: identity key and draft exact-slide sidecars. Do not send this folder to blinded reviewers.
- Native slides/field PNGs: `data/processed/raw_slides_2026-11-05/annotation_review_v1/` (ignored by Git).
- [Reviewer instructions](REVIEWER_GUIDE.md), [independent design review](validation_design_review.md), source-audit evidence and case catalog in this directory.

The code tests validate geometry, arithmetic, provenance and refusal behavior using explicitly synthetic fixtures. They are not pathology performance tests. QuPath import/export itself still needs a smoke check in the reviewer's installed version; no QuPath installation was found locally and no GUI round trip is claimed.
