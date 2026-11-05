# Independent annotation and validation design review

Date: 2026-11-05. Status: proposed measurement protocol and scientific review; no tumor, benign-kidney, proximal-tubule, or nuclear labels were produced by this review. The numerical sampling budget below is an engineering choice, not a published validation standard. This document supplements the implementation protocol; it does not certify any model or purity measurement.

## Current workflow after user steering

The user has now chosen to continue without a reviewer because review time is unavailable. The manual reference and independent-reader procedures below are retained as an **optional future validation protocol**, not a prerequisite for all further computation. Automated analyses can continue now if their endpoints are explicitly model-defined, their provenance and scale are reproducible, and they are not represented as expert annotations, measured cellular purity, or proof of malignant-cell localization. The current automated direction is CTM raw-output characterization with DLRCC triangulation and computational stability checks. This design review does not assert that these models have already been run.

## What the measurement must mean

The primary pathology measurement should be the fraction of **evaluable nuclear profiles in the observed two-dimensional diagnostic section** that the qualified reviewer identifies as neoplastic. Its denominator includes non-neoplastic renal epithelial, immune, fibroblast, endothelial, and other nucleated profiles. A tumor-region area fraction is a different quantity. Large clear tumor cells, small lymphocytes, lumina, and extracellular tissue make the distinction consequential. Published neoplastic-cell-percentage recommendations specifically distinguish nuclei from covered area and require qualified morphological assessment. [Dufraing et al., 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6851675/)

The measurement is not an unbiased count of three-dimensional cells, a DNA-mass fraction, the fraction of RNA originating in tumor, or proof of the composition of the separate RNA-sequenced specimen. Diagnostic-section identity can be exact while its tissue composition differs from the molecular aliquot. Name the output `histologic_tumor_nuclear_profile_fraction` and retain the diagnostic slide UUID; keep any molecular-purity comparison separate.

A second measurement is the benign proximal-tubule area on the section, with its denominator stated. Use an explicit leaf class for benign proximal tubules, separate from other benign kidney and from uncertain renal epithelium. The reviewer must use renal architecture and morphology, with adequate context, rather than infer a proximal-tubule identity from a model's generic normal-kidney class or from the RNA PT score. If H&E cannot resolve a region, preserve it as unknown; additional material or stains would be a later, explicitly documented adjudication.

## Reference sampling independent of the proposed model

The proposed initial implementation uses the seven checksum-verified local full slides. This is an availability and engineering sample. It cannot establish performance across all 510 slides, all sites, or all histological variants. Extending to the fixed 25-slide availability pilot should follow feasibility and reviewer feedback. Do not substitute model-disagreement cases for this population-based sample.

1. Tessellate each entire native slide extent into non-overlapping 250 micrometre square frames, clipping the final row and column to the actual image bounds. Record native pixel dimensions, both MPP values, physical frame area, and the integer grid index. Do not assume an objective-power label determines physical resolution.
2. Assign every frame to a coarse thumbnail-color candidate or other stratum. This designation is a sampling-efficiency device, not a tumor, tissue, or benign label. Retain the rule, thumbnail source, and pixel mapping. Every frame, including apparently blank or artifact-like frames, remains eligible with positive probability.
3. Select 40 candidate and 10 other frames per slide by simple random sampling without replacement; census a stratum if it contains fewer than its target. Store the seed, frame populations `N_h`, selected counts `n_h`, and inclusion probabilities `pi_h = n_h / N_h`. This budget is provisional. Large variance in the other stratum may require more frames there in a subsequent separately versioned phase.
4. Generate an independent uniform-random point inside each sampled frame for area scoring. Save its exact native coordinates. A fixed center point would estimate a discretized center-grid quantity rather than have the same design-based justification for continuous area. For nuclei, retain the whole sampled counting frame and enough surrounding context for morphology.
5. Never replace an empty, highly cellular, artifact-rich, or difficult frame after seeing its content. Empty frames have zero observed nuclei and an actual area class. Unreadable frames are missing observations, not zero counts. An incomplete frame set blocks an unqualified slide-wide result.

Random spatial sampling is motivated by design-based microscopy methods; the particular two-stratum slide design here is a new project implementation, not a reproduction of a published RCC protocol. Classical systematic-random methods emphasize spatial coverage and deliberate sampling design, but a single systematic lattice requires care in estimating sampling variance. The proposed simple random samples within recorded strata make the finite-population variance calculation explicit. [Gundersen and Jensen, 1987](https://doi.org/10.1111/j.1365-2818.1987.tb02837.x)

## Nuclear counting and denominators

For every selected frame, a qualified reviewer classifies each evaluable nuclear profile using a fixed inclusion rule. Prefer the profile centroid inside the half-open rectangle `[left,right) x [top,bottom)`. Profiles on the frame border require a surrounding halo so that their centroids and morphology can be resolved. Do not switch between centroid inclusion and any-touching inclusion. Record the rule and any segmentation assistance version.

Required count categories are neoplastic; benign renal epithelial; immune; fibrovascular/other non-neoplastic; unresolved nucleated profile; and non-evaluable/necrotic or false detection. Anucleate erythrocytes, empty lumen, and segmentation fragments are not counted as nuclei. A machine can propose detections, but its merged, missed, split, and false detections must be checked on the independent reference fields. A region classified as tumor does not make all nuclei within it tumor nuclei: lymphocytes and endothelial cells still contribute to the non-neoplastic denominator.

For stratum `h`, frame `i`, let `y_hi` be tumor count and `x_hi` be all resolved evaluable nuclear-profile count. Estimate the totals as:

```
T_tumor_hat = sum_h (N_h / n_h) * sum_i y_hi
T_known_hat = sum_h (N_h / n_h) * sum_i x_hi
p_hat       = T_tumor_hat / T_known_hat
```

Horvitz-Thompson totals are design-unbiased under the stated sampling; the ratio of estimated totals is a ratio estimator and is not exactly unbiased. Do not average frame tumor fractions: that gives low-cellularity and high-cellularity frames equal influence. Do not use unweighted sums when the two strata have different inclusion probabilities.

Keep unresolved nuclear profiles visible. With weighted unresolved total `U_hat`, report the resolved-only estimate with its unresolved fraction and the sensitivity interval:

```
lower = T_tumor_hat / (T_known_hat + U_hat)
upper = (T_tumor_hat + U_hat) / (T_known_hat + U_hat)
```

These are classification-ambiguity bounds conditional on observed counts, not sampling confidence intervals. A zero known denominator is missing, not zero purity. Sampling and reader uncertainty remain additional components.

For an approximate design-based variance of the ratio, use frame residuals `z_hi = y_hi - p_hat*x_hi` and:

```
Var(p_hat) ~= sum_h [N_h^2 * (1 - n_h/N_h) * s_h(z)^2 / n_h]
              / T_known_hat^2
```

Here `s_h(z)^2` is the sample variance across frames in that stratum. Census strata contribute zero sampling variance; a non-census stratum with fewer than two observed frames does not permit this variance estimate. Counts of individual nuclei are clustered within frames and must not be treated as independent Bernoulli draws. A rare compartment with zero observed counts can give a deceptively degenerate plug-in variance: report this limitation and expand the blinded sample rather than infer absence. For small or skewed samples, show field counts and sensitivity to sampling density; do not use a narrow normal interval as proof of validity.

## Independent area measurement

At each saved random point, the reviewer assigns exactly one mutually exclusive area class: tumor; benign proximal tubule; other/unspecified benign kidney; stroma/other; necrosis; artifact; unknown. Context can be inspected, but the point's class is not chosen by selecting a different nearby feature. Estimate each class area by summing `frame_area / pi_h` times the point's class indicator. The edge frame's smaller area must be retained. Ratios of these estimated areas again have ratio-estimator uncertainty.

For dense polygon annotations, require a separate reference-tissue outline and a complete non-overlapping class partition before claiming whole-tissue composition. A few selected polygons or the 24 QC tiles cannot supply a whole-slide denominator. Geometry checks establish coordinate and arithmetic validity; they cannot establish the correctness of tumor or proximal-tubule identification. QuPath's official GeoJSON export uses full-resolution pixel coordinates from the top-left origin and can preserve classification names. [QuPath export documentation](https://qupath.readthedocs.io/en/stable/docs/advanced/exporting_annotations.html)

Report all class areas and explicitly list which classes enter each denominator. In particular, tumor area including necrosis in the denominator, tumor area among viable evaluable tissue, and tumor nuclear fraction must have distinct field names. Do not rename any of these simply `purity` and silently combine them. Publish artifact, necrosis, unknown, and unannotated coverage rather than discarding them without a record.

## Human review and blinding

The first-pass reference reviewer should not see model proposals, predicted PT, RNA expression, outcomes, molecular purity, model disagreement rankings, or unverified provider filename notes. Use opaque review IDs and a separate owner key. Original slide metadata may retain TCGA identity; disclose this limit rather than claim perfect anonymization.

Store reviewer identity/qualification, timestamp, actual blinding status, method, annotation assistance, exact slide identifier, and hashes of annotation evidence. A single qualified reviewer can produce reviewed reference labels, but this is not independent-reader validation. If only one reviewer is currently available, retain that status and schedule a second read later.

A feasible engineering reliability set is ten prespecified random frames per slide, independently read by a second qualified reader: 70 of the initial 350 frames. Increase this if rare compartments are absent or agreement is imprecise. Include a separate enrichment set of difficult interfaces or proposed disagreements for training and adjudication, but report its performance separately. The random subset estimates ordinary-case reliability; the targeted set estimates behavior on deliberately difficult cases. Freeze first-reader labels before the second read, retain both, and preserve an adjudicated third label rather than overwriting disagreement.

Record time per frame and observed nuclei per frame in the first session before promising a total review burden. These 250-micrometre fields may contain many nuclei; 350 fields is a concrete workload budget, not a guarantee of a brief task. If reducing the field size or sampling density after feasibility work, issue a new sampling version and retain the first pilot separately.

## Model development, calibration, and validation

The initial seven slides are for engineering. Any decisions made after viewing their labels make them development material. Do not reuse their reported performance as an untouched validation result. Before expanded annotation/model tuning, freeze patient assignments for development, calibration, and final validation; keep all frames, serial slides, and tiles from one patient in one partition. Preserve a site-held-out assessment where site counts permit it, and explicitly distinguish a patient holdout sharing sites from external-site validation. A 25-slide pilot across many small sites does not provide precise per-site accuracy.

The renal texture model can propose broad compartments only after its preprocessing, scale, weights, class mapping, training exposure, and output transformations are recorded. TCGA pretraining or supervised training overlap remains material even when local evaluation fields were never reviewed by our team. No generic normal-kidney output can establish benign proximal-tubule specificity. Keep raw scores, transformed maps, and accepted human labels separate. Do not train directly on the PT RNA score and then use those labels to claim that the PT association is independent of benign admixture.

On development data, compare a transparent supervised baseline (for example, a QuPath feature classifier with renal-expert labels) against the renal network proposals. Training a project-specific classifier requires adequate label support; sophisticated architecture does not remove that need. Freeze the complete transformation before final testing. On the untouched reference fields, report per-class precision/recall, confusion matrices, and compartment area errors. On slides, report nuclear-fraction mean absolute error, mean bias, scatter, and difference-versus-average plots against the reference counts. Correlation alone does not establish measurement agreement. [Bland and Altman, 1986](https://doi.org/10.1016/S0140-6736(86)90837-8)

Bootstrap patients for the cross-patient performance intervals, with sampling-design uncertainty handled within patients; do not bootstrap individual tiles as if they were independent subjects. Reader repeatability and sampling error should be reported separately from model disagreement. Report sample sizes for every rare class and site, including classes with no observations. No fixed Dice, sensitivity, or MAE cutoff in this proposal is a published acceptance standard. Any project acceptance criterion must be set prospectively with the reviewer and intended research use, then assessed with confidence limits.

Softmax scores, entropy, top-two margins, and disagreement can prioritize additional review but are not calibrated probabilities of correctness. Temperature scaling, if used, must fit only a held-out calibration partition; final reliability diagrams, Brier scores, and class-specific error-versus-coverage curves belong on untouched patients. Calibration can fail with sparse class support or a changed site distribution. [Guo et al., 2017](https://proceedings.mlr.press/v70/guo17a.html)

Abstention must be a real output: uncertain regions remain unknown or are routed to review; they must not be silently assigned tumor or dropped from composition denominators. Until qualified reference labels and independent evaluation exist, model maps remain proposals. Computational measurement of their areas does not upgrade them to validated histological annotations.

## What this enables next

The manual-reference deliverable is a reproducible blinded sampling packet, empty count/area forms, and geometry/identity validation. That packet can be retained for future optional review. Without a reviewer, the project can proceed immediately with source-audited computational texture characterization and explicitly exploratory RNA-confounding sensitivities as specified below. Qualified reference measurements and independent measurement validation remain necessary before claiming validated histological purity. The original clinical H2 comparison does not require a purity reviewer: it can proceed using its age/sex/grade/stage baseline, with published molecular-purity and automated-composition analyses kept as separately named sensitivities. Automated composition is not a prerequisite for that H2 analysis. Retain the historical analyses and frozen RNA labels unchanged.

## Implementation inspection and repairs

An independent read-only review of `hne_pipeline/annotation_sampling.py` and `hne_pipeline/prepare_annotation_packet.py` checked the implemented design against this protocol. The observed code uses separate random streams for sampled frames and uniformly placed area points; samples both nonempty strata without replacement; records positive inclusion probabilities; weights nuclear counts by `1/pi`; and weights area-point indicators by actual clipped frame area divided by `pi`. It blocks a slide nuclear-ratio result when any selected frame is not assessable. No tumor or benign labels are supplied by either script.

The review identified and the subsequent source inspection confirmed these repairs:

- Field PNGs now include a 25-micrometre native-resolution halo, with explicit inner counting-frame offsets. The halo supports border-centroid decisions; it is not an additional counted area. Full-slide context is still required for difficult morphology.
- The packet receipt now records SHA256 hashes for output plans, frame populations, geometry/templates, and the owner key. The counting CLI checks the immutable sampling-plan hash against that receipt.
- Counting rows now require a human reviewer type and a qualified pathology reviewer role. This is a metadata requirement, not proof that the declared person has performed the work.
- Non-assessable fields require missing counts rather than invented zeroes. Partial totals are named weighted **observed** totals; incomplete nuclear measurements do not receive a whole-slide ratio.
- The approximate standard error and interval are explicitly named for the **lower-bound** fraction that places unresolved nuclear identities in the denominator. That interval is not a confidence interval for the unknown true fraction. The separate upper classification bound remains visible.

The code's primary lower-bound calculation is `weighted tumor / weighted all nuclear profiles including unresolved`, whereas the optional resolved-only estimate described above uses a different denominator. These quantities must retain their separate names. A subsequent source inspection verified that zero sample variance now suppresses the interval when any stratum is not a census, and records an explicit degenerate-uncertainty status. Census zero sampling error remains conditional on the labels. The CLI now requires a `nuclear_count_review_v1` sidecar with the matching review ID, a single declared human expert reviewer, actual boolean RNA/outcome blinding flags, a stated method, and matching SHA256 evidence for the submitted reviewed-count CSV. The direct calculation API explicitly reports that reviewer evidence has not been checked; the CLI output distinguishes documented human review from independent validation. False blinding is preserved rather than silently converted to true. The main methods and reviewer guide were checked for consistency with these estimator and truth boundaries. No reviewer labels exist in the current packet, and no pathology performance or purity validation is claimed.


## Independent review of the reviewer-free automated direction

This direction is computationally feasible with public compact weights, subject to verifying the actual checkpoint bytes and testing any legacy framework port. The source audit identifies CTM as a six-class renal texture classifier and DLRCC as a coarse tumor/normal classifier. It also identifies substantial cohort-source overlap and unresolved checkpoint-specific fitted splits. Those facts constrain the scientific interpretation; they do not prevent transparent exploratory computation. The following are design recommendations, not completed validation results.

### Reproducible implementation and physical scale

Retain original RGB inputs, exact native slide UUID/coordinates, actual MPP, physical crop extent, interpolation, model/source version, verified weight SHA256, class order, logits or unrounded scores, and runtime versions. CTM's released reference preprocessing uses native 256-pixel crops with RGB/255 and no ImageNet normalization. Its predominantly approximately 0.25-micrometre/pixel source domain corresponds to roughly 64-micrometre context. Resizing a larger embedding crop to 256 pixels changes that context and is a new implementation choice. Preserve a native-reference output and label any physical-scale-normalized output as a sensitivity rather than silently substituting it.

DLRCC uses a much coarser 299-pixel, 5x context. Verify the authors' magnification/MPP mapping and the ported checkpoint's output against the source implementation before treating a nominal 5x crop as a faithful reproduction. If physical resolution cannot be established exactly, record the chosen conversion as an uncertainty and compare a prespecified range. Align the two models by spatial center for contextual triangulation, but do not assume their different physical receptive fields yield interchangeable pixel probabilities or compartment boundaries.

Use deterministic evaluation mode and record seeds. Freeze preprocessing, eligible coordinates, class aggregation, perturbations, and reporting thresholds before examining associations with RNA or outcomes. Keep the original CTM argmax/logits separate from its author tumor-favoring postprocessing. A threshold or smoothing rule chosen to strengthen the PT correlation would introduce circularity.

### Which quantities can be reported now

- A CTM model-predicted cancer/normal/stroma/blood/other/background **texture score or tile-class proportion**, with the population of evaluated tiles explicitly stated.
- A DLRCC model-predicted tumor/normal score at its stated coarser context.
- Agreement and disagreement between their predictions, class-score entropy/margins, and changes under prespecified transformations.
- Exploratory associations of these model-defined features with the frozen RNA PT target, published molecular purity, original out-of-fold image predictions, and clinical covariates, subject to matched cohorts and honest uncertainty.

If inference uses the 1,000 saved embedding coordinates, its simple class proportion describes those sampled crops. It is not automatically a whole-slide tissue-area estimate: original tissue selection, incomplete spatial coverage, crop overlap, and coordinate-sampling probabilities matter. A complete nonoverlapping physical grid with partial-edge area weights can give a model-defined mapped area, but that remains area predicted by a tile-texture algorithm rather than validated histological area. A computational tumor-region map cannot supply nuclear cellularity. Generic normal renal texture cannot be relabelled benign proximal tubule.

### Stability, uncertainty, and triangulation

Use a small prespecified panel of rotations/flips, modest stain/color perturbations, and physical-scale sensitivities. Retain the original image and unperturbed output as the reference. Report per-patient score changes, class-transition matrices, and disagreement fractions with the exact perturbation parameters. These measure computational stability to the tested transformations; stable mistakes remain possible. A transformed image is not an independent specimen, and these outputs cannot be counted as additional patients.

Without independent labels, entropy, top-two margin, model agreement, and perturbation variance are **uncertainty diagnostics**, not calibrated probabilities or histological accuracy estimates. A score cutoff must be described as a chosen reporting/abstention rule, with coverage shown across a prespecified threshold range. Do not call the threshold clinically validated or the retained subset high accuracy. Unknown/abstained area remains visible and cannot be silently discarded to inflate a tumor fraction.

DLRCC and CTM both have TCGA exposure and overlapping biological cues. Agreement is evidence of concordant model behavior, not independent annotation validation. Disagreement can reflect receptive-field differences, tissue mixtures, preprocessing, artifacts, or model failure. No unreviewed explanation should be selected as the established cause. A provider filename suggesting another histology is an unresolved flag, not a new diagnosis or justification for an outcome-selected exclusion.

### Anti-circularity in PT association analysis

Keep the frozen RNA PT definitions, original patient/slide selection, and original saved patient/site folds. Compare algorithms only on the same available cases. Report the seven-slide engineering subset separately; it is too small and availability-selected for strong population conclusions. Do not compare its correlation directly with the full 510-patient result as if performance changed on the same cohort.

For a prediction comparison, fit scaling, feature selection, nuisance adjustment, thresholds, and tuning on training patients only and apply them to held-out patients using the saved folds. An automated texture-feature baseline or an image-plus-texture model should be evaluated with the same matched cases and fold scheme as the original model. Preserve the unadjusted result and show the incremental change with patient/site-level uncertainty. A descriptive association model fitted to all available cases is permissible if clearly identified as retrospective and not described as out-of-sample prediction.

Avoid a stronger biological claim from adjustment alone: persistence of the RNA PT association after controlling a noisy, TCGA-exposed cancer/normal texture score does not establish malignant-cell origin. Failure of the association also does not prove benign PT contamination, because the model lacks a benign-PT-specific class and may encode the same visual features as the original image predictor. Use language such as “association conditional on the specified model-defined texture covariate.” Keep expression-derived composition estimates distinct from an independent histological adjustment, and exclude PT target genes in any later RNA-deconvolution sensitivity intended to address circularity.

Automated outputs should therefore remain a separately versioned exploratory analysis. They can identify consistent model-defined spatial patterns and prioritize subsequent experiments without an available reviewer. They cannot currently justify the labels `validated purity`, `benign PT fraction`, `expert ground truth`, or `malignant-intrinsic PT program`.
