# ccRCC H&E Morphology Study — Full Research Plan

**Thesis (one line).** *The RNA-defined proximal-tubule (PT) differentiation continuum of
ccRCC has a tissue phenotype on H&E that is partly independent of ISUP grade; we test whether
a pathology-foundation-model representation recovers that axis, adds prognostic information
beyond grade, and reproduces the axis' molecular coupling structure — or whether it only sees
PT-loss "through" grade.*

---

## 1. Why this study exists (the logic)

Everything RNA-only in this project has either been mathematically bounded or has replicated
known biology:

- Co-expression networks are a deterministic function of the expression matrix `X`, so by the
  data-processing inequality (`writeup/network_information_bound.tex`) no network statistic
  out-informs `X` about any outcome. Confirmed empirically (network ≤ expression).
- The PT-low / myeloid / EMT continuum is established in the literature (IMmotion151 clusters
  5/6; Lombardi PT vs EMT modules; Hu DCCD; Gu PBRM1→PAX8→PT).
- Single-cell coordination *timing* (does 2nd-moment lead 1st-moment) — tested, **negative**.
- Ligand–receptor intercellular signal — **flat**.
- Genetic mapping / DepMap — would confirm known biology / is underpowered (~12 lines).

**H&E morphology is the first genuinely independent information channel.** An image is *not* a
function of the RNA matrix, so predicting a molecular state from morphology is not bounded by
the RNA DPI argument — it asks whether a second modality carries the signal. That is the
"external `Z`" the whole project has been looking for.

## 2. What is and isn't novel (pre-committed, honest)

Predicting molecular states from H&E in ccRCC is a crowded space: EMT-subtype-from-H&E,
survival-from-H&E-beyond-clinical (AUROC 0.75→0.81), gene-expression-from-WSI, and
UNI/CONCH/Virchow kidney benchmarks all exist. Therefore:

| Claim | Verdict |
|---|---|
| Predicting the FBP1-excluded PT label from H&E | **Not novel** (label-novelty is thin; FBP1-exclusion is an RNA-side control invisible to the image) |
| Joint multi-output (PT/myeloid/EMT/FAO) MIL | **Not novel** (architecture choice) |
| Attention maps for the dediff pole | **Not novel alone** (unstable; will relearn grade features) |
| PT axis is prognostic **orthogonal to ISUP grade** | **Novel & testable** — the real claim |
| Image-space reproduces the RNA **coupling** (PT↔FAO) + coherent **disagreement** cases | **Novel & testable** |

Bar to beat, from the project's own cited biology: PT-low ≈ −EMT on one continuum, and
EMT-from-H&E is published; grade *is* the morphological dedifferentiation axis. So the study is
a contribution only if it beats grade and/or recovers coupling — not if it merely predicts the
score.

## 3. Hypotheses (confirm / refute)

- **H1 (sanity).** Foundation-model H&E embeddings + attention-MIL predict the continuous PT
  axis under patient-level CV (Spearman ρ meaningfully > 0). *Refute:* morphology carries no PT
  signal → whole study is negative, stop.
- **H2 (the real test — added value over grade).** Out-of-fold image-PT is prognostic for overall
  survival **after** age + sex + ISUP grade + stage (LR-test p, bootstrap OOB ΔC-index > 0).
  *Confirm:* morphology sees a dedifferentiation axis the pathologist's grade misses. *Refute:*
  image-PT adds nothing over grade → "morphology sees PT-loss only through grade" (clean,
  reportable negative).
- **H3 (coupling & decoupling).** Out-of-fold image-predicted axes reproduce the RNA coupling —
  primarily **PT↔FAO (RNA r = +0.73)**; PT↔myeloid (−0.13) and PT↔EMT (−0.02) are weak in bulk
  and will *not* be over-claimed. The image-vs-RNA **disagreement** residual is structured
  (relates to grade/stage/outcome), not random. *Refute:* couplings not reproduced / disagreement
  is noise.

Primary endpoint = **H2**. H1 is a gate; H3 is secondary/interpretive.

## 4. Data

- **Labels (FROZEN, done).** `results/hne_pt_morphology/pt_morphology_labels.csv` — 533 TCGA-KIRC
  patients, continuous `pt_identity_no_fbp1`, `myeloid_inflammation`, `emt`,
  `fatty_acid_oxidation` (+ `hif_target`, `vegf_ligand_hypoxia` secondary), plus grade/stage/age/
  sex/OS. Scoring = per-sample mean of across-sample z-scored log2-TPM. Frozen *before* any image
  is touched (definitions + gene presence in `label_definitions.json`).
- **Images.** TCGA-KIRC **diagnostic (DX)** H&E whole-slide images from GDC (~500 slides, ~1 TB
  `.svs`). Join key: slide `case_submitter_id` == patient barcode.

## 5. Pipeline (5 stages)

1. **GDC manifest.** Query the public GDC API for TCGA-KIRC diagnostic slides; map
   `case_submitter_id` → slide UUID/file; inner-join to the frozen labels → the analysis cohort.
   *(Metadata only; no GPU; buildable now.)*
2. **Tiling.** OpenSlide; Otsu/HSV tissue mask; 256 px tiles at 20× (≈0.5 µm/px); drop
   background/pen/blur; save tile coords + a QC thumbnail per slide.
3. **Tile embeddings.** Frozen **UNI** or **CONCH** encoder (HuggingFace, gated) → one embedding
   vector per tile → a variable-size "bag" per slide. No encoder training. (CONCH ≈ 512-d,
   UNI ≈ 1024-d.)
4. **Attention-MIL head.** Gated-attention MIL (ABMIL/CLAM-style) over the tile bag →
   slide-level representation → **multi-output regression** on the 6 continuous labels. Small,
   trainable head only. Optional advanced variant: an **orthogonalization objective** that
   penalizes the grade-recoverable component of the PT head, forcing it toward the H2 residual.
5. **Evaluation.** Strict **patient-level** 5-fold CV (repeated), producing out-of-fold (OOF)
   predictions used for every downstream test (no leakage).

## 6. Statistical design

- **H1.** OOF Spearman ρ per label with bootstrap CI; report honestly per label (expect PT/FAO
  strong, myeloid/EMT weak).
- **H2 (primary).** Cox OS: `image_PT_oof + age + sex + grade + stage` vs `age + sex + grade +
  stage`. LR test; **bootstrap out-of-bag ΔC-index** (mirrors `survival_full.py`); Schoenfeld PH
  checks; also report a `PT-from-grade-only` baseline so the image's added value over grade is
  explicit. Single pre-specified primary test.
- **H3.** Correlate OOF image-PT vs OOF image-FAO / image-myeloid; compare signs/magnitudes to
  the RNA couplings (bootstrap). Disagreement = standardized(OOF image-PT) − standardized(RNA
  PT); test whether |residual| associates with grade/stage/OS.
- **Confounds (WSI-specific, pre-declared).** (a) **Site/scanner batch** — TCGA submitting-site
  leaks into WSI features; use site-aware CV and report a site-confound check. (b) **Grade
  redundancy** — the entire point of H2 (condition on grade). (c) Attention maps = secondary,
  illustrative only (instability acknowledged). (d) One slide/patient where possible; multi-slide
  patients aggregated.
- **Multiplicity.** H2 is the single primary endpoint; H1/H3/attention are secondary/descriptive.

## 7. What each outcome means (both are publishable)

- **H2 positive:** morphology encodes a molecular dedifferentiation axis beyond ISUP grade that
  carries prognostic information — a genuine multimodal finding.
- **H2 null:** "the ccRCC PT continuum is visible on H&E, but only through grade" — a clean,
  honest negative that still answers the biology question ("does the molecular continuum have a
  visible tissue phenotype?": yes, but grade already captures it).
- **H3 positive:** morphology preserves molecular *organization* (PT/FAO coupling), not just
  marginal scores — the stronger, more original result.

## 8. Compute split

- **GPU-free, built here (in-repo, hand-off scripts):** frozen labels *(done)*; GDC manifest
  builder; tiling script; embedding-extraction script; ABMIL + CV training; the H1/H2/H3 stats
  harness; a config + run-all.
- **Runs on your machine (needs GPU + ~1 TB scratch + HuggingFace access to UNI/CONCH):** tiling
  at scale, embedding extraction, MIL training.

## 9. Honest risks / failure modes

- Morphology ≈ grade → H2 null (most likely single outcome; still reportable).
- Site/scanner batch inflates prediction (mitigated by site-aware CV; must be checked, not
  assumed).
- Myeloid/EMT labels are weak in bulk → their heads underperform; do not over-interpret.
- FAO's morphological correlate (clear-cell lipid) overlaps clear-vs-eosinophilic H&E, itself
  predictable → the FAO coupling is interesting but not a clean "new" phenotype.
- Attention maps are not evidence; treat as illustration.

## 10. Deliverables & sequence

1. ✅ Frozen RNA labels + definitions *(done)*.
2. GDC manifest joined to labels *(next; GPU-free)*.
3. Tiling + embedding + ABMIL + CV + stats scripts *(GPU-free code; you run the heavy steps)*.
4. Results: H1 table, H2 Cox/ΔC-index, H3 coupling + disagreement, attention exemplars.
5. Write-up as a multimodal added-value study (positive or negative).

**Success metric for this project:** not a splashy prediction number, but a disciplined answer
to *"does the molecular PT continuum have a tissue phenotype beyond grade, and does morphology
preserve its molecular coupling?"* — reported honestly whichever way it lands.
