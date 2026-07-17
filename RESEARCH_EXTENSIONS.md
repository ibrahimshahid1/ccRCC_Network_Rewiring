# ccRCC Network-Rewiring — forward research extensions (methodologically specified)

Status: planning document, 2026-06-28. Written after the remediation pass (nine
concerns), the Büttner head-to-head, and the corrected-sign therapeutic-axis
mapping. Purpose: state the forward program at the same rigor bar as the
remediation, and fix the methodological gaps that the bulk results exposed.

---

## 0. Honest verdict on the program as previously sketched

The 8-point "therapeutic-state classifier" plan is conceptually right (state
classifier, not drug target; biomarker discipline; treated-cohort interaction as
the prize). But five methodological problems must be solved *before* the states
mean anything:

1. **Differentiation-amplitude confound.** Most metabolic axes correlate
   positively with PT-identity (HIF +0.49, glycolysis +0.41, FAO +0.72) largely
   because differentiated tumors express more tissue-metabolic genes overall. The
   "states" may collapse to a single differentiation continuum. Uncontrolled, the
   whole classifier is one axis wearing many hats.
2. **Intrinsic vs. composition not separated.** Bulk myeloid/stromal/endothelial
   scores are partly *cell fractions*, not tumor-cell programs. "PT-low = myeloid"
   could be "more myeloid cells present" or "tumor cells signal to myeloid cells" —
   different biology, different drugs.
3. **State definition is undeclared.** Discrete states via clustering, with no
   stability/replication criterion, manufacture structure. Continuous axes vs.
   discrete clusters is a decision that must be justified, not defaulted.
4. **Treated-cohort interaction is underpowered if naive.** Treatment×biomarker
   interactions need ~4x the n of a main effect; without a pre-specified, frozen
   PT-state operationalization and a discovery/validation split, this is a
   forking-paths machine.
5. **Network methodology is mis-positioned.** We already showed the per-patient
   coordination score adds zero prognostic value. Reviving it as "central" without
   a concrete added-value test repeats a known negative.

The nine extensions below fix these and sequence the program. Each lists: the
question, design, confound controls, statistics/multiplicity, validation,
confirm/refute, feasibility, and the honest ceiling.

---

## E1. Control the differentiation-amplitude confound (FOUNDATIONAL — do first)

**Question.** Are the therapeutic axes genuinely multidimensional, or one
differentiation-amplitude axis?

**Design.**
- Compute the axis-score matrix (tumors × axes); run PCA. If PC1 explains the
  majority of variance and all metabolic axes load together, the "states" are
  largely 1-D.
- Re-score every axis three ways and require consistency: (a) absolute mean
  z-score (current), (b) **rank-relative** within-tumor scoring (e.g., ssGSEA /
  singscore — controls for global expression amplitude), (c) **contrast scores**
  (angiogenesis − myeloid; oxidative − glycolytic) that are amplitude-invariant.
- Partial a global expression-amplitude factor (mean of all housekeeping/total
  signal) out of every axis before the PT correlations and re-run E5.

**Stats.** Report variance explained by PC1–PC3; keep only axes whose PT coupling
survives rank-relative AND contrast scoring.

**Confirm/refute.** If the myeloid (PT-low) and FAO/angiogenesis (PT-high) splits
survive amplitude control but the bulk metabolic co-variation does not, the real
classifier is a 2-pole axis (differentiated-angiogenic ↔ dediff-myeloid), which is
the honest, defensible structure.

**Feasibility.** Immediate (TCGA + CPTAC, data in hand). **Ceiling:** this is the
gate; nothing downstream is interpretable until it passes.

## E2. Separate tumor-intrinsic programs from microenvironment composition

**Question.** Is each PT-state coupling tumor-cell-intrinsic or a cell-fraction
effect?

**Design.**
- Deconvolve bulk with the GSE159115 single-cell reference (CIBERSORTx or
  nnls/BisQue) → per-tumor fractions of malignant, PT, immune subsets, myeloid,
  endothelial, fibroblast.
- For each axis, test PT coupling (i) adjusting for the relevant cell fraction and
  (ii) within a tumor-purity-matched stratum. The myeloid and endothelial axes
  especially must be re-tested net of myeloid/endothelial fraction.
- Cross-check intrinsic signal in the single-cell data directly: compute the axis
  programs *within malignant cells only* and correlate with per-cell PT-identity.

**Stats.** Partial correlations with fraction covariates; report intrinsic vs.
compositional decomposition per axis.

**Confirm/refute.** "PT-low = myeloid" upgrades from a composition statement to a
tumor-intrinsic signaling statement only if it survives myeloid-fraction
adjustment AND appears in malignant-cell-intrinsic scoring. If it is purely
compositional, say so — still treatment-relevant, but a different claim.

**Feasibility.** Immediate (single-cell reference + bulk in hand). **Ceiling:**
distinguishes "tumor state" from "tumor microenvironment," which reviewers will
demand.

## E3. Define states with stability, not convenience

**Question.** Are there discrete, reproducible tumor states, or only a continuum?

**Design.**
- Primary representation = **continuous axes** (the honest default given E1).
- Discrete states only as support: consensus clustering (≥1000 resamples) on the
  amplitude-controlled axis scores; choose k by consensus stability + silhouette,
  not by eye; require each cluster to **replicate TCGA→CPTAC** (centroid
  classification, adjusted Rand ≥ pre-set threshold).
- Report cluster stability and the fraction of "mixed" tumors honestly.

**Stats.** Consensus matrix, PAC score, cross-cohort ARI. Pre-declare k-selection
rule.

**Confirm/refute.** Keep discrete states only if k is stable and replicates;
otherwise present the continuum and stop.

**Feasibility.** Immediate. **Ceiling:** prevents "we found N states" from being an
artifact.

## E4. The fatty-acid-oxidation / oxidative axis sub-study (strongest new signal)

**Question.** Is loss of PT identity specifically a loss of the FAO/oxidative
program (FAO–PT r = +0.72, the largest correlate)?

**Design.**
- Bulk: confirm FAO–PT after amplitude control (E1) and fraction control (E2).
- Single-cell: test FAO-program coordination/level in malignant vs normal PT at
  the patient level (same exact-MWU design as the glycolysis result).
- Protein: CPTAC FAO enzymes (CPT1A, CPT2, HADHA, ACADVL) vs PT-protein module.
- Anchor to known biology: ccRCC suppresses FAO and accumulates lipid (CPT1A
  down) — position PT-identity loss as the differentiation correlate of that.

**Stats.** Patient-level tests (not cell-level); BH within the FAO family.

**Confirm/refute.** A clean, mechanistic, *novel-feeling* sub-story (PT identity =
oxidative/FAO competence; its loss = the clear-cell lipid phenotype) if it holds
across layers; a single-cohort curiosity if it doesn't replicate at protein/single
cell.

**Feasibility.** Immediate. **Ceiling:** potentially the most original mechanistic
thread; lower translational stakes than the immune axis but cleaner.

## E5. Lock the PT ↔ treatment-axis mapping (extends `therapeutic_axes.py`)

**Question.** Does the PT axis map onto the IMmotion angiogenesis↔myeloid axis with
amplitude/composition-robust, cross-cohort signs?

**Design.** Re-run the current mapping after E1–E2; pre-register the axis set and
covariates; require cross-cohort replication (already: PT-low↔myeloid and
PT-high↔HIF/VEGF-ligand replicate in CPTAC; endothelial/T-effector do not — lock
that distinction).

**Stats.** Family-wide BH (declared in `ANALYSIS_PLAN.md`); report only
replicating, amplitude-robust couplings as confirmatory.

**Confirm/refute.** Confirmatory mapping = {PT-high ↔ tumor HIF/VEGF-ligand;
PT-low ↔ myeloid}. Everything else is exploratory.

**Feasibility.** Mostly done. **Ceiling:** establishes the *prognostic/biological*
mapping; not yet predictive.

## E6. Treated-cohort predictive test — the prize, designed properly

**Question.** Does PT-state **modify treatment benefit** (predictive, not just
prognostic)?

**Design.**
- Cohorts: IMmotion151 (atezo+bev vs sunitinib) as discovery; JAVELIN Renal 101
  (avelumab+axitinib vs sunitinib) or IMmotion150 as validation.
- Freeze the PT-state operationalization from TCGA *before* touching trial data
  (continuous PT_identity_no_FBP1; amplitude-controlled).
- Models: `PFS ~ arm * PT_state + covariates` and `ORR ~ arm * PT_state + ...`.
  The **interaction** term is the biomarker test; main effect is only prognostic.
- Pre-specify a power analysis: interactions need ~4x main-effect n; with
  n≈700–800 and 2 arms only moderate interactions are detectable — declare the
  minimum detectable interaction up front.
- Directional hypotheses from E5: PT-high (angiogenic) → relatively better on
  VEGF-axis therapy; PT-low (myeloid) → the ICI-combination-relevant group.

**Stats.** Pre-registered single primary interaction (PFS), secondary ORR;
validation cohort required before any predictive claim.

**Confirm/refute.** Significant, replicating arm×PT_state interaction → predictive
biomarker. Null or non-replicating → remains "treatment-relevant state," not a
biomarker (state this plainly).

**Feasibility.** **GATING CONSTRAINT.** IMmotion151/JAVELIN patient-level RNA +
outcomes are largely **controlled-access (EGA / sponsor)**, not a public download.
Realistic paths: (a) formal data-access request, (b) collaboration with trialists,
(c) published per-patient signature scores if available. Until secured, E6 is
declared future work, not a deliverable.

## E7. Drug-vulnerability layer — scoped to what cell lines can actually model

**Question.** Do PT-low-like or FAO-low/dedifferentiated ccRCC models have
targetable tumor-intrinsic dependencies?

**Design.**
- DepMap (CRISPR) + PRISM (drug) + GDSC, kidney lineage. Define "PT-low-like"
  lines by the frozen PT signature; score HIF/glycolysis separately rather than
  assuming it is the PT-low pole.
- **Scope honestly:** ~10–15 VHL-mutant clear-cell lines in DepMap → low power;
  treat as hypothesis-generating only, with explicit multiplicity control across
  dependencies.
- **Restrict to tumor-intrinsic axes** (HIF2/EPAS1, glycolysis, FAO, UPR/proteasome,
  SLC7A5/SLC3A2, redox/ferroptosis). The myeloid/stromal/endothelial states are
  microenvironmental and **cannot** be modeled in monoculture lines — exclude them.

**Stats.** Correlate PT-low-like score with dependency/sensitivity; BH across
genes/drugs; report effect sizes with the small-n caveat.

**Confirm/refute.** Enrichment of HIF2/metabolic dependencies in either PT-low-like
or independently HIF/glycolysis-high lines -> a vulnerability hypothesis. Given n,
this never rises above hypothesis-generating.

**Feasibility.** Public (DepMap/GDSC/PRISM). **Ceiling:** a hypothesis layer, a
separate short paper at most; do not overclaim from ~12 lines.

## E8. Reposition the network methodology with a concrete added-value test

**Question.** Does a network-state representation add anything *beyond expression
scores* for state separation (since it adds nothing for survival)?

**Design.**
- Build the network-state displacement (LIONESS single-sample within-module
  coordination, or node2vec displacement normal-PT→malignant) with **frozen**
  hyperparameters (no tuning on the outcome).
- Pre-specify three added-value tests: (i) does displacement separate the E3 states
  better than expression (cross-validated classification AUC)? (ii) is it stable
  under **patient-block** resampling? (iii) does it add to the E6 interaction beyond
  the expression PT-state?
- Decision rule declared up front: **keep only if it beats expression on a
  pre-specified metric**; otherwise report as orthogonal validation and drop.

**Stats.** Nested CV; patient-block bootstrap stability; pre-registered decision
threshold.

**Confirm/refute.** We already know it fails the *survival* added-value test
(bootstrap −0.0003). E8 gives it one fair, pre-specified shot at *state separation*;
if it fails, it is honestly retired, not quietly re-run until it wins.

**Feasibility.** Immediate (node2vec installed). **Ceiling:** most likely outcome is
"agrees with, does not beat, expression" — which is a legitimate negative to report.

## E9. Pre-registration, multiplicity, reproducibility wrapper (whole program)

- **Declare families before running:** axis-coupling family (E1/E5), state-definition
  family (E3), drug family (E7), each with its own BH/gatekeeping; primary vs.
  secondary endpoints fixed in advance (extend `ANALYSIS_PLAN.md`).
- **Freeze signatures** (the `modules.py` sets) and version them before any
  outcome/trial analysis; record in `PROVENANCE.md`.
- **External cohort for every confirmatory claim** (CPTAC done; add ICGC RECA-EU or
  a GEO ccRCC cohort for the axis/state work where feasible).
- **Causal language discipline.** All cross-sectional analyses are associational.
  Directionality (PT loss → metabolic reprogramming vs. reverse) is *not* testable
  in bulk; only single-cell trajectory (pseudotime) or perturbation (E7) gives
  limited directional evidence. State this everywhere.
- **Runner integration.** Add `therapeutic_axes.py`, the E1 amplitude-control, and
  E2 deconvolution steps to `run_all.py` so every run snapshots them with metadata.

---

## Sequencing & dependencies

```
E1 (amplitude control) ──┬─> E5 (lock mapping) ──> E6 (treated cohort: GATED)
E2 (intrinsic/composition)┘        │
E3 (state definition) <────────────┘
E4 (FAO sub-study)  ── independent, do in parallel
E7 (drug vulnerability) ── after E1 (needs frozen signatures); hypothesis-only
E8 (network value) ── after E3 (needs states to separate)
E9 (pre-reg/repro) ── wraps all of the above, declared first
```

**Do now (data in hand, high value):** E1, E2, E4, E5, E9.
**Do if it separates states (cheap, fair test):** E8.
**Do as a scoped hypothesis layer:** E7.
**Do only with secured data (the real biomarker step):** E6.

## What the program can and cannot claim

- **With E1–E5, E9 (in-hand data):** "A network-derived proximal-tubule
  differentiation state defines a 2-pole tumor axis — differentiated/angiogenic/
  oxidative-FAO vs. dedifferentiated/myeloid-inflamed — that is prognostic
  (Büttner-equivalent), tumor-intrinsic where claimed, and maps onto established
  treatment-relevant axes." Defensible, honest, novel in mechanism + integration.
- **Only with E6 (gated data):** the word "predictive biomarker." Without it, do not
  use that word.
- **E7:** a vulnerability hypothesis, never a therapeutic claim from ~12 lines.

The single highest-leverage unsolved item is E6 data access. Everything else is a
matter of disciplined execution on data already present.
