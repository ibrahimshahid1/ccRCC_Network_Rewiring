# A single-cell path for the ccRCC network-rewiring question

**Status:** design memo, May 2026
**Companion:** `writeup/scope_report.tex` (the bulk-RNA work and why it landed on a cautionary negative)

---

## 1. Why single cell, and the trap inside that idea

The bulk-RNA analysis ended on a clear, honest result: apparent co-expression
network rewiring in bulk ccRCC — by driver mutation especially — is largely a
cell-composition artifact, and does not survive multi-axis composition
adjustment (VHL/BAP1/SETD2 → 0 silent shifters, PBRM1 → 2). The reason is
structural: a bulk sample is a mixture of malignant, immune, stromal, and
vascular cells, and any difference in that mixture between groups moves every
gene's co-expression with every other gene.

Single-cell data removes that confound *by construction*: if you compute
co-expression **within a single cell type** (e.g. malignant cells only), a
difference between conditions can no longer be a mixture artifact — there is no
mixture left. This is the right direction.

But there is a trap, and it must be stated up front. Single-cell ccRCC cohorts
are **deep in cells and shallow in patients**:

| study | patients | samples | cells |
|---|---|---|---|
| Young et al. 2018 (Science) | ~5 tumour donors | — | foundational |
| UMich cohort (PNAS 2021) | 9 | 14 | — |
| Krishna et al. 2021 (Cancer Cell) | 6 | 29 | — |
| Bi et al. 2021 (Cancer Cell) | 6 | multi-region | 167,283 |
| various GEO (e.g. 7-tumour, 8-tumour) | 4–8 | — | 50,000+ |
| CPTAC ccRCC snRNA | 15 tumours | — | — |

For a *rewiring-between-conditions* question (mutant vs wild-type, grade,
stage), the unit of replication is the **patient**, not the cell. Cells from
one patient are not independent. The synthetic benchmark already showed the
methodology is at chance below n≈20 per group. A 6-patient scRNA study is
n≈3 vs 3 — it re-creates the exact n=5 problem that sank the original RRRM-2
kidney project. **Single cell fixes the composition confound and reintroduces
the sample-size problem.** A design that ignores this will fail the same way.

## 2. Three candidate designs

### Design A — direct within-cell-type rewiring on a scRNA cohort
Subset to malignant cells, compare co-expression between patient groups, with
**patient as the unit** (mixed-effects or patient-stratified permutation, never
cell-level pseudo-replication). Honest, but needs ≥~15–20 patients per group.
No single ccRCC scRNA cohort reaches that. Pooling many studies could, but
cross-study batch effects are severe — exactly the raw-data pooling the RRRM-2
manuscript forbids. **Verdict: clean in principle, underpowered or
batch-confounded in practice.**

### Design B — deconvolution-anchored (recommended)
Use scRNA only to build a **cell-type reference**, then high-resolution-
deconvolve the large bulk cohort (TCGA KIRC, n≈600) into a per-patient
**malignant-cell-specific expression matrix** (CIBERSORTx high-resolution mode,
bMIND, or BisqueRNA). Run the rewiring methodology on that malignant-compartment
matrix. This keeps TCGA's patient-level power (n≈600) **and** removes
composition explicitly — by modelling the mixture, not by blind component
removal. It also reuses infrastructure the RRRM-2 project already has (MuSiC
deconvolution). **Verdict: powered, composition handled by design, feasible
now. This is the path.**

### Design C — cell-type co-expression priors
Build malignant-cell co-expression networks from scRNA and use them as priors /
skeletons for the bulk analysis. Cheaper than B but does not remove the bulk
composition confound — it only informs the skeleton. **Verdict: a useful add-on
to B, not a standalone design.**

## 3. Recommended design B, in detail

**Reference.** Pool 2–3 ccRCC scRNA studies *for the reference only* (cell-type
signature estimation is robust to batch in a way raw co-expression is not).
Annotate malignant, proximal-tubule, immune (T/myeloid/B), endothelial, stromal
compartments.

**Deconvolution.** Apply CIBERSORTx high-resolution mode (or bMIND) to TCGA
KIRC bulk → a per-patient, per-cell-type expression matrix. Keep the
**malignant-cell** matrix; n≈600 patients.

**Rewiring analysis.** Run the autoresearch-developed methodology
(`methodology.py`) on the malignant-compartment matrix, for the same contrasts
— VHL/PBRM1/BAP1/SETD2 mutant vs wild-type, grade, stage. The composition
adjustment knob can now be set low or off, because composition has been removed
upstream by deconvolution.

**Harness adaptation.** The synthetic benchmark must change to match: instead
of a composition-*variance* confounder, simulate a true cell-mixture (each
sample a weighted sum of cell-type profiles), run deconvolution, and gate on
whether the recovered malignant-compartment rewiring is faithful. The new gate
asks: *does deconvolution noise create false rewiring calls?* — the real risk
of Design B.

## 4. What this could actually tell us

The question bulk RNA structurally could not answer becomes reachable: **within
the malignant cells of ccRCC, do driver mutations produce distinct
co-expression regulatory states — rewiring without expression change — that are
not explained by tumour composition?** The sharp version is still the
**BAP1-versus-PBRM1 prognostic fork**: if those two drivers rewire the
malignant-cell network differently, that is a genuine, mechanistically
interpretable regulatory-genomics finding, and it is one that abundance-based
and bulk-composition-confounded analyses cannot make.

Two honest outcomes, both worth having:
- a malignant-compartment rewiring signal survives → a real driver-specific
  regulatory-state finding;
- it does not → the conclusion strengthens to "ccRCC driver-mutation network
  rewiring is not present even within the malignant compartment," a definitive
  closure of the question rather than a confounded one.

## 5. Caveats and decision points

- **Deconvolution noise** is the central risk of Design B; the adapted
  benchmark must gate on it before any real-data claim.
- High-resolution deconvolution of sample-level cell-type-specific *expression*
  (not just proportions) is the hardest step; CIBERSORTx high-res and bMIND are
  the tools, and their reliability for co-expression (second moments, not just
  means) is itself something the benchmark should test.
- The scRNA reference and the bulk cohort differ in platform and processing;
  the reference is used only for signatures, which limits but does not
  eliminate that exposure.
- This is a multi-week build: a deconvolution front-end, a cell-mixture
  simulator, a re-tuned benchmark, then the re-run. It is the natural next
  project, not a same-session addition.

## 6. Harness verdict (update — the design was tested, and revised)

Before committing to Design B, it was built into the harness and tested
against ground truth: a cell-mixture simulator (synthetic pseudobulk — bulk =
proportion-weighted sum of cell-type compartments, rewiring planted in the
malignant compartment, proportions shifted between conditions) and three
composition-adjustment modes scored on it.

| adjustment | what it does | benchmark_score |
|---|---|---|
| `pca` | regress out top sample-space components (blind) | 0.568 |
| `proportions` | deconvolve proportions, regress them out | 0.577 |
| `deconvolve` | recover the malignant compartment, analyse within it | **0.339** |

**The deconvolution-anchored recovery design fails.** `deconvolve` — Design B's
"recover the malignant compartment" step — scored *worst*, and stayed bad
(AUROC 0.57) even with a perfectly clean reference. The reason is fundamental,
not an implementation detail: subtracting the non-malignant compartments
removes their *mean* profile but not their *per-sample biological variation*,
and dividing by tumour purity amplifies that residual contamination. Naive
high-resolution deconvolution does not recover a clean compartment.

Revised recommendation:
- The robust composition control is **residualisation** — blind PCA or
  proportion-regression, equivalent (~0.57) and gate-passing. Use that, not
  compartment recovery.
- A genuine compartment-recovery path would need a real probabilistic
  high-resolution deconvolution (bMIND-style, with a prior constraining the
  non-target compartments' per-sample variation), and that method must itself
  clear the cell-mixture gates before being trusted.
- Single cell still helps — but as a *reference for proportion estimation*
  feeding residualisation, not as a route to a clean per-patient malignant
  expression matrix from bulk.

## 7. Bottom line

Single cell is the correct route, and a cell-type reference genuinely improves
composition control — but only through proportion-informed *residualisation*.
The harness showed that the more ambitious "recover the malignant compartment
and analyse within it" design is noise-dominated and should not be trusted
without a proper probabilistic deconvolution that has itself passed the
cell-mixture gates. This is the harness doing its job: a plausible, recommended
design was tested against ground truth and revised before it reached real data.
