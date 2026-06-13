# ccRCC Network Rewiring

Research code for developing and stress-testing a co-expression network
rewiring method, then applying it to clear-cell renal cell carcinoma (ccRCC)
using TCGA KIRC, CPTAC ccRCC, and GSE159115 single-cell RNA-seq data.

> **Current status, June 13, 2026:** active research prototype. The repository
> contains a useful synthetic methodology harness and several completed ccRCC
> analyses, but it is not yet a publication-ready or fully reproducible
> statistical pipeline. Some downstream artifacts were generated from an older
> silent-shifter definition and are not synchronized with the current method.

## Main Questions

This repository asks four related questions:

1. **Can a network-rewiring detector be developed against planted truth rather
   than tuned against attractive real-data findings?**
2. **Which genes change their co-expression neighborhoods across ccRCC grade,
   stage, tumor/normal status, or driver-mutation status?**
3. **Can a gene be called a "silent shifter": significantly rewired while its
   expression is positively equivalent between groups?**
4. **Do candidate network states recur across patients, translate to protein or
   phosphorylation, or add clinical information beyond grade and stage?**

The project began with bulk RNA, found that cell composition can dominate
co-expression differences, added a synthetic cell-mixture benchmark, and then
explored single-cell and module-level follow-up analyses.

## What Is Implemented

### 1. Synthetic methodology harness

`methodology_benchmark/` contains a simulator, a fixed development benchmark,
and the current detector.

The current detector:

- builds a shared top-120 absolute-correlation skeleton;
- removes three leading sample-space components in bulk analyses;
- scores each gene by the sum of absolute Fisher-z correlation changes across
  its skeleton edges;
- estimates a standardized pooled permutation null from 150 label
  permutations;
- applies Benjamini-Hochberg q-values at 0.10 to rewiring p-values; and
- requires a two-one-sided equivalence test at p <= 0.05 within a fixed 0.30
  expression margin.

The benchmark simulates malignant and non-malignant compartments, planted
rewiring, differential-expression confounders, composition confounders, and
null datasets. Its score combines AUROC and sensitivity, with gates on null,
DE-confounder, and composition-confounder call rates.

### 2. TCGA KIRC bulk discovery

`ccrcc_analysis/prep_ccrcc.py` creates a 1,200-gene high-variance panel from
TCGA KIRC log2-TPM data. `analyze_contrast.py` evaluates:

- grade G1/G2 versus G3/G4;
- stage I/II versus III/IV;
- concordant low-grade/early-stage versus high-grade/late-stage tumors; and
- adjacent normal versus primary tumor as a positive-control contrast.

`analyze_mutation_contrast.py` evaluates VHL, PBRM1, BAP1, and SETD2 mutant
versus wild-type tumors.

### 3. Single-cell malignant-transformation analysis

`prep_scrna.py`, `analyze_scrna.py`, and `scrna_neighborhood.py` compare
GSE159115 malignant cells with normal proximal-tubule cells, residualizing
library depth, detected-gene count, mitochondrial fraction, and a ribosomal
translation score. They produce pooled and per-tumor-patient rewiring calls,
focus-gene neighborhoods, glycolysis coordination, and recurrence summaries.

These outputs are exploratory. Cells, not patients, are permuted, and the same
normal-cell pool is reused in every tumor-patient comparison.

### 4. Clinical and cross-omic follow-up

- `survival_analysis.py` tests a frozen network score with Kaplan-Meier, Cox,
  likelihood-ratio, concordance, and out-of-bag bootstrap analyses.
- `cptac_validate.py` tests legacy silent-shifter candidates against CPTAC
  protein and phosphosite grade associations.
- `bulk_module_test.py` tests hypoxia/glycolysis and proximal-tubule identity
  abundance scores in TCGA.
- `cptac_pt_validate.py` examines proximal-tubule identity module coherence and
  grade association at protein and phosphoprotein levels.

## Current Results

### Current synthetic benchmark

The current method was executed in a clean temporary Python 3.12 environment
during this audit:

| Metric | Result |
|---|---:|
| Benchmark score | 0.5684 |
| AUROC | 0.8035 |
| Sensitivity at q <= 0.10 | 0.3333 |
| Null false-call rate | 0.0230 |
| DE-confounder call rate | 0.0056 |
| Composition-confounder call rate | 0.0273 |

All three benchmark gates passed. These numbers measure performance on the
fixed simulator and seeds used during method development; they are not external
validation of real-data calibration.

### Current bulk rewiring outputs

The current composition-adjusted, TOST-based result CSVs report:

| Contrast | Rewired genes | Silent shifters |
|---|---:|---:|
| Grade | 200 / 1,200 | 36 |
| Stage | 323 / 1,200 | 40 |
| Concordant extremes | 250 / 1,200 | 13 |
| Tumor versus normal | 1,099 / 1,200 | 8 |

Only **3 genes** are silent shifters in all three current aggressiveness
contrasts: `FPR3`, `SLC16A3`, and `SNORD17`. Fifteen occur in at least two.

The tracked `silent_shifters_aggressiveness.csv` instead contains the older
60-gene three-contrast set. It predates the current PCA-adjusted TOST rerun.
Consequently, the tracked survival and cross-omic validation outputs are
historical results for the older 60-gene set, not validation of the current
three-gene intersection.

### Current driver-mutation outputs

| Driver | Mutant | Wild-type | Rewired | Silent shifters |
|---|---:|---:|---:|---:|
| VHL | 174 | 203 | 0 | 0 |
| PBRM1 | 155 | 222 | 123 | 2 |
| BAP1 | 41 | 336 | 0 | 0 |
| SETD2 | 46 | 331 | 0 | 0 |

`mutation_specificity.csv`, its cached arrays, and
`driver_mutation_findings.txt` reflect an older method state and should not be
combined with this table until regenerated.

### Single-cell outputs

The prepared matrix contains 9,139 malignant cells from seven tumor patients
and 1,941 normal proximal-tubule cells. The normal cells are materially drawn
from three donors, while one additional donor contributes only three cells.

The current pooled run calls 363 of 800 genes silent shifters, and 56 are called
in all seven tumor-patient comparisons. The neighborhood report classifies 798
of 800 genes as rewired. That near-global result, together with cell-level
pseudoreplication and donor imbalance, is a warning that the inferential null is
not calibrated for this design. Use these outputs to generate hypotheses about
PT identity, hypoxia, glycolysis, and stress programs, not as gene-level
statistical discoveries.

### Module and outcome follow-up

The clearest current biological result is an abundance-level proximal-tubule
identity module:

- lower in high grade and late stage in TCGA;
- associated with overall survival after clinical and proxy-purity adjustment;
- coherent at the CPTAC protein level, with mean pairwise correlation 0.395;
- not significantly associated with CPTAC grade at the protein-score level
  (p = 0.337).

This is a module-expression result, not validation of network rewiring. The
CPTAC coherence estimate has no uncertainty interval, and the per-gene and
phosphosite follow-ups are unadjusted for multiplicity.

The legacy 60-gene survival score was null univariately and added essentially
no validated discrimination beyond clinical variables: out-of-bag mean
C-index gain +0.0009, 95% interval -0.0160 to +0.0106.

## Statistical Audit

### Strengths

- Synthetic planted truth is used for method development instead of optimizing
  discovery counts or p-values on ccRCC data.
- Null, differential-expression, and composition-confounder gates are explicit.
- The project records negative and contradictory findings instead of hiding
  them.
- Survival scoring was frozen before the outcome analysis, and incremental
  value was checked with out-of-bag bootstrap evaluation.
- CPTAC provides an independent cohort for cross-omic follow-up.
- The code explicitly recognizes composition confounding and the instability
  of defining "silent" as merely not statistically significant for DE.

### Critical limitations

1. **Single-cell inference uses the wrong replication unit.** Cells are nested
   within patients, but labels are permuted at cell level. Normal and malignant
   conditions are also entangled with donor and sample identity. Per-patient
   reruns reuse one normal pool and therefore are not independent replications.
2. **The artifact chain is stale.** Current bulk contrast CSVs, the legacy
   60-gene aggregation, survival validation, CPTAC validation, driver matched
   caches, and narrative reports do not all represent the same method version.
3. **The pooled permutation p-values do not have demonstrated real-data FDR
   control.** Gene-specific null statistics are standardized and pooled across
   genes before BH correction. Calibration has only been shown under the
   simulator used to develop the method.
4. **PCA removal is not an identified composition model.** Leading components
   can contain tumor biology as well as purity or cell mixture. Removing three
   components may erase signal or leave composition residuals.
5. **The benchmark is a development set, not a held-out validation set.** The
   same fixed seeds and simulation family were repeatedly used to select method
   settings. External simulation regimes and untouched seeds are needed.

### Additional limitations

- Five TCGA tumor rows are repeat samples from already represented patients;
  bulk contrast scripts currently treat all rows as independent.
- The 0.30 TOST margin is not biologically calibrated across bulk log2-TPM and
  residualized single-cell log-expression scales. Equivalence p-values are not
  multiplicity-adjusted.
- The 1,200-gene and 800-gene variance panels make inference conditional on
  data-driven panels and exclude most of the transcriptome.
- The neighborhood script takes the first elements of Python sets for displayed
  edge examples, making those examples arbitrary and potentially
  non-reproducible.
- Module analyses test several outcomes, drivers, and models without a declared
  family-wide multiplicity plan.
- Cox proportional-hazards assumptions are not checked, and grade/stage are
  collapsed to binary variables.
- Data downloads are not checksum-verified or version-pinned. CPTAC source
  selection can change with package releases.
- There is no current dependency lockfile, automated test suite, CI workflow,
  or end-to-end artifact manifest.

## Evidence-Level Summary

| Claim | Current evidence level |
|---|---|
| The synthetic detector can recover planted rewiring in its development simulator | Supported within that simulator; needs held-out regimes |
| Bulk ccRCC contains composition-sensitive co-expression differences | Supported |
| A stable set of current aggressiveness silent shifters exists | Preliminary; only 3 recur across current contrasts |
| Driver-specific silent rewiring is a broad ccRCC feature | Not supported by current outputs |
| Malignant cells reorganize PT-identity and glycolysis neighborhoods | Biologically plausible, statistically exploratory |
| The PT-identity abundance module is clinically associated in TCGA | Supported in-sample; needs external clinical replication |
| The legacy silent-shifter score improves prognosis | Not supported |
| Silent shifters translate to CPTAC protein or phosphosite changes | Not supported for the legacy set |

## Repository Layout

```text
ccrcc_analysis/             Analysis scripts and tracked result artifacts
ccrcc_analysis/artifacts/   CSV, Markdown, text, and figure outputs
ccrcc_data/                 Download scripts; large downloaded cohorts are ignored
methodology_benchmark/      Simulator, detector, benchmark, scoring, and sweep
methodology_benchmark/results/
                            Historical sample-size sweep outputs
writeup/                    May 2026 scope report and single-cell design memo
cancer_texts/               Local, untracked literature PDFs; not used by code
```

## Data

Large source data are intentionally ignored by Git.

| Cohort | Role | Local path |
|---|---|---|
| TCGA KIRC | Bulk RNA discovery, clinical outcomes, mutations | `ccrcc_data/tcga_kirc/` |
| CPTAC ccRCC | Protein and phosphoprotein follow-up | `ccrcc_data/cptac_ccrcc/` |
| GSE159115 | Malignant and normal proximal-tubule single-cell analysis | `ccrcc_data/scrna/GSE159115/` |

The current local workspace occupies about 1.6 GB, including approximately
663 MB of cohort data and 191 MB of untracked literature PDFs.

## Environment

There is currently no pinned environment file for the ccRCC code. The scripts
require at least:

```text
numpy
pandas
scipy
matplotlib
lifelines
h5py
requests
cptac
```

Use a Python version supported by the installed scientific stack. On the
audited machine, `python3` points to Python 3.14 without SciPy, so the benchmark
does not run in the default shell environment.

Example setup:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install numpy pandas scipy matplotlib lifelines h5py requests cptac
```

## Running the Project

### Synthetic benchmark

```bash
python methodology_benchmark/benchmark.py
python methodology_benchmark/run_benchmark.py
```

### Bulk cohorts

```bash
python ccrcc_data/fetch_ccrcc_data.py
python ccrcc_analysis/prep_ccrcc.py

python ccrcc_analysis/analyze_contrast.py grade
python ccrcc_analysis/analyze_contrast.py stage
python ccrcc_analysis/analyze_contrast.py concordant
python ccrcc_analysis/analyze_contrast.py tumor_normal

python ccrcc_analysis/analyze_mutation_contrast.py
```

There is currently no script that rebuilds
`silent_shifters_aggressiveness.csv` from the three current contrast CSVs.
Create that aggregation step before rerunning survival or legacy CPTAC
validation.

### Single-cell cohort

```bash
python ccrcc_data/fetch_scrna_ccrcc.py GSE159115
```

GSE159115 downloads as a raw archive. Extract the 10x HDF5 files into
`ccrcc_data/scrna/GSE159115/h5/` before preprocessing.

```bash
python ccrcc_analysis/prep_scrna.py
python ccrcc_analysis/analyze_scrna.py
python ccrcc_analysis/scrna_neighborhood.py
python ccrcc_analysis/bulk_module_test.py
python ccrcc_analysis/cptac_pt_validate.py
```

`analyze_scrna.py` processes only two uncached runs per invocation, so it must
be rerun until all pooled and patient caches exist.

## Required Work Before Scientific Release

1. Add a pinned environment and make the benchmark runnable from a clean clone.
2. Add artifact metadata containing method version, parameters, input hashes,
   sample counts, and generation time.
3. Rebuild the aggressiveness aggregation, survival analysis, CPTAC validation,
   and mutation-specificity caches from one current method commit.
4. Collapse or model repeated TCGA patient samples.
5. Replace cell-level single-cell tests with patient-level pseudobulk,
   mixed-effects, or patient-stratified inference using enough independent
   donors.
6. Add held-out simulator families and seeds that were never used during method
   selection.
7. Calibrate the equivalence margin by assay and define multiplicity families
   before testing.
8. Add tests for FDR behavior, sample alignment, patient uniqueness, artifact
   freshness, and deterministic neighborhood selection.
9. Add an external cohort for clinical and network replication.
10. Reconcile the large tracked deletion of the predecessor repository and add
    an explicit license before publishing on GitHub.

## Interpretation

This repository is most valuable today as a transparent record of methodology
development and failure analysis. It demonstrates good instincts around planted
truth, composition confounding, negative validation, and avoiding outcome-driven
tuning. Its current ccRCC findings should be separated into:

- **credible descriptive or abundance-level observations**, especially loss of
  proximal-tubule identity with aggressive disease; and
- **exploratory network hypotheses**, especially single-cell edge rewiring and
  silent-shifter gene lists.

The next milestone is not a larger discovery list. It is one synchronized,
patient-level, versioned analysis whose calibration and validation match the
claims made from it.
