# Dataset opportunity triage for PT-low/myeloid ccRCC follow-up

Status: 2026-07-01. Purpose: decide which next-phase analyses are actually
doable with data we can access, rather than expanding the project into
wish-list territory.

## Highest-value analyses we can do now

### 1. Genetic driver mapping along the PT-low/myeloid continuum

**Question.** Which genomic lesions push tumors toward the PT-low/myeloid/EMT
pole: VHL, PBRM1, BAP1, SETD2, CDKN2A/B/9p loss, TP53, etc.?

**Data available now.**
- Local TCGA KIRC RNA, clinical, and WXS mutation file:
  `ccrcc_data/tcga_kirc/TCGA-KIRC.star_tpm.tsv.gz`
  `ccrcc_data/tcga_kirc/TCGA-KIRC.somaticmutation_wxs.tsv.gz`
  `ccrcc_data/tcga_kirc/TCGA-KIRC.clinical.tsv.gz`
- Local CPTAC ccRCC transcriptomics, proteomics, phosphoproteomics, clinical:
  `ccrcc_data/cptac_ccrcc/*.csv`

**Missing but fetchable.**
- 9p/CDKN2A/B copy-number loss is not local yet. It should be fetchable from
  GDC/cBioPortal/UCSC Xena copy-number resources, but needs a small data-fetch
  step.

**Feasibility.** High. This is the best immediate computational extension.

**Honest ceiling.** Association, not causality. Stronger if the same direction
appears in TCGA and CPTAC.

### 2. Pathology foundation-model / WSI deep-learning branch

**Question.** Can H&E morphology recover the frozen RNA-defined PT-low/myeloid
continuum, and does an image-derived PT-low score add information beyond grade
and stage?

**Data available now.**
- GDC TCGA-KIRC open-access Slide Image files.
- Metadata query found 2,173 `.svs` slide files across 537 cases.
- Primary-tumor diagnostic `DX` slides: 518 slides across 513 cases.
- One primary-tumor diagnostic `DX` slide overlaps local RNA labels for 510
  patients.

**Local files created.**
- `data/pathology/gdc_tcga_kirc/tcga_kirc_slide_metadata.json`
- `data/pathology/gdc_tcga_kirc/tcga_kirc_wsi_dx_labels.csv`
- `data/pathology/gdc_tcga_kirc/manifest_tcga_kirc_dx_smoke8.tsv`
- `data/pathology/gdc_tcga_kirc/manifest_tcga_kirc_dx_pilot48.tsv`
- `data/pathology/gdc_tcga_kirc/manifest_tcga_kirc_dx_all_rna_overlap.tsv`

**Download sizes.**
- Smoke test: 8 slides, 1.4 GiB.
- Stratified pilot: 48 slides, 20.5 GiB.
- Full RNA-overlap DX set: 510 slides, 434.1 GiB.

**Feasibility.** High for smoke/pilot. Medium for the full set because storage,
download time, tiling, and embeddings become the limiting factors.

**Honest ceiling.** This is the strongest computational deep-learning extension
because it adds a new modality, not another deterministic transform of RNA.
It can show morphologic recoverability and spatially suggestive regions, but
without spatial transcriptomics it does not prove cell-cell topology.

## 3. Perturbation/metabolism vulnerability layer

**Question.** Do PT-low-like kidney cancer cell lines show dependencies or drug
sensitivities tied to HIF2, chromatin/PBAF, UPR/proteasome, redox, ferroptosis,
amino-acid transport, glycolysis, or FAO/OXPHOS?

**Data available.**
- DepMap/CCLE: expression, CRISPR gene effects, cell-line metadata. Public bulk
  downloads are available through the DepMap portal.
- PRISM Repurposing: public viability screens, primary screen of 4,518 compounds
  across 578 cell lines and secondary screen of 1,448 compounds across 499 cell
  lines. The PRISM page exposes direct Figshare CSV links.
- GDSC: public drug sensitivity and genomic-feature downloads; the GDSC download
  page supports tissue-specific KIRC analyses.

**Feasibility.** Medium-high. Data are public, but downloads are large and
kidney/ccRCC cell-line n will be small.

**Honest ceiling.** Hypothesis-generating. It cannot prove a therapeutic target,
but can nominate dependencies to test.

## 4. Additional single-cell validation / tumor-myeloid analysis

**Question.** Does the PT-low malignant state reproducibly associate with
macrophage programs or candidate tumor-macrophage ligand-receptor signals in
other RCC single-cell cohorts?

**Data available now.**
- Local GSE159115 raw 10x H5 and annotations:
  `ccrcc_data/scrna/GSE159115/`
- This already supports tumor/macrophage analysis across seven ccRCC patients.

**Need to research further.**
- Additional public ccRCC scRNA cohorts with raw counts + patient labels + tumor
  and myeloid annotations. This pass did not confirm a second ready-to-download
  cohort.

**Feasibility.** Medium. The local dataset is done; external validation depends
on finding a suitable cohort.

**Honest ceiling.** Still correlative unless paired with spatial or perturbation.

## Controlled-access but scientifically decisive

### 4. IMmotion treatment interaction

**Question.** Does the continuous PT axis modify benefit from anti-angiogenic
therapy, checkpoint blockade, or ICI+VEGF therapy?

**Data availability.**
- IMmotion151: EGA `EGAS00001004353`. The EGA page lists 823 RNA-seq-profiled
  tumors, log2(TPM+1) expression, PFS/ORR/clinical data, mutation calls, and
  FASTQs. Controlled access via DAC.
- IMmotion150 / cross-indication PD-L1 blockade study: EGA `EGAS00001004343`.
  The EGA page lists clinical data from IMvigor210/POPLAR/IMmotion150,
  RNA-seq FASTQs, WES FASTQs, TPM matrices, and manuscript RData. Controlled
  access via DAC.

**Feasibility.** Administratively gated. Needs a PI/institutional sponsor and
data-use agreement.

**Honest ceiling if obtained.** This is the path to a real predictive-biomarker
test: `PFS ~ treatment * PT_state + covariates`, frozen before touching data.

### 5. JAVELIN Renal 101 / CheckMate / BIONIKK

**Question.** Validation of treatment interaction across IO+TKI, IO-only, or
strategy-randomized RCC cohorts.

**Data availability.**
- Published signatures and analyses exist, but I did not confirm an open
  patient-level expression + arm + outcome download route in this pass.
- Treat as sponsor/controlled-access until proven otherwise.

**Feasibility.** Medium-low without a collaborator.

## Probably not immediately available as a public computational dataset

### 6. Spatial topology of the PT-low/myeloid niche

**Question.** Do PT-low malignant regions physically co-localize with suppressive
macrophages, and do LGALS9-CD44 / SPP1-CD44 / MIF-CD74 localize at the interface?

**What I found.**
- I did not identify a clean open ccRCC spatial transcriptomics dataset with
  usable coordinates, expression, and annotations in this search pass.
- RCdpia provides public renal-carcinoma digital pathology annotations, including
  TCGA ccRCC cases, but this is WSI/pathology, not spatial transcriptomics.

**Feasibility.** Medium only if a public spatial RCC dataset is found; otherwise
  low. A dedicated GEO/HTAN/HuBMAP/Cancer Data Service search could be the next
  step, but it is not as immediately runnable as genetic mapping or DepMap/PRISM.

## Wet-lab or collaborator-dependent

### 7. Causality / lineage restoration

**Question.** Does restoring HNF4A/PAX8/PT identity reduce macrophage recruitment
or alter macrophage polarization?

**Data need.** Isogenic cell models, perturbation, co-culture, migration assays,
cytokine profiling, or perturb-seq.

**Feasibility.** Low computationally; high only with a wet-lab collaborator.

### 8. Treatment-pressure dynamics

**Question.** Is PT-low/myeloid pre-existing, selected by therapy, or induced
under treatment?

**Data need.** Matched pre/post-treatment biopsies with RNA/scRNA/spatial and
clinical response.

**Feasibility.** Low until a public matched RCC cohort is identified or a
collaboration is available.

## Recommended sequence

1. **Run genetic driver mapping now.** Use local TCGA WXS plus CPTAC. Add 9p/CNA
   once a small copy-number fetch is solved.
2. **Start the WSI smoke/pilot branch.** Download smoke8 first, verify slide
   reading and tile extraction, then extract foundation-model embeddings for
   pilot48.
3. **Run DepMap/PRISM/GDSC perturbation-metabolism screen.** Keep it explicitly
   hypothesis-generating because ccRCC cell-line n is small.
4. **Keep IMmotion access moving in parallel.** This is the only route to a
   predictive-biomarker claim.
5. **Do a dedicated spatial-dataset hunt.** Only start spatial analysis if a
   real open ccRCC spatial dataset is confirmed.

## Sources checked

- EGA IMmotion151 `EGAS00001004353`: controlled-access RNA, clinical/PFS/ORR,
  mutation and FASTQ datasets for advanced RCC.
- EGA IMmotion150/cross-indication PD-L1 study `EGAS00001004343`: controlled
  clinical, RNA-seq, WES, TPM matrices, and manuscript RData.
- GDC CPTAC ccRCC page: open and controlled proteogenomic resources for CPTAC
  ccRCC.
- GDC API TCGA-KIRC Slide Image query: open-access WSI metadata and file IDs for
  diagnostic and tissue-section `.svs` files.
- PRISM Repurposing resource: public primary/secondary viability screens with
  direct CSV downloads.
- GDSC downloads page: public drug sensitivity and genomic datasets, including
  KIRC tissue-specific analysis options.
- RCdpia renal carcinoma pathology annotation dataset: public RCC WSI/pathology
  annotation resource, not molecular spatial transcriptomics.
