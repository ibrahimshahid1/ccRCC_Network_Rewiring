# Amendment to SPEC_2026-11-05_S3: post hoc analyses

Written 2026-11-05 evening, after the Part A to F outputs were read. Everything here is post hoc and labelled so wherever it is used. Nothing here changes a threshold, a label or the verdict from the specification. The specification file is unchanged.

## What prompted this
Read results that prompted these analyses:
1. The rule labels both limbs SUPPORTED, but random gene scores reach T2 0.262 and partial r with myeloid 0.404. Hallmark exceeds them by 0.066 and about 0.09.
2. Random genes have mean pairwise r 0.281 in TCGA, 0.099 in CPTAC and 0.005 in E-MTAB-1980, and Hallmark correlates 0.857 with G in TCGA. What G is was not specified.
3. A set of 183 genes has a narrow random distribution. Random sets are the wrong kind of null for a curated pathway, because almost any curated set is coherent and differs from a random mixture. This limits what "beyond R-P" means.
4. Hallmark Hypoxia contains immediate-early and NF-kB genes, and the myeloid module is made of inflammatory genes that are also induced by tissue stress. Their association could reflect a shared stress response rather than hypoxia or myeloid cells.
5. Leukocyte fraction by DNA methylation does not follow the myeloid association.

## Analyses, fixed before any of them was computed
P1. What G is. In TCGA and CPTAC: correlation of G with the share of TPM in the 100 most abundant genes (by cohort mean), in MT- genes, in hemoglobin genes, number of genes above TPM 1, ABSOLUTE purity (TCGA), immune and stromal modules, PT. Variance of G explained by TSS and by plate (TCGA barcode). Compositional test: renormalize TPM after removing the 100 most abundant genes and MT- genes, then recompute G and the mean pairwise r of 200 random 50-gene sets. If coherence falls to at most half, the factor is at least half compositional. Image recoverability of G through the Part D procedure.

P2. Curated pathway negative controls. All 50 sets of the retrieved Hallmark library, with PT, FBP1, FAO and outcome genes removed, through the same immune model (myeloid_inflammation) and the same Part D procedure (T1, T2). Report the rank of Hypoxia among 50 and the sets above it. Read: hypoxia-specific against curated pathways if its rank is in the top 5 of 50 in TCGA and CPTAC for immune, and in TCGA for images; otherwise not specific.

P3. Stress overlap. Hallmark Hypoxia split into genes shared with Hallmark TNFA_SIGNALING_VIA_NFKB (same library) and the remainder. Each part through the immune model and Part D, with new R-P sets (500) for each part.

P4. Cell source. GSE159115 pseudobulk (7 ccRCC patients): a gene is tumor-dominant if the tumor pseudobulk CP10K mean is at least half the sum of the means over tumor, myeloid, lymphoid, endothelial and stromal classes. Hallmark and hif_target split accordingly, each part through the immune model and Part D with new R-P sets (500). Seven patients, one platform; descriptive.

P5. Composition and G against random. T3 and T2 given G for the R-P sets of Hallmark and immotion_angio. Partial r with myeloid given G for the R-P sets of Hallmark in TCGA and CPTAC.

P6. Single genes. EPAS1 and HIF1A mRNA with PT against 2000 random single genes from the same expression decile in each of the three cohorts.

P7. Published scores. Spearman of the cBioPortal Buffa, Winter and Ragnum scores with the gene-list score, before and after removing G. If removing G raises agreement, the disagreement in the first pass comes from G.

P8. Detection counts of HIF1A, EPAS1, CA9, ARNT and VEGFA protein in CPTAC.

## Reporting
Reported beside the specification results, under a post hoc heading. A post hoc result is not cited as a confirmation of a rule label.
