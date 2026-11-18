# Second amendment to SPEC_2026-11-05_S3: post hoc analyses

Written 2026-11-05 evening, after the first amendment's outputs and the flagged-excluded labels were read. Everything here is post hoc. It changes no threshold, label or verdict.

## What prompted this
1. In TCGA, renormalizing TPM without the 100 most abundant genes and MT- genes lowered random-gene coherence from 0.226 to 0.087, and G correlates -0.821 with the top-100 TPM share. G is therefore partly a compositional property of TPM. PT correlates 0.405 with G, so this concerns the PT results in the manuscript.
2. The flagged-excluded morphology label for Hallmark is EXCLUDED while the all-tumor label is SUPPORTED. Given G, the all-tumor T2 is 0.166 against a random median of 0.028. It is not known whether the flag exclusion changes that reading.

## Analyses, fixed before any of them was computed
P9. PT results given G. In TCGA and CPTAC: PT HR in the main model (TCGA: age, sex, grade_high, stage_high, ABSOLUTE purity; CPTAC: age, sex, grade_high, stage_high) with and without G; and with G renormalized as in P1. PT with FAO and PT with myeloid inflammation, as Pearson r and partial r given G, with 2000 patient resamples. Read: PT HR robust to G if the HR with G lies inside the 95 percent interval of the HR without G and its upper limit stays below 1 where it was below 1. Same for PT with FAO, requiring the interval to exclude 0 with G.

P10. Flagged-excluded morphology given G and composition. In the image patients without flagged tumors, with folds and residualization redone and new R-P sets (1000): T2 given G, and T3, for hallmark_hypoxia and immotion_angio. Percentile in R-P through the identical procedure.

## Reporting
Reported beside the specification results, under a post hoc heading.
