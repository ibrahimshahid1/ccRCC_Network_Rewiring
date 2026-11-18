# Aim-1: PT-identity vs differentiation-metabolism axes (TCGA KIRC)

n = 518 tumors. Family-wide BH across 16 tests (concern 8). PT-identity correlation with each axis:

| axis | r (unadj) | q (unadj) | r (adj: infiltration+grade+stage+age+sex, no mirror) | q (adj) | r (adj + leave-axis-out amplitude) | r (adj + self-inclusive amplitude, superseded) |
|---|--:|--:|--:|--:|--:|--:|
| hif_target | +0.478 | 1.0e-29 | +0.473 | 1.8e-29 | +0.247 | +0.162 |
| glycolysis | +0.427 | 7.8e-24 | +0.412 | 3.2e-22 | +0.029 | -0.049 |
| hypoxia_glycolysis | +0.409 | 6.0e-22 | +0.390 | 6.3e-20 | +0.002 | -0.129 |
| mtor_stress | -0.005 | 9.1e-01 | -0.035 | 4.6e-01 | -0.527 | -0.571 |
| emt | -0.081 | 7.6e-02 | -0.229 | 2.2e-07 | -0.391 | -0.391 |
| angiogenesis | +0.471 | 2.5e-29 | +0.474 | 1.8e-29 | +0.311 | +0.300 |
| immune | +0.198 | 7.8e-06 | +0.289 | 3.7e-11 | +0.200 | +0.349 |
| stromal | -0.136 | 2.3e-03 | -0.213 | 1.4e-06 | -0.351 | -0.349 |

## Sign audit verdict
- No sign bug was found: all PT/HIF/glycolysis/angiogenesis genes in the shared definitions are scored in the positive-expression direction.
- The positive HIF/glycolysis/angiogenesis coupling is not an FBP1 tautology; using PT_identity_no_FBP1 gives adjusted correlations of hif_target +0.485, glycolysis +0.411, angiogenesis +0.481.
- The old claim that PT-identity should anticorrelate with HIF/glycolysis/angiogenesis is rejected in this bulk module-score analysis. The amplitude column above excludes the tested axis's genes; a covariate built from those genes cannot show that an axis is an amplitude effect.
- Genes present in cache: PT-identity 11/11; HIF-target 11/11; glycolysis 14/14; angiogenesis 8/8

- PT-identity vs FBP1: r = +0.777 (p = 7.9e-109)
- PT-identity vs FBP1 expected positive (FBP1 is a PT gene); the leave-one-out PT score (pt_no_fbp1) is used for the axis correlations here. The survival ladder fits pt_identity (M3, M5, M7) and pt_no_fbp1 (M3b) separately.
