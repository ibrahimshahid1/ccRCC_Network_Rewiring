# PT-identity vs EXACT published treatment-predictive signatures

PT = PT_identity_no_FBP1. IMmotion150/151 + JAVELIN-101 signatures. Partial corr adjusts age+sex+grade+stage+infiltration; '+amp' also removes tumor-metabolic amplitude.

## A. PT-identity vs each published signature (TCGA)
| signature | r (adj) | r (adj+amp) | PT pole | trial meaning |
|---|--:|--:|---|---|
| immotion_angio | +0.478 | +0.309 | PT-high | Angio-high => VEGF-TKI (sunitinib) benefit (IMmotion151) |
| immotion_teff | +0.215 | +0.236 | PT-high | Teff-high => atezo+bev benefit (IMmotion151) |
| immotion_myeloid | -0.307 | -0.372 | PT-low | Myeloid-high => worse / angio-low group (IMmotion151) |
| javelin26 | +0.230 | +0.319 | PT-high | JAVELIN26-high => avelumab+axitinib PFS benefit (JAVELIN-101) |

## B. Published-signature profile by PT state (mean z)
| state | immotion_angio | immotion_teff | immotion_myeloid | javelin26 |
|---|--:|--:|--:|--:|
| PThi_VEGFhi | +0.66 | +0.15 | -0.18 | +0.08 |
| PThi_VEGFlo | -0.17 | +0.27 | -0.37 | +0.24 |
| PTlo_MYELOIDlo | -0.63 | -0.54 | -0.64 | -0.55 |
| PTlo_MYELOIDhi | -0.18 | +0.04 | +0.85 | +0.14 |

## C. CPTAC RNA replication (adjust age+sex+grade)
- PT vs immotion_angio: r=+0.471 (p=2.4e-07, n=109)
- PT vs immotion_teff: r=+0.122 (p=0.21, n=109)
- PT vs immotion_myeloid: r=-0.359 (p=0.00012, n=109)
- PT vs javelin26: r=+0.094 (p=0.33, n=109)
