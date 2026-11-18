# PT-identity vs treatment-relevant axes — IMmotion mapping (TCGA KIRC)

PT = PT_identity_no_FBP1. Partial correlations adjust for age+sex+grade+stage+immune/stromal infiltration. Family-wide BH.

## A. PT-identity partial correlation with each axis
| axis | r (adj) | q | PT-high or PT-low? |
|---|--:|--:|---|
| hif_target | +0.485 | 2.7e-31 | PT-HIGH |
| glycolysis | +0.411 | 4.2e-22 | PT-HIGH |
| vegf_ligand_hypoxia | +0.490 | 6.8e-32 | PT-HIGH |
| endothelial_angio | +0.409 | 4.9e-22 | PT-HIGH |
| angiogenesis | +0.481 | 6.1e-31 | PT-HIGH |
| t_effector | +0.284 | 8.1e-11 | PT-HIGH |
| myeloid_inflammation | -0.203 | 4.0e-06 | PT-LOW |
| mtorc1 | +0.097 | 2.7e-02 | PT-HIGH |
| nutrient_stress_upr | +0.119 | 7.5e-03 | PT-HIGH |
| oxphos_tca | +0.212 | 1.6e-06 | PT-HIGH |
| fatty_acid_oxidation | +0.717 | 8.5e-82 | PT-HIGH |
| emt | -0.217 | 8.8e-07 | PT-LOW |

## B. Angiogenesis split (does the vessel signal differ from tumor hypoxia?)
- PT vs tumor VEGF-ligand/hypoxia, adjusting for endothelial: r=+0.341 (p=1.5e-15)
- PT vs endothelial vessel, adjusting for tumor ligand:      r=+0.177 (p=5.1e-05)

## C. IMmotion-axis mapping (raw correlations among the predictive axes)
|  | pt_no_fbp1 | endothelial_angio | vegf_ligand_hypoxia | t_effector | myeloid_inflammation |
|---|---|---|---|---|---|
| pt_no_fbp1 | +1.00 | +0.44 | +0.51 | +0.25 | -0.13 |
| endothelial_angio | +0.44 | +1.00 | +0.67 | +0.23 | +0.08 |
| vegf_ligand_hypoxia | +0.51 | +0.67 | +1.00 | +0.33 | +0.26 |
| t_effector | +0.25 | +0.23 | +0.33 | +1.00 | +0.21 |
| myeloid_inflammation | -0.13 | +0.08 | +0.26 | +0.21 | +1.00 |

- PT vs endothelial-angiogenesis: +0.44
- PT vs T-effector: +0.25
- PT vs myeloid-inflammation: -0.13

## D. State profile by PT tertile (mean z-score per axis)
| axis | PT-low | PT-mid | PT-high |
|---|--:|--:|--:|
| hif_target | -0.59 | +0.20 | +0.39 |
| glycolysis | -0.59 | +0.20 | +0.39 |
| vegf_ligand_hypoxia | -0.56 | +0.19 | +0.37 |
| endothelial_angio | -0.55 | +0.21 | +0.34 |
| angiogenesis | -0.61 | +0.23 | +0.38 |
| t_effector | -0.30 | +0.10 | +0.20 |
| myeloid_inflammation | +0.21 | +0.02 | -0.23 |
| mtorc1 | -0.20 | +0.14 | +0.06 |
| nutrient_stress_upr | -0.33 | +0.17 | +0.16 |
| oxphos_tca | -0.45 | +0.09 | +0.36 |
| fatty_acid_oxidation | -0.98 | +0.14 | +0.83 |
| emt | +0.04 | +0.06 | -0.10 |

## E. CPTAC RNA replication (key axes)
- PT vs endothelial_angio: r=+0.446 (p=1.2e-06, n=109)
- PT vs t_effector: r=+0.152 (p=0.12, n=109)
- PT vs myeloid_inflammation: r=-0.273 (p=0.0041, n=109)
- PT vs vegf_ligand_hypoxia: r=+0.479 (p=1.3e-07, n=109)
- PT vs hif_target: r=+0.481 (p=1.2e-07, n=109)
