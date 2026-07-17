# Tumor-to-myeloid ligand-receptor analysis (GSE159115 ccRCC)

Question: does the PT-low malignant state show higher tumor-ligand / macrophage-receptor interaction potential in the same patients?

Design guardrails:
- Sender = malignant Tumor cells; receiver = Macro + Macro_MKI67 cells.
- Unit = patient; included patients require >= 100 tumor and >= 30 macrophage cells.
- PT state = malignant-cell PT_identity_no_FBP1 score.
- Interaction potential = mean of z-scored tumor ligand and z-scored macrophage receptor.
- Negative PT correlation means the interaction is higher at the PT-low pole.
- Exact p-values permute the patient PT scores across the seven patient-level interaction scores.

Included patients: SS_2005, SS_2006, SS_2007, SS_2017, SS_2022, SS_2023, SS_2026 (n=7).
Measured LR pairs: 43/44 fixed candidate pairs; 26 have >=5% detection on both sides.
PT vs macrophage fraction among annotated ccRCC cells: r=-0.484.

## A. Patient-level state summary
| patient | n tumor | n macrophage | macro fraction | PT score |
|---|--:|--:|--:|--:|
| SS_2005 | 992 | 522 | 0.345 | +0.172 |
| SS_2006 | 192 | 582 | 0.752 | -0.044 |
| SS_2007 | 1409 | 510 | 0.266 | +0.250 |
| SS_2017 | 710 | 1087 | 0.605 | -0.525 |
| SS_2022 | 1209 | 627 | 0.342 | -0.305 |
| SS_2023 | 3443 | 289 | 0.077 | +0.126 |
| SS_2026 | 1184 | 569 | 0.325 | -0.173 |

## B. Top expression-supported PT-low ligand-receptor candidates
| ligand | receptor | family | r(PT, LR) | p_low | q_low | r adj macro-frac | ligand detect | receptor detect |
|---|---|---|--:|--:|--:|--:|--:|--:|
| LGALS9 | CD44 | galectin_matrix | -0.942 | 0.002 | 0.085 | -0.924 | 0.07 | 0.72 |
| SPP1 | CD44 | osteopontin_matrix | -0.719 | 0.039 | 0.457 | -0.633 | 0.98 | 0.72 |
| SPP1 | ITGB1 | osteopontin_matrix | -0.524 | 0.099 | 0.607 | -0.593 | 0.98 | 0.51 |
| MIF | CD74 | mif_inflammation | -0.475 | 0.134 | 0.693 | -0.890 | 0.96 | 1.00 |
| SPP1 | ITGAV | osteopontin_matrix | -0.292 | 0.274 | 0.906 | -0.481 | 0.98 | 0.26 |
| C3 | C3AR1 | complement | -0.218 | 0.304 | 0.914 | +0.007 | 0.49 | 0.46 |
| TGFB1 | TGFBR1 | tgfb_immunosuppression | -0.220 | 0.319 | 0.914 | -0.650 | 0.34 | 0.22 |
| MIF | CXCR4 | mif_inflammation | -0.168 | 0.350 | 0.927 | +0.026 | 0.96 | 0.85 |
| TGFB1 | TGFBR2 | tgfb_immunosuppression | -0.107 | 0.402 | 0.962 | -0.378 | 0.34 | 0.29 |
| CSF1 | CSF1R | macrophage_survival | +0.131 | 0.573 | 0.991 | +0.649 | 0.14 | 0.57 |
| IL1B | IL1R1 | il1_inflammation | +0.143 | 0.617 | 0.991 | +0.136 | 0.16 | 0.07 |
| LGALS9 | HAVCR2 | checkpoint | +0.149 | 0.621 | 0.991 | +0.097 | 0.07 | 0.51 |
| IL6 | IL6ST | il6_inflammation | +0.235 | 0.701 | 0.991 | +0.074 | 0.07 | 0.27 |
| IL6 | IL6R | il6_inflammation | +0.293 | 0.725 | 0.991 | +0.065 | 0.07 | 0.27 |
| VEGFA | FLT1 | vegf_myeloid_endothelial | +0.285 | 0.731 | 0.991 | +0.253 | 0.84 | 0.13 |

Low-detection pairs are excluded from the main table even if their correlation is large; this mainly removes receptor-near-absent chemokine pairs such as CXCR2/CXCR1 in macrophages.

## C. Family-level signal
| family | pairs | mean PT-low strength (-r) | best p_low |
|---|--:|--:|--:|
| galectin_matrix | 1 | +0.942 | 0.002 |
| osteopontin_matrix | 3 | +0.512 | 0.039 |
| mif_inflammation | 2 | +0.321 | 0.134 |
| complement | 1 | +0.218 | 0.304 |
| tgfb_immunosuppression | 2 | +0.164 | 0.319 |
| macrophage_survival | 2 | -0.264 | 0.573 |
| il1_inflammation | 1 | -0.143 | 0.617 |
| checkpoint | 1 | -0.149 | 0.621 |
| il6_inflammation | 2 | -0.264 | 0.701 |
| vegf_myeloid_endothelial | 1 | -0.285 | 0.731 |
| adhesion | 3 | -0.589 | 0.768 |
| phagocytosis | 1 | -0.412 | 0.824 |
| myeloid_chemotaxis | 3 | -0.587 | 0.826 |
| myeloid_tcell_chemotaxis | 1 | -0.550 | 0.909 |
| phagocytosis_checkpoint | 1 | -0.697 | 0.951 |
| semaphorin | 1 | -0.823 | 0.980 |

## D. Random-pair control
- Expression-supported curated-pair mean PT-low strength (-r): -0.153.
- Expression-supported curated-pair best PT-low strength (-r): +0.942.
- Random expression-supported ligand/receptor combinations from the same measured gene pool, same number of pairs: mean-strength empirical p=0.144; best-pair empirical p=0.042.

## Interpretation
- 1 candidate pairs pass BH q<=0.10 for higher interaction potential at the PT-low pole.
- Because receptor expression is computed within macrophages, the LR score is not merely a bulk myeloid-fraction score; however, n=7 makes macro-fraction adjustment descriptive only.
- A positive result here supports a tumor-myeloid signaling hypothesis for the replicated PT-low/myeloid bulk pole. It does not prove recruitment, direction, or treatment response.
