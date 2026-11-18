# E3 — stable replicating STATES, or a continuum? (TCGA KIRC + CPTAC)

n = 533 tumors; 11 axes. PT = PT_identity_no_FBP1. Consensus R=600, 80% subsample.

## E1 dimensionality diagnostic
- Variance explained: PC1 0.46, PC2 0.16, PC3 0.11 (cum 0.74).
- corr(PC1, global metabolic amplitude) = -0.95 (PC1 IS largely the amplitude axis).
- PC1 loadings (low->high): hif_target -0.40, glycolysis -0.39, vegf_ligand_hypoxia -0.39, mtorc1 -0.33, nutrient_stress_upr -0.31, endothelial_angio -0.30, emt -0.28, fatty_acid_oxidation -0.28, myeloid_inflammation -0.18, t_effector -0.17, oxphos_tca -0.14

## E3 consensus stability (PAC lower = more stable; on amplitude-controlled axes)
| k | PAC (amp-ctrl) | silhouette (amp-ctrl) | silhouette (raw) |
|---|--:|--:|--:|
| 2 | 0.502 | 0.238 | 0.421 |
| 3 | 0.245 | 0.177 | 0.330 |
| 4 | 0.510 | 0.144 | 0.199 |
| 5 | 0.352 | 0.144 | 0.151 |
| 6 | 0.362 | 0.145 | 0.138 |

Most stable k (min PAC) = **3** (PAC 0.245, silhouette 0.177); mixed fraction (sil<0.10) = **0.27**.

### Cluster centroids (amplitude-controlled z)
|    |   n |   pt_mean |   hif_target |   glycolysis |   vegf_ligand_hypoxia |   endothelial_angio |   t_effector |   myeloid_inflammation |   mtorc1 |   nutrient_stress_upr |   oxphos_tca |   fatty_acid_oxidation |   emt |
|---:|----:|----------:|-------------:|-------------:|----------------------:|--------------------:|-------------:|-----------------------:|---------:|----------------------:|-------------:|-----------------------:|------:|
|  0 | 209 |     -0.48 |         0.09 |        -0    |                  0.13 |                0.12 |         0.18 |                   0.79 |     0.29 |                  0.28 |        -0.34 |                  -0.45 |  0.66 |
|  1 | 291 |      0.38 |         0.09 |         0.05 |                  0.1  |                0.03 |         0.02 |                  -0.49 |    -0.17 |                 -0.25 |        -0.03 |                   0.21 | -0.32 |
|  2 |  33 |     -0.32 |        -1.39 |        -0.46 |                 -1.69 |               -1.01 |        -1.3  |                  -0.67 |    -0.3  |                  0.43 |         2.43 |                   0.99 | -1.38 |


## TCGA -> CPTAC replication
- CPTAC n = 110. ARI(TCGA-centroid assignment vs CPTAC de-novo k*=3) = **0.46** (1=identical structure, 0=chance).
- CPTAC pole check (amplitude-controlled): PT vs myeloid r=-0.51; PT vs VEGF-ligand r=+0.24.

## Verdict
**Continuum is the honest representation.** k=3 is UNSTABLE (PAC 0.25); TCGA->CPTAC replication ARI 0.46; mixed fraction 0.27. Report continuous axes as primary. The reproducible structure is the PT-high (VEGF-ligand/oxidative) vs PT-low (myeloid/EMT) POLE, not k discrete clusters — consistent with the CPTAC pole check above and the prognostic 2-axis model in pt_state_classifier.py.
