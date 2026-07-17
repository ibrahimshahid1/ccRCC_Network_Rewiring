# Aim-4 survival ladder + PH diagnostics + network head-to-head (TCGA KIRC)

patients: 529   events: 173

## Model ladder (Cox; HR per SD for scores)
| model | key term(s) HR [95% CI] p | C-index | LR vs M2 p | PH min-p |
|---|---|--:|--:|--:|
| M1 age+sex | age: 1.031 [1.017,1.044] p=6.6e-06 | 0.599 | - | 0.820 |
| M2 +grade+stage+purity | grade_high: 1.794 [1.250,2.573] p=0.0015 | 0.741 | - | 0.001 |
| M3 +PT-identity | pt_identity: 0.644 [0.554,0.749] p=1e-08 | 0.759 | 2.8e-08 | 0.002 |
| M4 +HIF/glycolysis | hypoxia_glycolysis: 0.799 [0.679,0.940] p=0.0068 | 0.745 | 0.0078 | 0.000 |
| M5 +PT+HIF+FBP1 | pt_identity: 0.697 [0.538,0.902] p=0.0062; hypoxia_glycolysis: 0.957 [0.804,1.139] p=0.62; fbp1: 0.921 [0.714,1.188] p=0.53 | 0.759 | 6.9e-07 | 0.001 |
| M6 +PT-coordination(LIONESS) | pt_coord: 1.255 [1.087,1.447] p=0.0019 | 0.746 | 0.0041 | 0.001 |
| M7 +PT-mean+PT-coord | pt_identity: 0.597 [0.479,0.745] p=4.9e-06; pt_coord: 0.908 [0.741,1.111] p=0.35 | 0.760 | 1.3e-07 | 0.001 |

## Decisive incremental tests
- PT-identity over clinical+purity: bootstrap OOB C-index gain mean +0.0173 [-0.0119,+0.0441] (300 resamples)
- PT-coordination over clinical+purity+PT-mean: bootstrap OOB C-index gain mean -0.0003 [-0.0100,+0.0059] (300 resamples)
- PT-identity adjusted for clinical+purity+HIF/glycolysis+FBP1: HR 0.697 [0.538,0.902] p=0.0062  (does PT survive the known markers?)

## Proportional-hazards detail (M3: clinical+purity+PT-identity)
- age: PH p = 0.882
- grade_high: PH p = 0.431
- pt_identity: PH p = 0.297
- purity_proxy: PH p = 0.887
- sex_male: PH p = 0.607
- stage_high: PH p = 0.002  <-- PH violation

## PH-violation remedy: Cox stratified by stage (sensitivity)
- PT-identity (stratified by stage): HR 0.659 [0.567,0.767] p=5.9e-08  C=0.658  -> headline term stable under the PH remedy.
