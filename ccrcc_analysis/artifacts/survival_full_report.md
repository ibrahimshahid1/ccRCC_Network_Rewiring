# Aim-4 survival ladder + PH diagnostics + network head-to-head (TCGA KIRC)

patients: 529   events: 173

## Model ladder (Cox; HR per SD for scores)
Scores are scaled per SD within each model's complete-case cohort; LR comparisons refit the reduced model on those exact cases.
| model | n | events | key term(s) HR [95% CI] p | C-index | matched LR vs M2 p | PH min-p |
|---|--:|--:|---|--:|--:|--:|
| M1 age+sex | 529 | 173 | age: 1.031 [1.017,1.044] p=6.6e-06 | 0.599 | - | 0.820 |
| M2 +grade+stage+ABSOLUTE | 483 | 164 | grade_high: 1.661 [1.155,2.388] p=0.0062 | 0.731 | - | 0.000 |
| M3 +PT without FBP1 (primary) | 483 | 164 | pt_no_fbp1: 0.637 [0.551,0.736] p=1.1e-09 | 0.751 | 6.9e-09 | 0.001 |
| M3b +full PT (sensitivity) | 483 | 164 | pt_identity: 0.635 [0.549,0.735] p=1.2e-09 | 0.751 | 6.4e-09 | 0.001 |
| M4 +HIF/glycolysis | 483 | 164 | hypoxia_glycolysis: 0.808 [0.692,0.942] p=0.0065 | 0.733 | 0.0083 | 0.000 |
| M5 +PT+HIF+FBP1 | 483 | 164 | pt_identity: 0.637 [0.492,0.825] p=0.00062; hypoxia_glycolysis: 0.972 [0.825,1.146] p=0.74; fbp1: 1.011 [0.776,1.317] p=0.93 | 0.751 | 2.2e-07 | 0.001 |
| M6 +PT-coordination(LIONESS) | 483 | 164 | pt_coord: 1.229 [1.072,1.409] p=0.0031 | 0.735 | 0.0065 | 0.000 |
| M7 +PT-mean+PT-coord | 483 | 164 | pt_identity: 0.564 [0.450,0.706] p=6.4e-07; pt_coord: 0.870 [0.718,1.055] p=0.16 | 0.754 | 1.7e-08 | 0.000 |

## Decisive incremental tests
- No-FBP1 PT (primary) over clinical+ABSOLUTE: bootstrap OOB C-index gain mean +0.0205 [-0.0144,+0.0461] (300 resamples)
- PT-coordination over clinical+ABSOLUTE+PT-mean: bootstrap OOB C-index gain mean +0.0001 [-0.0133,+0.0079] (300 resamples)
- PT-identity adjusted for clinical+ABSOLUTE+HIF/glycolysis+FBP1: HR 0.637 [0.492,0.825] p=0.00062  (does PT survive the known markers?)

## Proportional-hazards detail (primary no-FBP1 PT)
- age: PH p = 0.753
- grade_high: PH p = 0.328
- pt_no_fbp1: PH p = 0.204
- purity_absolute: PH p = 0.040  <-- PH violation
- sex_male: PH p = 0.899
- stage_high: PH p = 0.001  <-- PH violation

## PH-violation remedy: Cox stratified by stage (sensitivity)
- No-FBP1 PT (stratified by stage): HR 0.655 [0.566,0.757] p=1e-08  C=0.661  (stage-stratified sensitivity).
