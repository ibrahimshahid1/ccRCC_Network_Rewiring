# Büttner PT-similarity vs network-informed PT-identity module (TCGA KIRC)

n=529, events=173. Büttner score = genome-wide Spearman similarity to normal-adjacent nephron.
Correlation(PT-identity module, Büttner similarity) = +0.478.

## Nested Cox models
| model | term HR [95% CI] p | C-index | LR vs prev p |
|---|---|--:|--:|
| clinical+purity | grade_high: 1.79 p=0.0015 | 0.741 | - |
| +Büttner | buttner: 0.679 [0.592,0.779] p=3e-08 | 0.759 | 1.4e-07 |
| +PT-module | pt_identity: 0.644 [0.554,0.749] p=1e-08 | 0.759 | - |
| +Büttner+PT-module | buttner: 0.795 p=0.0073; pt_identity: 0.733 p=0.00097 | 0.764 | 0.0081 |

## Decisive incremental tests (bootstrap OOB C-index gain)
- PT-module ADDED over clinical+purity+Büttner: +0.0041 [-0.0206,+0.0176]  (400 resamples)
- Büttner ADDED over clinical+purity+PT-module: +0.0030 [-0.0154,+0.0152]  (400 resamples)

## PH (joint model): age 0.94, buttner 0.29, grade_high 0.40, pt_identity 0.67, purity_proxy 0.94, sex_male 0.62, stage_high 0.00

- Büttner univariate: HR 0.625 [0.555,0.704] p=7.7e-15, C=0.681 (replicates Büttner: more PT-like = better survival).
