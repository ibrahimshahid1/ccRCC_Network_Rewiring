# Matched-cohort artifact sensitivity

69 native-grid-compatible cases across 14 original TSS sites met the predefined eligibility rule: at least 300 original tiles with at least 90% GrandQC class1 tissue area. Class0 was excluded as unknown/unprocessed, not relabeled clean.

Upstream execution scope: `offline_cached_OpenSlide_geometry_only`. Only cases with completed cache/audit records are included; unprocessed or unavailable native geometry was not imputed and these cases are not the entire mounted-slide cohort.

Geometry validation establishes compatibility with native dimensions, MPP and the official source grid. The released mask-generation commit is unknown, so this does not independently prove exact pixel registration. One-mask-pixel erosion guards small rounding errors, not segmentation error.

Among these cases, 59625 of 69000 original tile vectors were retained. The frozen no-FBP1 RNA PT endpoint was unchanged.

| condition            | metric   |   estimate |    ci_lo |   ci_hi |   bootstrap_valid |   n |   n_sites |
|:---------------------|:---------|-----------:|---------:|--------:|------------------:|----:|----------:|
| original             | spearman |   0.3543   |  0.0352  | 0.4939  |              1000 |  69 |        14 |
| original             | r2       |   0.1488   | -0.4689  | 0.3253  |              1000 |  69 |        14 |
| original             | mae      |   0.7185   |  0.6147  | 0.8629  |              1000 |  69 |        14 |
| clean                | spearman |   0.3655   |  0.07099 | 0.4964  |              1000 |  69 |        14 |
| clean                | r2       |   0.1469   | -0.4739  | 0.3353  |              1000 |  69 |        14 |
| clean                | mae      |   0.7168   |  0.612   | 0.8565  |              1000 |  69 |        14 |
| clean_minus_original | spearman |   0.01114  | -0.0202  | 0.0745  |              1000 |  69 |        14 |
| clean_minus_original | r2       |  -0.001972 | -0.04589 | 0.03346 |              1000 |  69 |        14 |
| clean_minus_original | mae      |  -0.001727 | -0.01364 | 0.01116 |              1000 |  69 |        14 |

Both original and clean pooled features were refitted on exactly the same selected patients. The original 25 outer site-fold identities were restricted to that cohort, and each training fold used the unchanged three-site-group inner CV, training-only StandardScaler, LSQR Ridge and alpha grid. Empty restricted test folds, if any, are explicitly recorded and not replaced by new splits.

Differences are clean minus original. Positive differences in Spearman/R² favor the clean condition; negative MAE differences favor it. Site-cluster intervals are paired and conditional on the newly saved OOF predictions; the complete models were not refitted within the bootstrap.

This is a new retrospective artifact sensitivity on a retained, selected subset. Its absolute correlation cannot be compared directly with the original full-510-patient model as evidence of improvement. Artifact filtering is not a measurement of tumor purity, benign PT fraction, or external validation. Eligibility/geometry/mask provenance and exact cohort counts are saved with this run.

Filtering also changes the number of averaged tile vectors. This paired analysis therefore describes the combined filtering/retention change and does not isolate a causal effect of artifact removal from tile-count or other selection effects.
