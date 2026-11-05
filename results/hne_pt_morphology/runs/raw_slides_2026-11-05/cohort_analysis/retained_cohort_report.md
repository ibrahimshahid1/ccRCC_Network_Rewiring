# Size-matched retained-slide cohort sensitivity

The inventory criterion `usable_raw` with values `true` identifies 197 of 510 selected cases across 15 original TSS sites.

For this pass, retained means expected-size equality only. Checksum status at the inventory read: `{'not_checked': 197}`. This definition must be interpreted using the inventory's integrity checks. Size-matched presence alone does not mean MD5 verification, successful image decoding, pathology QC, or measured tumor purity.

## Existing OOF PT recovery
| availability_group   | model   |   n |   n_site_clusters |   spearman |     r2 |    mae |   largest_site_fraction |   spearman_bootstrap_valid |   spearman_ci_lo |   spearman_ci_hi |   r2_bootstrap_valid |   r2_ci_lo |   r2_ci_hi |   mae_bootstrap_valid |   mae_ci_lo |   mae_ci_hi |
|:---------------------|:--------|----:|------------------:|-----------:|-------:|-------:|------------------------:|---------------------------:|-----------------:|-----------------:|---------------------:|-----------:|-----------:|----------------------:|------------:|------------:|
| all_selected         | abmil   | 510 |                18 |     0.4789 | 0.2408 | 0.5142 |                  0.2725 |                       1000 |           0.4103 |           0.539  |                 1000 |    0.1684  |     0.3017 |                  1000 |      0.454  |      0.5855 |
| all_selected         | ridge   | 510 |                18 |     0.457  | 0.2361 | 0.5251 |                  0.2725 |                       1000 |           0.3879 |           0.5209 |                 1000 |    0.1089  |     0.314  |                  1000 |      0.4682 |      0.604  |
| retained             | abmil   | 197 |                15 |     0.5127 | 0.2083 | 0.56   |                  0.2995 |                       1000 |           0.3693 |           0.5973 |                 1000 |    0.07854 |     0.2739 |                  1000 |      0.4837 |      0.6616 |
| retained             | ridge   | 197 |                15 |     0.5029 | 0.2556 | 0.559  |                  0.2995 |                       1000 |           0.3474 |           0.6111 |                 1000 |    0.06871 |     0.3495 |                  1000 |      0.4847 |      0.6533 |
| not_retained         | abmil   | 313 |                15 |     0.4545 | 0.2586 | 0.4853 |                  0.2556 |                       1000 |           0.3598 |           0.5589 |                 1000 |    0.1234  |     0.3727 |                  1000 |      0.4255 |      0.551  |
| not_retained         | ridge   | 313 |                15 |     0.4233 | 0.2078 | 0.5038 |                  0.2556 |                       1000 |           0.3436 |           0.516  |                 1000 |   -0.07019 |     0.3439 |                  1000 |      0.4393 |      0.5906 |

Whole original TSS sites are resampled with replacement. Intervals condition on the saved OOF scores; the imaging models were not refitted on these subsets. Subset differences are descriptive and cannot establish a causal effect of retaining a raw slide or constitute a new validation cohort.

## Availability composition
| variable   |   total_variation_distance |   largest_absolute_percentage_point_difference | largest_difference_level   |
|:-----------|---------------------------:|-----------------------------------------------:|:---------------------------|
| tss        |                    0.1535  |                                          4.676 | CJ                         |
| grade4     |                    0.06479 |                                          4.603 | G2                         |
| stage4     |                    0.01414 |                                          1.254 | Stage IV                   |
| sex_male   |                    0.08201 |                                          8.201 | 1.0                        |

| variable                |   standardized_mean_difference |   ks_distance |
|:------------------------|-------------------------------:|--------------:|
| rna_pt_identity_no_fbp1 |                       -0.176   |       0.0958  |
| age                     |                       -0.0687  |       0.07309 |
| purity_absolute         |                        0.03441 |       0.04111 |
| purity_cpe              |                        0.1046  |       0.06869 |
| expected_bytes          |                       -0.07272 |       0.0553  |

Categorical total-variation distance is half the sum of absolute differences in group proportions, including missing values as a category. Standardized mean differences divide retained-minus-other means by sqrt((variance_retained + variance_other)/2). KS distances are descriptive distribution comparisons; no hypothesis-test p values or causal interpretations are attached.

Detailed original-site, grade, stage, age, PT, purity and missingness distributions are saved as CSVs. The frozen review pilot remains unchanged; an availability subset should not silently replace the full-cohort analysis or be treated as representative based on these summaries alone.

![Retained cohort overview](retained_cohort_overview.png)
