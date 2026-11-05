# H&E morphology study: results

## Embedding QC
- slide status counts: {'ok': 510}
- tiles per slide: median 1000, minimum 1000

## Permuted-label diagnostic (primary head)
| file                |   spearman |   ci_lo |    ci_hi |   n |
|:--------------------|-----------:|--------:|---------:|----:|
| oof_abmil_perm0.csv |    -0.1108 |  -0.214 | -0.02467 | 510 |
One permutation seed is a diagnostic; it does not estimate an empirical null distribution or a permutation p value.

Analysis status: retrospective continuation; not a signed or registered amendment.

## H1: RNA label recovery
| label               |   spearman |   ci_lo |   ci_hi |   n |     r2 |    mae |
|:--------------------|-----------:|--------:|--------:|----:|-------:|-------:|
| pt_identity_no_fbp1 |     0.4789 |  0.4103 |   0.539 | 510 | 0.2408 | 0.5142 |

Intervals resample whole TSS sites, conditional on the saved OOF predictions; they do not refit the imaging models.

H1 gate (lower 95% site-cluster CI > 0): PASS.

### Same-fold baselines
| baseline                              | status                                        |   spearman |     ci_lo |     ci_hi |   n |        r2 |      mae |   image_spearman_same_cases |   delta_rho_image_minus_baseline |   delta_rho_ci_lo |   delta_rho_ci_hi |
|:--------------------------------------|:----------------------------------------------|-----------:|----------:|----------:|----:|----------:|---------:|----------------------------:|---------------------------------:|------------------:|------------------:|
| grade (4-level)                       | complete cases; train-fold transforms         |    0.1036  |  -0.01031 |   0.192   | 502 |   0.03724 |   0.5731 |                      0.4817 |                           0.378  |            0.2715 |            0.4875 |
| stage (4-level)                       | complete cases; train-fold transforms         |    0.1765  |   0.07645 |   0.2449  | 508 |   0.01724 |   0.5881 |                      0.478  |                           0.3015 |            0.2158 |            0.4014 |
| site (TSS)                            | complete cases; train-fold transforms         |   -0.1491  |  -0.2421  |   0.03754 | 510 |  -0.01015 |   0.5946 |                      0.4789 |                           0.628  |            0.4293 |            0.7421 |
| purity (ABSOLUTE)                     | complete cases; train-fold transforms         |    0.04283 |  -0.08541 |   0.2054  | 479 |  -0.02215 |   0.5878 |                      0.4746 |                           0.4318 |            0.2546 |            0.554  |
| purity (ABSOLUTE spline sensitivity)  | complete cases; train-fold transforms         |    0.2457  |   0.1595  |   0.3325  | 479 |   0.08181 |   0.5519 |                      0.4746 |                           0.2289 |            0.1272 |            0.3299 |
| grade + stage + site + purity         | complete cases; train-fold transforms         |    0.277   |   0.1573  |   0.3465  | 469 |   0.06185 |   0.5497 |                      0.476  |                           0.199  |            0.1173 |            0.3012 |
| Aran H&E (sample-level sensitivity)   | complete cases; train-fold transforms         |    0.02679 |  -0.06494 |   0.1488  | 510 |  -0.01056 |   0.6013 |                      0.4789 |                           0.4521 |            0.3048 |            0.5622 |
| exact-slide purity                    | unavailable: exact-slide purity not validated |  nan       | nan       | nan       |   0 | nan       | nan      |                    nan      |                         nan      |          nan      |          nan      |
| grade + ABSOLUTE + exact-slide purity | unavailable: exact-slide purity not validated |  nan       | nan       | nan       |   0 | nan       | nan      |                    nan      |                         nan      |          nan      |          nan      |

### Mean-pool ridge comparator
| label               |   spearman |   ci_lo |   ci_hi |   n |     r2 |    mae |
|:--------------------|-----------:|--------:|--------:|----:|-------:|-------:|
| pt_identity_no_fbp1 |      0.457 |  0.3879 |  0.5209 | 510 | 0.2361 | 0.5251 |

## H2 primary status
The requested purity-controlled primary test requires purity of the exact diagnostic slide. Aran H&E estimates are sample-level sensitivities and cannot fill that field.

Primary H2 unavailable: exact-slide purity has not been measured.

### Exploratory H2: available purity covariates
| model                           |   n |   events |   image_HR | image_HR_ci    |   lr_stat |      lr_p |   ph_p |   c_base |   c_full |   bootstrap_successes |   bootstrap_requested |   dC_oob_mean | dC_oob_ci         |
|:--------------------------------|----:|---------:|-----------:|:---------------|----------:|----------:|-------:|---------:|---------:|----------------------:|----------------------:|--------------:|:------------------|
| ABSOLUTE                        | 464 |      160 |     0.6542 | (0.555, 0.772) |     23.9  | 1.015e-06 | 0.7062 |   0.7311 |   0.7511 |                   500 |                   500 |       0.01988 | (-0.0218, 0.0447) |
| CPE sensitivity                 | 494 |      165 |     0.669  | (0.568, 0.788) |     21.89 | 2.885e-06 | 0.3267 |   0.7393 |   0.7594 |                   500 |                   500 |       0.02027 | (-0.0166, 0.0454) |
| ABSOLUTE + Aran H&E sensitivity | 464 |      160 |     0.6539 | (0.554, 0.772) |     23.91 | 1.009e-06 | 0.7065 |   0.7308 |   0.7512 |                   500 |                   500 |       0.02045 | (-0.0221, 0.0464) |

Nested Cox fits use identical complete cases and one unpenalized estimator. OOB delta C resamples the Cox layer with fixed OOF image scores, not the complete MIL pipeline. These retrospective internal analyses do not establish external prognostic validation.

### PH sensitivities (descriptive)
| model                           | status                            |   n |   events |   HR_per_SD |    ci_lo |    ci_hi |        LR_p |
|:--------------------------------|:----------------------------------|----:|---------:|------------:|---------:|---------:|------------:|
| original-plan clinical baseline | converged                         | 495 |      165 |      0.6757 |   0.5747 |   0.7944 |   3.456e-06 |
| + ABSOLUTE purity               | converged                         | 464 |      160 |      0.6542 |   0.5546 |   0.7717 |   1.015e-06 |
| 4-level grade and stage         | unavailable: Cox did not converge | 496 |      165 |    nan      | nan      | nan      | nan         |
| stratified by site              | converged                         | 495 |      165 |      0.7096 |   0.5956 |   0.8454 |   0.0001734 |
| stratified by stage             | converged                         | 495 |      165 |      0.6815 |   0.5786 |   0.8026 |   6.504e-06 |
| stage-stratified + ABSOLUTE     | converged                         | 464 |      160 |      0.663  |   0.5611 |   0.7834 |   2.487e-06 |
| nonlinear ABSOLUTE              | converged                         | 464 |      160 |      0.6409 |   0.5396 |   0.7612 |   6.711e-07 |

### Schoenfeld diagnostics
{
  "ABSOLUTE": {
    "age": 0.8030741415110438,
    "grade_high": 0.3240128839489368,
    "image_pt": 0.7062085100054982,
    "purity_absolute": 0.03893340683110655,
    "sex_male": 0.3702224677021141,
    "stage_high": 0.0005774225306916239
  },
  "CPE sensitivity": {
    "age": 0.8248827379711333,
    "grade_high": 0.41342751670563094,
    "image_pt": 0.32667147948858827,
    "purity_cpe": 0.09154577365508282,
    "sex_male": 0.48699127955059807,
    "stage_high": 0.0008210060115533252
  },
  "ABSOLUTE + Aran H&E sensitivity": {
    "age": 0.7983958692578579,
    "grade_high": 0.32347017478550033,
    "image_pt": 0.7064973176874028,
    "purity_absolute": 0.03983413196075827,
    "purity_aran_he": 0.9129671568473284,
    "sex_male": 0.36561647763798677,
    "stage_high": 0.0005738511344380081
  }
}

## H3 (secondary)
| label                |   spearman |   ci_lo |   ci_hi |   n |      r2 |    mae |
|:---------------------|-----------:|--------:|--------:|----:|--------:|-------:|
| pt_identity_no_fbp1  |     0.4869 | 0.4158  |  0.5427 | 510 | 0.2527  | 0.5089 |
| myeloid_inflammation |     0.129  | 0.05289 |  0.2992 | 510 | 0.02749 | 0.4939 |
| emt                  |     0.4191 | 0.3591  |  0.5356 | 510 | 0.1679  | 0.5201 |
| fatty_acid_oxidation |     0.313  | 0.2326  |  0.4112 | 510 | 0.08267 | 0.5811 |
| hif_target           |     0.2706 | 0.1519  |  0.4116 | 510 | 0.2269  | 0.4819 |
| vegf_ligand_hypoxia  |     0.3436 | 0.2368  |  0.4787 | 510 | 0.2949  | 0.4643 |
| pair                                     |    rna_r |   img_r | sign_preserved   |   rna_ci_lo |   rna_ci_hi |   img_ci_lo |   img_ci_hi |   difference_ci_lo |   difference_ci_hi |   img_r_given_grade |
|:-----------------------------------------|---------:|--------:|:-----------------|------------:|------------:|------------:|------------:|-------------------:|-------------------:|--------------------:|
| pt_identity_no_fbp1~fatty_acid_oxidation |  0.7195  |  0.9163 | True             |      0.6757 |      0.7581 |     0.8624  |     0.942   |             0.1287 |            0.2514  |             0.9168  |
| pt_identity_no_fbp1~myeloid_inflammation | -0.1109  | -0.152  | True             |     -0.2473 |      0.1101 |    -0.3207  |    -0.06054 |            -0.3327 |            0.07778 |            -0.1602  |
| pt_identity_no_fbp1~emt                  | -0.00893 |  0.1397 | False            |     -0.1476 |      0.2352 |    -0.07321 |     0.2884  |            -0.238  |            0.3412  |             0.09871 |

Correlation of model outputs does not establish cell-localized coupling.
