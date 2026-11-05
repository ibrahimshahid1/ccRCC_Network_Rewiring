# RNA purity and survival analysis

Primary PT target: frozen no-FBP1 differentiation score. Clinical grade is TCGA Fuhrman G1/G2 versus G3/G4. ABSOLUTE is the primary published DNA estimate; CPE is an expression-containing sensitivity. Missing purity is excluded, never substituted.

## How much PT variation is associated with published purity?
| purity                      |   n |   pearson |   spearman |   linear_r2 |   linear_r2_ci_lo |   linear_r2_ci_hi |   spline_r2 |   spline_r2_ci_lo |   spline_r2_ci_hi |   linear_cv_r2 |   spline_cv_r2 |   partial_r2 |   partial_n |
|:----------------------------|----:|----------:|-----------:|------------:|------------------:|------------------:|------------:|------------------:|------------------:|---------------:|---------------:|-------------:|------------:|
| purity_absolute             | 498 |   0.06583 |     0.1448 |    0.004333 |         1.826e-05 |           0.05816 |      0.1154 |           0.07372 |            0.2804 |      0.0004274 |        0.07136 |     0.005228 |         483 |
| purity_cpe                  | 532 |   0.1103  |     0.1554 |    0.01217  |         6.367e-05 |           0.06255 |      0.1385 |           0.08227 |            0.2944 |     -0.01086   |        0.1034  |     0.01105  |         517 |
| purity_absolute_strict_vial | 328 |   0.1581  |     0.2294 |    0.02499  |         7.838e-05 |           0.09283 |      0.1267 |           0.08411 |            0.3052 |      0.01108   |        0.08101 |     0.02539  |         316 |

Linear R2 intervals resample whole TSS sites. CV R2 uses five patient folds with training-fold spline knots. Partial R2 adds purity to age, Fuhrman grade and stage on identical complete cases. Negative CV R2 means worse squared error than the pooled outcome mean; these are associations, not causal fractions.

Full and no-FBP1 PT Pearson r = 0.996648; they remain distinct endpoints.

## Matched-cohort Cox models
| model                                         |   n |   events |   image_HR | image_HR_ci    |   lr_stat |      lr_p |   ph_p |   c_base |   c_full |   bootstrap_successes |   bootstrap_requested |   dC_oob_mean | dC_oob_ci         |
|:----------------------------------------------|----:|---------:|-----------:|:---------------|----------:|----------:|-------:|---------:|---------:|----------------------:|----------------------:|--------------:|:------------------|
| no-FBP1 PT + ABSOLUTE (primary RNA analysis)  | 483 |      164 |     0.6371 | (0.551, 0.736) |     33.57 | 6.868e-09 | 0.2037 |   0.7312 |   0.7514 |                   300 |                   300 |       0.0205  | (-0.0144, 0.0461) |
| no-FBP1 PT + CPE sensitivity                  | 517 |      171 |     0.6489 | (0.561, 0.751) |     30.52 | 3.31e-08  | 0.3735 |   0.7418 |   0.7585 |                   300 |                   300 |       0.01993 | (-0.0061, 0.0414) |
| no-FBP1 PT + strict-vial ABSOLUTE sensitivity | 316 |       84 |     0.6593 | (0.539, 0.806) |     14.81 | 0.0001187 | 0.6023 |   0.7434 |   0.7613 |                   300 |                   300 |       0.01727 | (-0.0225, 0.0506) |
| full PT + ABSOLUTE sensitivity                | 483 |      164 |     0.6354 | (0.549, 0.735) |     33.7  | 6.436e-09 | 0.1671 |   0.7312 |   0.7513 |                   300 |                   300 |       0.02062 | (-0.0142, 0.0465) |

Reduced/full models share exactly the same patients and events. All fits use unpenalized Cox. OOB delta C is descriptive and conditional on the RNA score.

## Proportional hazards diagnostics
{
  "no-FBP1 PT + ABSOLUTE (primary RNA analysis)": {
    "age": 0.7530802960439138,
    "grade_high": 0.32842846531153363,
    "image_pt": 0.20366653974757706,
    "purity_absolute": 0.040481041022581085,
    "sex_male": 0.8989796252718031,
    "stage_high": 0.0006733794879987293
  },
  "no-FBP1 PT + CPE sensitivity": {
    "age": 0.8337387650078107,
    "grade_high": 0.3886640823333506,
    "image_pt": 0.3735025756535687,
    "purity_cpe": 0.11544674990482984,
    "sex_male": 0.6957931208067502,
    "stage_high": 0.0006172170128028164
  },
  "no-FBP1 PT + strict-vial ABSOLUTE sensitivity": {
    "age": 0.23531193024435332,
    "grade_high": 0.33232168093693415,
    "image_pt": 0.6022692951104576,
    "purity_absolute_strict_vial": 0.3820923604111972,
    "sex_male": 0.6606482719067202,
    "stage_high": 0.12499964057057011
  },
  "full PT + ABSOLUTE sensitivity": {
    "age": 0.7623368777455075,
    "grade_high": 0.30464364340383104,
    "image_pt": 0.167119830778944,
    "purity_absolute": 0.042168768558159875,
    "sex_male": 0.8492245642568922,
    "stage_high": 0.0006836264716599585
  }
}

Stage-stratified sensitivities are reported separately in survival_full_report.md. A small purity association does not establish that PT is tumor-intrinsic or quantify benign kidney contamination. ABSOLUTE legacy calls that lack vial barcodes remain explicitly flagged; the strict-vial analysis excludes them. Exact-slide purity and validated donor-aware benign-PT deconvolution remain unavailable.
