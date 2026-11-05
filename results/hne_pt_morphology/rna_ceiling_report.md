# RNA ceiling for H2 (no image data)

- pt_identity_no_fbp1: HR per SD 0.655 (0.565, 0.759), LR p=7.67e-08, PH p=0.253, n=495, events=165
- C-index 0.739 to 0.756
- label vs ABSOLUTE purity: Spearman 0.143 [0.050, 0.237], Pearson R2 0.0038, n=479

| model                              |   n |   events |   HR_per_SD |   ci_lo |   ci_hi |   LR_p |
|:-----------------------------------|----:|---------:|------------:|--------:|--------:|-------:|
| registered: age, sex, grade, stage | 495 |      165 |      0.6552 |  0.5653 |  0.7594 |      0 |
| + ABSOLUTE purity                  | 464 |      160 |      0.6373 |  0.5503 |  0.7379 |      0 |
| 4-level grade and stage            | 496 |      165 |      0.6665 |  0.5722 |  0.7763 |      0 |
| stratified by site                 | 495 |      165 |      0.6656 |  0.5701 |  0.777  |      0 |
| stratified by stage                | 495 |      165 |      0.6695 |  0.5776 |  0.7759 |      0 |
