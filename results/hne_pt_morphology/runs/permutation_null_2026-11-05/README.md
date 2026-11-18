# Ridge permuted-label null

Mean-pool ridge refitted with shuffled PT and purity labels on the frozen site-separated folds of
`xps_2026-11-04_v1`, using its cached mean embeddings. `ridge_null_distribution.csv` has one row per
seed and `summary.json` has the distribution and empirical p value.

The shuffle is across the whole cohort and does not preserve site structure. These runs were added
after the real-label results were seen, so this is a retrospective calibration. They calibrate ridge,
not ABMIL, which has one permuted seed.

The audit file in `xps_2026-11-04_v1` predates the hash field that the active `train_mil.py` requires
for cached means, so `patch_audit.py` added it to a temporary copy of the audit. The source run was not
changed. An unshuffled control fit reproduced the saved ridge predictions, as recorded in `summary.json`.
