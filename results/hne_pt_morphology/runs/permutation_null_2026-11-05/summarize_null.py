"""Summarize the ridge permuted-label seeds and save them to a new dated run folder."""
import glob
import json
import os
import re
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REPO = Path("/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring")
RUNS = REPO / "results/hne_pt_morphology/runs"
ORIG = RUNS / "xps_2026-11-04_v1"
SCRATCH = Path(os.environ["VERIFY_DIR"])
R = SCRATCH / "null_run"
OUT = RUNS / "permutation_null_2026-11-05"
LABEL = "pt_identity_no_fbp1"
IMG, RNA = f"img_{LABEL}", f"rna_{LABEL}"


def rho(frame):
    return float(spearmanr(frame[RNA], frame[IMG])[0])


saved =pd.read_csv(ORIG / "oof_ridge.csv", index_col=0)
control = pd.read_csv(R / "oof_ridge.csv", index_col=0)
abmil = pd.read_csv(ORIG / "oof_abmil.csv", index_col=0)
abmil_perm = pd.read_csv(ORIG / "oof_abmil_perm0.csv", index_col=0)
orig_meta = json.load(open(ORIG / "oof_ridge.json"))

rows, cv_hashes, cov_hashes = [], set(), set()
true_labels = np.sort(saved[RNA].to_numpy())
labels_are_shuffles, labels_differ = True, 0
for path in sorted(glob.glob(str(R / "oof_ridge_perm*.csv"))):
    seed = int(re.search(r"perm(\d+)\.csv$", path).group(1))
    frame = pd.read_csv(path, index_col=0)
    meta = json.load(open(path[:-4] + ".json"))
    cv_hashes.add(meta["cv_sha256"])
    cov_hashes.add(meta["covariates_sha256"])
    labels_are_shuffles &= bool(np.allclose(np.sort(frame[RNA].to_numpy()), true_labels))
    labels_differ += int(not np.allclose(frame[RNA].to_numpy(), saved[RNA].to_numpy()))
    rows.append(dict(seed=seed, spearman=rho(frame), n=len(frame)))
null = pd.DataFrame(rows).sort_values("seed").reset_index(drop=True)

observed_ridge, observed_abmil = rho(saved), rho(abmil)
values = null.spearman.to_numpy()
exceed_ridge = int((values >= observed_ridge).sum())
exceed_abmil = int((values >= observed_abmil).sum())
abmil_perm_rho = rho(abmil_perm)

summary = dict(
    created_by_script="summarize_null.py",
    source_run="xps_2026-11-04_v1",
    model="ridge on mean-pooled embeddings",
    permutation="whole-cohort patient shuffle of the PT and purity labels, rows kept together; site structure not preserved",
    n_seeds=len(null),
    seeds_expected=500,
    all_labels_are_shuffles_of_the_frozen_labels=labels_are_shuffles,
    seeds_differing_from_true_label_order=labels_differ,
    cv_sha256_values=sorted(cv_hashes),
    cv_sha256_matches_source_run=cv_hashes == {orig_meta["cv_sha256"]},
    covariates_sha256_matches_source_run=cov_hashes == {orig_meta["covariates_sha256"]},
    unshuffled_control_max_abs_difference_from_saved_ridge=float((saved[IMG] - control[IMG]).abs().max()),
    null_mean=float(values.mean()),
    null_sd=float(values.std(ddof=1)),
    null_min=float(values.min()),
    null_p2_5=float(np.percentile(values, 2.5)),
    null_median=float(np.median(values)),
    null_p97_5=float(np.percentile(values, 97.5)),
    null_max=float(values.max()),
    observed_ridge_spearman=observed_ridge,
    seeds_at_or_above_observed_ridge=exceed_ridge,
    empirical_p_ridge=(1 + exceed_ridge) / (len(null) + 1),
    observed_abmil_spearman_for_reference=observed_abmil,
    abmil_single_permuted_seed_spearman=abmil_perm_rho,
    abmil_single_seed_percentile_in_ridge_null=float((values <= abmil_perm_rho).mean() * 100),
    note="The ridge null calibrates the ridge model. ABMIL has one permuted seed, so no ABMIL permutation p value exists.",
)

OUT.mkdir(parents=True, exist_ok=True)
null.to_csv(OUT / "ridge_null_distribution.csv", index=False)
(OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
for name in ("ridge_null.py", "patch_audit.py", "summarize_null.py"):
    shutil.copy(SCRATCH / name, OUT / name)
(OUT / "README.md").write_text(
    "# Ridge permuted-label null\n\n"
    "Mean-pool ridge refitted with shuffled PT and purity labels on the frozen site-separated folds of\n"
    "`xps_2026-11-04_v1`, using its cached mean embeddings. `ridge_null_distribution.csv` has one row per\n"
    "seed and `summary.json` has the distribution and empirical p value.\n\n"
    "The shuffle is across the whole cohort and does not preserve site structure. These runs were added\n"
    "after the real-label results were seen, so this is a retrospective calibration. They calibrate ridge,\n"
    "not ABMIL, which has one permuted seed.\n\n"
    "The audit file in `xps_2026-11-04_v1` predates the hash field that the active `train_mil.py` requires\n"
    "for cached means, so `patch_audit.py` added it to a temporary copy of the audit. The source run was not\n"
    "changed. An unshuffled control fit reproduced the saved ridge predictions, as recorded in `summary.json`.\n"
)
print(json.dumps(summary, indent=2))
print("wrote", OUT, sorted(p.name for p in OUT.iterdir()))
