# s4_adjudication

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s4a_meta_recompute.py; OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s4b_replay_immune.py; OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s4d_sensitivities.py; OMP_NUM_THREADS=1 .venv/bin/python -I ccrcc_analysis/remediation/s4c_gate_calibration.py --workers 4; .venv/bin/python -I ccrcc_analysis/remediation/s4e_verdict_qualified.py`
Seed: 20261105
Python: 3.12.14

Purpose: Adjudication of the independent check of stages 2 and 3. Post hoc throughout. Nothing here overwrites an earlier output; hypoxia/verdict_qualified.json is a new file.

## Input SHA-256

- `results/remediation_2026-11-05/s4_adjudication/SPEC_2026-11-05_S4.md`: 2a4d614257f6d5b93713efad8e5375a9460fa7d643e1e5a566f975bab9c3fd53
- `results/remediation_2026-11-05/hypoxia/verdict.json`: 3638df1aaeaeca8a5e70b61e4b769dfa006f26a4227695f4ddfbfec1ef3e89a9
- `results/remediation_2026-11-05/s2b_site_heterogeneity/meta_results.csv`: 60d95ded20f0f7fd22334e165d30a47d18013b5c1f7b3e5ec10bf29cb78e7524
- `results/remediation_2026-11-05/s2b_site_heterogeneity/site_hr_lp.csv`: 227ab95560392d932f5e5356fd37328bc066f823062fd1ddbe9731e1b1bb989b
- `results/remediation_2026-11-05/s2b_site_heterogeneity/site_hr_full_covariates.csv`: 91b8c18f30e3fb1bf9bb5dafccf7e92e82844539b03f1170090f634b7f409c9d
- `results/remediation_2026-11-05/s2a_third_cohort/survival_estimates.csv`: 867e99b83c93d569e3bd381cdf6954e8936fb66df5602f75978a2bc7fd0e87ab
- `results/remediation_2026-11-05/hypoxia/SPEC_2026-11-05_S3.md`: 4f318f0f25d9ecc56e9c0d2320ff0b70faac2d9ea6326eec99a88d2b1c72ee73
- `results/remediation_2026-11-05/hypoxia/gene_sets.json`: 9cb496fe0f97b91b10523e67b20fe2b35e84755ee36098a0f625eba25b7ce4a0
- `results/remediation_2026-11-05/hypoxia/a_axes/gate_scores.csv`: a34bfd0c67762194676731d7a912d9726d6dd72a4d6e1ea410364afa881da547
- `results/remediation_2026-11-05/hypoxia/g_survival/survival_scores.csv`: 0fd250b416ad1b3fab3933e55c8740e404652355854991477ee025b9b05b08b9

## Code SHA-256

- `ccrcc_analysis/remediation/s4a_meta_recompute.py`: 5deda87ed7c7a6746e558636766e7e7c756bd1864ab72979b84cad1538735c74
- `ccrcc_analysis/remediation/s4b_replay_immune.py`: ee5b7e1f83d82286f7fdc265aba7825b5d4b4e0fc3ba7dfaac75cec1a9d5a2e2
- `ccrcc_analysis/remediation/s4c_gate_calibration.py`: 6a024d02a3529d1be11eb71ba95512dd506f9b7f9bf755572da4ae99cac0b377
- `ccrcc_analysis/remediation/s4d_sensitivities.py`: 2c639f097422edb405e6652987df4e64cd68508e817cead6faddd7db7c372536
- `ccrcc_analysis/remediation/s4e_verdict_qualified.py`: 25e540923b85cedc7f243467879b6daa7814a8a82dc559a2fa495fc4b584489b
- `ccrcc_analysis/remediation/meta_re.py`: 5fabe1e0b15694ad48bbda2326cb68797f72c630b3355c91ea036b0ba4bf5140
- `ccrcc_analysis/remediation/common.py`: cf2e9b177b316ee23b9d223e393759389d16325374393de56cb49d7044431c3b

## Notes

RP_tolerance in p11_gate_calibration/curated_gate_rows.csv reads 0.05 because these rows ran before the reporting fix in s3_common.matched_pt; all 200 sets were found within 200 attempts at the specified 0.03.
