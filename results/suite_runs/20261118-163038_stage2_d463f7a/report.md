# Run 20261118-163038_stage2_d463f7a

- Version: Current main (HEAD) (`d463f7a690fe`, 2026-11-18)
- Suite: Stage 2: third cohort, sites, module axes, flags (2026-11-05, report 10)
- Status: completed
- Started 2026-11-18T16:30:38, finished 2026-11-18T16:35:41
- Threads: as recorded; tolerance rtol 1e-09, atol 1e-12
- Python 3.12.14 on macOS-15.8-arm64-arm-64bit

## Reproducibility: not reproduced

| Verdict | Files |
|---|---|
| identical | 46 |
| untouched | 30 |
| metadata | 8 |
| differs | 2 |

| Output | Tracked files | Rewritten identically | Not rewritten |
|---|---:|---:|---:|
| `research_review/claims_registry.csv` | 1 | 0 | 0 |
| `results/remediation_2026-11-05/s2_tests` | 2 | 0 | 0 |
| `results/remediation_2026-11-05/s2_triage` | 3 | 2 | 0 |
| `results/remediation_2026-11-05/s2a_third_cohort` | 23 | 19 | 3 |
| `results/remediation_2026-11-05/s2b_site_heterogeneity` | 10 | 7 | 2 |
| `results/remediation_2026-11-05/s2c_module_axes` | 6 | 4 | 1 |
| `results/remediation_2026-11-05/s2d_flag_swap` | 5 | 3 | 1 |
| `results/remediation_2026-11-05/s2e_extra` | 10 | 8 | 1 |
| `results/remediation_2026-11-05/s2f_slide_texture` | 26 | 3 | 22 |

## Files that changed

- **differs** `research_review/claims_registry.csv`: 13690 rows before, 13368 now
- **differs** `results/remediation_2026-11-05/s2f_slide_texture/README.md`: -- `results/remediation_2026-11-05/s2f_slide_texture/AMENDMENT_2026-11-05_S2F_volume_lost.md`: 646b8 | +- `results/remediation_2026-11-05/s2f_slide_texture/AMENDMENT_2026-11-05_S2F_volume_lost.md`: 4e0d9 | + | +## Code SHA-256

## Inputs

40 of 41 recorded inputs matched their SHA-256.
- mismatch: `results/remediation_2026-11-05/s2f_slide_texture/AMENDMENT_2026-11-05_S2F_volume_lost.md` (recorded in `results/remediation_2026-11-05/s2f_slide_texture/README.md`)

## Steps

| Step | Exit | Seconds | Log |
|---|---:|---:|---|
| s2_triage | 0 | 0.9 | `logs/01_s2_triage.log` |
| s2a_third_cohort | 0 | 33.0 | `logs/02_s2a_third_cohort.log` |
| s2a_r_crosscheck | 0 | 0.5 | `logs/03_s2a_r_crosscheck.log` |
| s2b_site_heterogeneity | 0 | 4.2 | `logs/04_s2b_site_heterogeneity.log` |
| s2b_post_hoc | 0 | 0.6 | `logs/05_s2b_post_hoc.log` |
| s2c_module_axes | 0 | 27.4 | `logs/06_s2c_module_axes.log` |
| s2d_flag_swap | 0 | 175.3 | `logs/07_s2d_flag_swap.log` |
| s2e_extra | 0 | 40.3 | `logs/08_s2e_extra.log` |
| s2f_analysis | 0 | 4.5 | `logs/09_s2f_analysis.log` |
| s2_mutation_checks | 0 | 12.4 | `logs/10_s2_mutation_checks.log` |
| build_claims | 0 | 1.4 | `logs/11_build_claims.log` |
