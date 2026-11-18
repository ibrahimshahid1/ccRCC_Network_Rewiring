# Run 20261118-162202_stage5_d463f7a

- Version: Current main (HEAD) (`d463f7a690fe`, 2026-11-18)
- Suite: Stage 5: population controls (2026-11-06, report 14)
- Status: completed
- Started 2026-11-18T16:22:02, finished 2026-11-18T16:24:17
- Threads: as recorded; tolerance rtol 1e-09, atol 1e-12
- Python 3.12.14 on macOS-15.8-arm64-arm-64bit

## Reproducibility: reproduced

| Verdict | Files |
|---|---|
| identical | 46 |
| untouched | 7 |
| metadata | 8 |

| Output | Tracked files | Rewritten identically | Not rewritten |
|---|---:|---:|---:|
| `research_review/claims_registry.csv` | 1 | 1 | 0 |
| `results/remediation_2026-11-06/s5_population_controls/README.md` | 1 | 0 | 0 |
| `results/remediation_2026-11-06/s5_population_controls/output_sha256.csv` | 1 | 0 | 0 |
| `results/remediation_2026-11-06/s5_population_controls/s5a_reference` | 4 | 3 | 0 |
| `results/remediation_2026-11-06/s5_population_controls/s5b_cptac` | 6 | 5 | 0 |
| `results/remediation_2026-11-06/s5_population_controls/s5b_tcga` | 7 | 5 | 1 |
| `results/remediation_2026-11-06/s5_population_controls/s5c_comparator` | 13 | 6 | 6 |
| `results/remediation_2026-11-06/s5_population_controls/s5d_admixture` | 27 | 26 | 0 |
| `results/remediation_2026-11-06/s5_population_controls/tests` | 1 | 0 | 0 |

## Inputs

40 of 40 recorded inputs matched their SHA-256.

## Steps

| Step | Exit | Seconds | Log |
|---|---:|---:|---|
| s5a_reference | 0 | 22.5 | `logs/01_s5a_reference.log` |
| s5b_cptac | 0 | 6.7 | `logs/02_s5b_cptac.log` |
| s5b_tcga | 0 | 2.0 | `logs/03_s5b_tcga.log` |
| s5c_comparator | 0 | 4.4 | `logs/04_s5c_comparator.log` |
| s5d_admixture | 0 | 75.6 | `logs/05_s5d_admixture.log` |
| s5_mutation_checks | 0 | 20.0 | `logs/06_s5_mutation_checks.log` |
| s5_claims | 0 | 0.4 | `logs/07_s5_claims.log` |
| s5_write_readme | 0 | 0.6 | `logs/08_s5_write_readme.log` |
