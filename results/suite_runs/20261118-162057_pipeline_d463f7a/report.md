# Run 20261118-162057_pipeline_d463f7a

- Version: Current main (HEAD) (`d463f7a690fe`, 2026-11-18)
- Suite: Original analysis pipeline (run_all.py)
- Status: completed
- Started 2026-11-18T16:20:57, finished 2026-11-18T16:21:19
- Threads: as recorded; tolerance rtol 1e-09, atol 1e-12
- Python 3.12.14 on macOS-15.8-arm64-arm-64bit

## Reproducibility: not reproduced

| Verdict | Files |
|---|---|
| untouched | 47 |
| differs | 4 |

| Output | Tracked files | Rewritten identically | Not rewritten |
|---|---:|---:|---:|
| `ccrcc_analysis/artifacts` | 49 | 0 | 45 |
| `methodology_benchmark/results` | 2 | 0 | 2 |

## Files that changed

- **differs** `ccrcc_analysis/artifacts/cptac_external_report.md`: -- univariate: HR 0.633 [0.391,1.024] p=0.0625  C=0.667  (n=105, events=21) | -- +age/sex/grade/stage: HR 0.586 [0.347,0.990] p=0.0457  C=0.794  (n=104, events=21, PH p=0.079) | +- univariate: HR 0.740 [0.525,1.045] p=0.0871  C=0.669  (n=105, events=21) | +- +age/sex/grade/stage: HR 0.732 [0.496,1.080] p=0.116  C=0.775  (n=104, events=21, PH p=0.249)
- **differs** `ccrcc_analysis/artifacts/cptac_external_table.csv`: row 1 pt_rna: 0.3710086911339843 -> 0.5238118709556852; row 1 pt_rna_no_fbp1: 0.46516054778129307 -> 0.5987441370217569; row 1 hifgly_rna: -0.03597799321804661 -> -0.4136535879462081; row 2 pt_rna: 0.9004736074710022 -> 0.8715413850740366; row 2 pt_rna_no_fbp1: 0.9509702676843375 -> 0.8603356402186361; max abs 0.378
- **differs** `ccrcc_analysis/artifacts/module_axes.csv`: header changed: ['axis', 'r_unadj', 'p_unadj', 'r_adj', 'p_adj', 'r_adj_amplitude'] -> ['axis', 'r_unadj', 'p_unadj', 'r_adj', 'p_adj', 'r_adj_amplitude']
- **differs** `ccrcc_analysis/artifacts/module_axes_report.md`: -| axis | r (unadj) | q (unadj) | r (adj: infiltration+grade+stage+age+sex) | q (adj) | r (adj + met | -|---|--:|--:|--:|--:|--:| | -| hif_target | +0.478 | 1.0e-29 | +0.473 | 1.8e-29 | +0.162 | | -| glycolysis | +0.427 | 7.8e-24 | +0.412 | 3.2e-22 | -0.049 |

## Inputs

These outputs record no input hashes.

## Steps

| Step | Exit | Seconds | Log |
|---|---:|---:|---|
| run_all | 0 | 20.7 | `logs/01_run_all.log` |
