# d19_module_coordination

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d19_d20_d16.py`
Seed: 20261105
Python: 3.12.14

Purpose: Module coordination per unit with all expressed module genes, cell-count matching and depth thinning. Patient is the unit. Descriptive.

## Input SHA-256

- `ccrcc_data/scrna/GSE159115/GSE159115_RAW.tar`: 4908b0e046fc2a06315da88348ee16e439cbb5e2eed574d3796e07c4fe2bc0e8
- `ccrcc_analysis/artifacts/scrna_panel.npz`: 2360f61d8543794284a700bc1e7891703d202947b6c930bef15e5f2b33c5510a

## Notes

SS_2017 and SS_2022 appear in both groups, so the exact test treats two pairs as independent. p floor 1/120.
