# p11_gate_calibration

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=1 .venv/bin/python -I ccrcc_analysis/remediation/s4c_gate_calibration.py --workers 4`
Seed: 20261105
Python: 3.12.14

Purpose: Part P11 of SPEC_2026-11-05_S4.md: what the separability gate can reject. Post hoc.

## Input SHA-256

- `results/remediation_2026-11-05/s4_adjudication/SPEC_2026-11-05_S4.md`: 2a4d614257f6d5b93713efad8e5375a9460fa7d643e1e5a566f975bab9c3fd53
- `results/remediation_2026-11-05/hypoxia/SPEC_2026-11-05_S3.md`: 4f318f0f25d9ecc56e9c0d2320ff0b70faac2d9ea6326eec99a88d2b1c72ee73
- `results/remediation_2026-11-05/hypoxia/gene_sets.json`: 9cb496fe0f97b91b10523e67b20fe2b35e84755ee36098a0f625eba25b7ce4a0
- `data/external/enrichr_hallmark_2026-11-05/MSigDB_Hallmark_2020.txt`: 4275592957a1587652092bb398cf77216fde5b8daa2aedaa0e016f7d10bbdb81
- `results/remediation_2026-11-05/hypoxia/c_immune/sets_TCGA_hallmark_hypoxia_RP.npz`: 969f7270491e10547888c6bbd911a76df8c55d553ecd29b875cad31c9b3da663
- `results/remediation_2026-11-05/hypoxia/c_immune/sets_CPTAC_hallmark_hypoxia_RP.npz`: 26f5d9eb00a29c23cb8b89500f0deb9423ad29e83ba485e29668b6d6280ed44c

## Code SHA-256

- `ccrcc_analysis/remediation/s4c_gate_calibration.py`: 6a024d02a3529d1be11eb71ba95512dd506f9b7f9bf755572da4ae99cac0b377

## Notes

R-P sets in part (a) come from the same pool as the specification, which excludes declared scores and outcome genes but not the genes of the curated set under test.
