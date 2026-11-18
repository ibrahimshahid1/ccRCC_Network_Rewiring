# e_pseudohypoxia

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3d_pseudohypoxia.py`
Seed: 20261105
Python: 3.12.14

Purpose: Parts E and F of SPEC_2026-11-05_S3.md. Exploratory. None of these measures tissue oxygen.

## Input SHA-256

- `results/remediation_2026-11-05/hypoxia/SPEC_2026-11-05_S3.md`: 4f318f0f25d9ecc56e9c0d2320ff0b70faac2d9ea6326eec99a88d2b1c72ee73
- `results/remediation_2026-11-05/hypoxia/gene_sets.json`: 9cb496fe0f97b91b10523e67b20fe2b35e84755ee36098a0f625eba25b7ce4a0
- `ccrcc_data/tcga_kirc/TCGA-KIRC.somaticmutation_wxs.tsv.gz`: 1601b654c216baeadbd92288d934306146702ded3062e50445c0f862787ae5e2
- `data/external/taylor2018_aneuploidy_2026-11-05/PANCAN_ArmCallsAndAneuploidyScore_092817.txt`: c8a7f3dd059a5dc3b66b85ba53c0a6d0cd6c20be71e72b843b0eff7318e8a23c
- `data/external/xena_kirc_gistic_2026-11-05/TCGA.KIRC.Gistic2_all_thresholded.by_genes.gz`: a46c024d9d63d9cdb32b4a9e310746f83eb0a5a369e1e5b63ca2212401e6be45
- `data/external/cbioportal_hypoxia_2026-11-05/cptac_mutations.json`: 96a9600def876c5aabec589541ad61fe5e550415ae891321b2e5eee406c3dab9
- `data/external/cbioportal_hypoxia_2026-11-05/cptac_cna.json`: 3918842c1390cbbb5935f9562d4adcfc0adea8e369c7f9fd61d2461d0e93953b
- `data/external/cbioportal_hypoxia_2026-11-05/utokyo_mutations.json`: 351b097740588485cd566e8e63ed6870f5da6d3e37badc3b20986ad1463e599e
- `results/remediation_2026-11-05/d02b_slide_records/patient_slide_table.csv`: 53ae31f7f49dc9292727ca9ce9446cf5fa9c638198f1414671a199d365687e1c
- `ccrcc_data/cptac_ccrcc/proteomics.csv`: 4c28d674c072126bdfe86ee76aa66adadd080ad0b07bd470655d54b25c2f4e55
- `ccrcc_data/cptac_ccrcc/clinical.csv`: 461396070aba05f6996e376510e5148103ef142a3a1fb37f4cc0b45c99819b8f

## Notes

CPTAC patient mutation calls: any primary tumor sample. Copy number: median across a patient's primary tumor samples, loss if below 0. Crude necrosis correlations are not computed.
