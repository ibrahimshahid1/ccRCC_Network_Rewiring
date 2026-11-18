# s5_population_controls

Date: 2026-11-06
Commit read from .git: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `see Commands below`
Seed: 20261105
Python: 3.12.14
Specification SHA-256: 36da64004e1409d9f34ce9ef6a92217d0ace08c67c2dad8c98711d9e25402c6f

Purpose: Stage 5: direct expression-matched reference for FAO and myeloid inflammation (S5-A), estimates on source-labeled ccRCC (S5-B), comparator with PT-dominant genes removed (S5-C), admixture rule elements on subsets (S5-D).

## Input SHA-256

- `ccrcc_data/cptac_ccrcc/clinical.csv`: 461396070aba05f6996e376510e5148103ef142a3a1fb37f4cc0b45c99819b8f
- `ccrcc_data/cptac_ccrcc/transcriptomics.csv`: aa4ddbb08a40ef695027be2c75bd4af33566faabfd62c055f5abfa97d2365370
- `ccrcc_data/cptac_ccrcc/proteomics.csv`: 4c28d674c072126bdfe86ee76aa66adadd080ad0b07bd470655d54b25c2f4e55
- `ccrcc_data/tcga_kirc/TCGA-KIRC.star_tpm.tsv.gz`: 70ab9bb0faa27cc76003626546c2f87658606a240781f591552d88176de3c3b9
- `ccrcc_analysis/artifacts/survival_full_table.csv`: a31106d49cfc6c3ecbb8799ea8c24cbd8578c95d6edb150f6a62a831d7e186f2
- `ccrcc_analysis/artifacts/samples.csv`: 71df92896995971efe900a8389060291f638b57691ecad5e1e60adbf6cfdaa90
- `results/hne_pt_morphology/runs/xps_2026-11-04_v1/oof_abmil.csv`: 0e16abae653676bd72f34507284b693057e576015c9ca8ab9e8d86b7f85fcbe4
- `results/hne_pt_morphology/pt_morphology_labels.csv`: c4d705b7295fa1704f6fcdea12a7b2ee3debc0d5fe433dff200c034dd3f4bc15
- `results/remediation_2026-11-05/_cache/tcga_log2tpm.npz`: 305bf508a6fb10a897a20a8e92adede8e66c1054fe87726572623ac74a32f310
- `results/remediation_2026-11-05/_cache/cptac_rna.npz`: e7cb7688dc0e51121bb331dbc4c3c8fe7c9635e1bd8acbe68de46d2371ea7c75
- `results/remediation_2026-11-05/d02a_nephron_index/tumor_table_TCGA.csv`: 86814429672c3444595b6bb6ea351f0ff1c5ecddcc97e23a98bffc09341157d6
- `results/remediation_2026-11-05/d02a_nephron_index/tumor_table_CPTAC.csv`: c490a7e8373c7353a789a12a926ce39834a3138004bcfbc2076ce6596922cc47
- `results/remediation_2026-11-05/d02a_nephron_index/frozen_nephron_genes.json`: 3bd106cae29be42b9e1af2fb60429c378dfe924e24e02569e2abfa69a4a9aa3d
- `results/remediation_2026-11-05/d02a_nephron_index/d02a_conditional_results.csv`: 14b980091b76496831dd8274d4023b437718b54804d3d14b333f1b4832a9b38c
- `results/remediation_2026-11-05/d02a_nephron_index/index_gates.csv`: 1db8136556704b948f6a0f22488c202882de86a19f513f872892486bf3ad4f80
- `results/remediation_2026-11-05/d02_verdict/decision_table_prespecified.csv`: 2082dfb87a0994f6f8daf94997ddd3f30a832d070ce5db525dd3cad1d9fd3c2d
- `results/remediation_2026-11-05/d02_verdict/verdict.json`: 5bf55af328d0f5baa2e1c86253db69301c1fcfb240eaa12e66d522e46724b770
- `results/remediation_2026-11-05/d02_scrna_tables/pseudobulk_cp10k.npz`: 399d44dafff240b3f74e569558adc823deeaf330300a65f4a057ce52da33a3aa
- `results/remediation_2026-11-05/d02_scrna_tables/pseudobulk_meta.csv`: c06dd5094dd2a8bdb77116e9d7ee40a962959aa91a30d67ba025b1c0282c7aa8
- `results/remediation_2026-11-05/d14_pt_definitions/raw_enrichr/PanglaoDB_Augmented_2021.txt`: aa104e6a0c2b826fc93d8478ab8af7625dcbd5f10f87bed28a9c0a1f992632fe
- `results/remediation_2026-11-05/hypoxia/gene_sets.json`: 9cb496fe0f97b91b10523e67b20fe2b35e84755ee36098a0f625eba25b7ce4a0
- `results/remediation_2026-11-05/hypoxia/SPEC_2026-11-05_S3.md`: 4f318f0f25d9ecc56e9c0d2320ff0b70faac2d9ea6326eec99a88d2b1c72ee73
- `results/remediation_2026-11-05/hypoxia/a_axes/calibration_pt_with_scores.csv`: 01962bcf142c365318d1d16981e202829ca0ea47d2555230fbb05d3eb515848d
- `results/remediation_2026-11-05/s2a_third_cohort/survival_estimates.csv`: 867e99b83c93d569e3bd381cdf6954e8936fb66df5602f75978a2bc7fd0e87ab
- `results/remediation_2026-11-05/s2a_third_cohort/joint_pt_distal.csv`: c1d39b312bcf56fab88a14301dd6ea85b2203c65249a63f37e57d409c9880d6e
- `results/remediation_2026-11-05/s2a_third_cohort/random_set_hr.npy`: 808a0534d88662c1e852c0babe3d1c5a4ec874585937f92c13d5a574690b20fd
- `results/remediation_2026-11-05/s2a_third_cohort/emtab1980_patient_table.csv`: 7784013df5ea6845c0d9450ed93caaa0c342bcdfddad51f57b4ee6a77b1e98e3
- `results/remediation_2026-11-05/s2c_module_axes/axes_labels.csv`: a46a21493a80c0e696a8d4b5534c83547e5f07a8e0f36481473a59f1ba10bd7c
- `results/remediation_2026-11-05/s2c_module_axes/axes_intervals.csv`: 37632ffc5e7b07afce09c1c3d6f68bf1a3d7cbd87bda7291f083e507c88279f9
- `results/remediation_2026-11-05/s2c_module_axes/random_reference.csv`: 5ad8a0876a3602ebc6e8e669bd43d40a78c9d5e451eb09636602be85f8cf7b7b
- `results/remediation_2026-11-05/s2d_flag_swap/sensitivity_results.csv`: 062a3cb55160bd132e083694bc65666926dac9d3215087874cf64d863983ce17
- `results/remediation_2026-11-05/d07_cptac/cptac_survival_estimates.csv`: 69c80b3550d03c95f147d5a5fd6ee74bc480fe23f2a9d3d0dd9ee9bb1837e21c
- `results/remediation_2026-11-05/d07_cptac/phenotype_sensitivity.csv`: 119a4986ea46dba9882166cf20f035e076a81000941e3ad42b24c45644940c88
- `data/external/emtab1980_2026-11-05/ccRCC_exp_log_quantile_normalized.txt`: fc55279b2f8210e42c88fe1a857ae79b0b3605fb69c222f9d721f5765eae1f2c
- `data/external/a_mexp_2183_comments_2026-11-05/A-MEXP-2183_comments.txt`: 53ebeec0067aa1bae87e7b4885b274ee560fb9014a5d0ac2224ed2df50e59ad5
- `data/external/a_mexp_2183_2026-11-05/A-MEXP-2183.adf.txt`: d1e490431494ea07ab14c1849b61212a862bb2f73b2575114c219be28b23788f
- `data/external/ccrcc_utokyo_2013_cbioportal_2026-11-05/clinical_patient.json`: 989ec11a931be70d3529487a49fac9d2ae90385be569b0bd0c625767c4d1cb91
- `data/external/ccrcc_utokyo_2013_cbioportal_2026-11-05/clinical_sample.json`: 3ff58da59b5901d2f11db13adbfeebe1b0836ea286c2bd252b0b8164df980c87
- `data/external/tcga_ccrcc_list_2026-11-06/ricketts_opendata_NIHMS958988-supplement-2.xlsx`: 972d2d8fe2a064874d18087296a1688eb29c73b1781ca81e22c5b4ac7167fffe
- `results/remediation_2026-11-06/s5_population_controls/SPEC_2026-11-06_S5.md`: 36da64004e1409d9f34ce9ef6a92217d0ace08c67c2dad8c98711d9e25402c6f

## Code SHA-256

- `ccrcc_analysis/remediation/s5_common.py`: b11a16623d47aca1a018732a95ea3691ea22e772e12dc8be16287d32167bcacc
- `ccrcc_analysis/remediation/s5a_reference.py`: e42f904f9580bf0d5789f009b86d63d743d1f2023cd2cfce794992f6baaaa90c
- `ccrcc_analysis/remediation/s5b_cptac.py`: de4d03d9b7c7800e08a4784bdb96c593fa7b4c504a3ceb3547c96a18618994f7
- `ccrcc_analysis/remediation/s5b_tcga_fetch.py`: 32a8d39606a5148a16201acee7317cd388577db35810e18e7123c077edc3d3a0
- `ccrcc_analysis/remediation/s5b_tcga.py`: c03c5c1527a3174a2ade85fb319ebe31ab36dab417dee2146564f07462f28ed5
- `ccrcc_analysis/remediation/s5c_comparator.py`: 384ba8e27959e326d4f6d07393693afbff5e5868ea4b38875da4c193bb62778a
- `ccrcc_analysis/remediation/s5d_admixture.py`: 6eb8fef7b95f807b60cf1835905078b79cb149849b016ab4d5284cecf6e03198
- `ccrcc_analysis/remediation/s5_claims.py`: 8af99c55fbd98273c79cf6d3247c0845a7db299f9048f62513a415f937d1fbf6
- `ccrcc_analysis/remediation/s5_mutation_checks.py`: 637cc51ff109c3bd98a20525b281a25d5857eddc837694d335d78abe5d5372dc
- `ccrcc_analysis/remediation/s5_write_readme.py`: f3131b064e7be43e514660be859924b71aa457ac0561304830726f48657763a6
- `ccrcc_analysis/remediation/s3a_axes.py`: 5c00fd2bb10797aff4f6ac79d18435f1ea7aade31a5e6a5c94148d8c4bf13d5a
- `ccrcc_analysis/remediation/s3_common.py`: c3479fb0496c5b6feb52f5234b87c1abd760776e39509ebb044afb460ed7d12a
- `ccrcc_analysis/remediation/s2a_third_cohort.py`: a6b080d7134b422045377c16b38e6ef2515fc74ae4e51cc4dd02f72acc34a789
- `ccrcc_analysis/remediation/s2d_flag_swap.py`: c74b42e30ee9517dfc22a320ff4cb7ef0d7c476e85e03542fbe92564938ca842
- `ccrcc_analysis/remediation/d02a_conditional.py`: b075bc0f4eef27c8ec45395c86fb1db06f9afd8f81f9bf439271c11c90bc5863
- `ccrcc_analysis/remediation/d02a_validate_index.py`: 6e779f575c9a061437ffba1bdae96436b4dc3f774db3811357b0c2ca94858108
- `ccrcc_analysis/remediation/nephron_index.py`: e59c959fc1e82527f0814fd0441b17e6aaed87814d57b555403899121c9a962a
- `ccrcc_analysis/remediation/bulk_io.py`: 100a4a63adad569b3717004746a107107c8b2ddb11d9e9a2577b7fa931956ebd
- `ccrcc_analysis/remediation/firth_cox.py`: 1a2068383d418085047da2d2096b545401c7fc15259e0db9747db7e99ccf8065
- `ccrcc_analysis/remediation/common.py`: cf2e9b177b316ee23b9d223e393759389d16325374393de56cb49d7044431c3b
- `ccrcc_analysis/modules.py`: d266ae52a46c5fef50d59886fd6b3925f49236a9829283deb4138833ecb6d072
- `ccrcc_analysis/cptac_external.py`: 1724c946ee6fdd0988add6f44247f0b80548ce12b1872a522cc3a57c5102b686
- `ccrcc_analysis/cptac_io.py`: 71355c44023009feec211e30b802b1a543070fa52cc570aaec761364e10a15a5
- `ccrcc_analysis/tests/test_stage5.py`: 40b737bc2257f3a5929a4e4b1ace1d08b0ddc791af1b8469eb1ee566ad56f2eb
- `ccrcc_analysis/tests/conftest.py`: 719ba2b331ed340f95e4ff0d90e5ce604975a4637aa659643af1a773a3ffc395
- `research_review/figures/scripts/report_14_figures.py`: 242c3a407b938eca129c23b87ec42517aff517169a16a9caa24aba45452227dd
- `research_review/figures/scripts/report_14_tables.py`: a7bf10fd6d18cf685aaf7199e727924e67566203a535c7645b166fa58ca61ea7
- `research_review/figures/scripts/report_14_template.tex`: 9e77d1fd89d1851e083e7e255f1681d9f1bc4b7ab7057fda8e963616e90a9536

## Notes

Everything here is post hoc, under SPEC_2026-11-06_S5.md, written before any stage 5 quantity was computed. No dated rule, gene list or threshold changed and no earlier label was recomputed.

S5-D: Post hoc. This never replaces the verdict of record, mixture. No label is derived from these elements.

S5-B: the source-labeled CPTAC estimate does not replace the estimate on all 104 patients, it is not a pre-specified replication, and the user decides which is primary.

Standardization names: `gene z-scores rebuilt in the subset` is the `s2d_flag_swap.py` construction (0.5346 without flagged tumors); `all-tumor gene z-scores` is the `d02a_conditional.py` and `d07_cptac.py` construction (0.5279). Both standardize the final score again in the complete cases.

TCGA list: route 1 retrieved Ricketts 2018 Table S1 from the PMC Article Datasets copy at pmc-oa-opendata.s3.amazonaws.com; its size and MD5 match the bucket listing. Other attempts on that route, all in `s5b_tcga/retrieval_log.csv`: Europe PMC supplementaryFiles gave a 150-byte zip holding one empty image for Ricketts and a not-open-access XML error for Chen; Europe PMC fullTextXML gave HTTP 500 for both; PMC instance links gave download pages of 1,814 and 1,817 bytes holding a proof-of-work script, which was not run; the PMC OA service URL gave HTTP 404. Those two pages sit in `data/external/tcga_ccrcc_list_2026-11-06/` as receipts under the requested names `ricketts_NIHMS958988-supplement-2.xlsx` and `chen_NIHMS759824-supplement-1.xlsx`. They are HTML, not tables, and RECEIPT.csv shows their content type. Routes 2 to 4 were not needed. Chen 2016 tables were not retrieved.

Compute: one process at a time, OMP_NUM_THREADS=2, peak RSS 1.12 GB (`s5d_admixture/run_summary.json`). /Volumes/DATA was not read. No MIL, no image refit, no git command, nothing committed. `common.write_readme` runs git, so this README is written without it.

## Commands, in order

```
OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5a_reference.py
OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5b_cptac.py
.venv/bin/python -I ccrcc_analysis/remediation/s5b_tcga_fetch.py <route> <output name> <url>   (each attempt is in s5b_tcga/retrieval_log.csv)
OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5b_tcga.py
OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5c_comparator.py
OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5d_admixture.py
.venv/bin/python ccrcc_analysis/remediation/s5_mutation_checks.py
.venv/bin/python -I ccrcc_analysis/remediation/s5_claims.py
.venv/bin/python -I research_review/figures/scripts/report_14_figures.py
.venv/bin/python -I research_review/figures/scripts/report_14_tables.py
research_review/build_reports.sh 14_population_controls_addendum
```

## Outputs

`output_sha256.csv` lists every file in this directory with its SHA-256.
