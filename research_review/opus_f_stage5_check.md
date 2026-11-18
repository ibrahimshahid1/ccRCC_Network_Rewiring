# Independent check of stage 5 (sonnet_a, 2026-11-06)

Method: own code in `results/remediation_2026-11-06/independent_check/` (ic1 to ic6, ic2b), written from the specification and from earlier-stage code only. Nothing imported from `ccrcc_analysis/remediation`. The stage 5 code and output values were opened only after my numbers existed. No git action, no `/Volumes/DATA`, no download, one process at a time. Swap was about 31.5 of 32 GB at the start and disk 6.3 GB free at the end.

## 1. CPTAC clear-cell subset (exact agreement)

- `histologic_type`: 103 `Clear cell renal cell carcinoma`, 7 `non-Clear Cell renal cell carcinoma`, all 110 in the RNA table. Exact string equality used.
- The 7 annotated tumors are all in the 104-patient model, with 1 death. Two of our 75 normals are paired with annotated tumors (C3N-00435, C3N-01175).
- Reference gate reproduced: all tumors 0.7315 (0.4955-1.0799), 104/21. Flagged excluded 0.5346 (rebuilt) and 0.5279 (all-tumor), 96/20.
- Clear-cell, 97 patients, 20 deaths: rebuilt 0.588 (0.393-0.881), all-tumor 0.586 (0.390-0.881).
- Clear-cell without flagged, 95/20: rebuilt 0.541 (0.356-0.823), all-tumor 0.534 (0.347-0.822).
- Comparator in the same sets, unfiltered list: marginal 0.617 (0.371-1.026) and 0.629; joint PT 0.581 (0.309-1.091), comparator 1.018 (0.501-2.068). Without flagged, rebuilt: joint PT 0.551 (0.303-0.9998); all-tumor 0.540 (0.291-1.0016).
- All agree with the agent to the printed digit.

## 2. FAO and myeloid against expression-matched random sets (labels agree)

Own pool (same exclusions as the earlier S3 rule, rebuilt from `gene_sets.json`), own seeds, 2,000 sets per cell.

| Score, cohort | r | My R-E percentile | My limits | Agent percentile | Agent limits |
|---|---|---|---|---|---|
| FAO, TCGA | 0.725 | 99.90 | 0.191 to 0.605 | 100.00 | 0.191 to 0.597 |
| FAO, CPTAC | 0.745 | 99.90 | 0.006 to 0.639 | 99.60 | -0.001 to 0.640 |
| Myeloid, TCGA | -0.132 | 0.00 | 0.161 to 0.545 | 0.00 | 0.163 to 0.562 |
| Myeloid, CPTAC | -0.305 | 0.05 | -0.095 to 0.507 | 0.00 | -0.107 to 0.509 |

- R-ES: FAO 99.9 and 99.7, myeloid 0.0 and 0.1. Agent 99.95, 99.95, 0.05, 0.20. Same reading.
- Rule labels: FAO above random, myeloid below random, in both cohorts. No label flips between draws. Differences are draw noise (largest percentile gap 0.3; largest limit gap 0.017).
- Given G (extra check): FAO partial r 0.670 and 0.721 at percentiles 99.8 and 99.6, beyond. Myeloid -0.272 and -0.372 at 10.2 and 3.7, inside. Agent 99.90, 99.50, 11.20 and 6.00. Same reading.
- 9 of 9 FAO and 13 of 13 myeloid genes pass the floor in both cohorts.
- The other beyond-range scores in the saved S3 table (buffa, ragnum32, winter_up, hallmark) lie below the range, so "the only axis above" is correct.

## 3. Filtered comparator (exact agreement)

- Composition gate reproduced from the donor table: 37 / 34 / 22 / 21 / 19 / 4, 74 reach 1 CP10K, 16 of them PT.
- Filter gives 64 kept genes (DCT 26, CNT 11, IC-A 11, PC 7, TAL 6, IC-PC 3) and 37 for DCT and CNT only. Symmetric difference with the agent's `kept_filtered` and `kept_dct_cnt_only` is 0 and 0. Highest cell type agrees for all 137 genes. 42 of the 64 reach 1 CP10K. PCK1 is highest in PT-A and removed.
- Measured: 64, 62, 60 (DCT and CNT only 37, 37, 36). 8 kept genes shared with the non-PT index.
- Marginal (TCGA 518/171, CPTAC 104/21, E-MTAB-1980 99/23):

| Score | TCGA | CPTAC | E-MTAB-1980 |
|---|---|---|---|
| PT | 0.648 (0.560-0.749) | 0.732 (0.496-1.080) | 0.670 (0.436-1.029) |
| Unfiltered | 0.712 (0.604-0.840) | 0.608 (0.379-0.974) | 0.561 (0.357-0.882) |
| Filtered | 0.793 (0.653-0.962) | 0.594 (0.293-1.205) | 0.515 (0.276-0.962) |
| Non-PT index | 0.992 (0.828-1.187) | 0.603 (0.230-1.581) | 0.592 (0.185-1.895) |

- Joint, filtered (PT, then comparator): TCGA 0.655 (0.564-0.762), 0.915 (0.775-1.081), specific to PT. CPTAC 0.716 (0.479-1.069), 0.668 (0.394-1.134), not separable. E-MTAB-1980 0.753 (0.473-1.197), 0.611 (0.308-1.213), not separable. DCT and CNT only gives the same labels. All match the agent.
- Not re-derived: random 10-gene percentiles, resampled correlation intervals, the podocyte description.

## 4. S5-D rule elements, TCGA (exact agreement)

My own re-implementation of A1 to A5, the subset rule and E1 to E3 (not E4).

- All 533 tumors reproduce the saved table: A3 0.141 and 0.540, subset 0.111, A5 314.0, A4 0.857 with HR 0.576, A2 -0.038, A1 0.006 (upper 0.063).
- Without the 30 flagged (503): A3 0.134 and 0.420, met. Subset 0.078 (39 of 503), not fired. A1 -0.022 (upper 0.011), A2 -0.002, A4 0.941 with HR 0.617, A5 327.0 (all met as before). E1 to E3 not met.
- Exactly the two changes the agent reports. CPTAC subsets were not re-derived.

## 5. TCGA list (exact agreement)

- SHA-256 of `ricketts_opendata_NIHMS958988-supplement-2.xlsx` recomputed: 972d2d8f...ffe, matches RECEIPT.csv and the agent. The sheet has 843 tumor rows (488 ccRCC) plus 12 empty rows, which the agent's count ignores correctly.
- Join: 485 ccRCC, 15 ChRCC, 33 absent. Listed ccRCC not ours: TCGA-AK-3430, TCGA-CJ-4913, TCGA-CW-6096.
- Flagged 30: 10 ccRCC (including TCGA-CW-5591), 11 ChRCC, 9 absent. Unflagged 503: 475, 4, 24.
- Adjusted: 0.646 (0.555-0.752), 445/150 rebuilt; 0.644 (0.552-0.751) all-tumor. Reference 0.637 (0.551-0.736). No purity: 0.661 (0.569-0.767), 476/156; 0.660 all-tumor. Reference 0.648. Robust under the stage 2 rule in all four.

## Process checks

- Spec mtime 2026-11-06 03:39:09 and SHA-256 36da6400...c6f recomputed, matching the ledger line. The earliest output not rerun is `retrieval_log.csv` (03:46:37). The agent reports `calibration_fao_myeloid.csv` first written at 03:44:45; later reruns make the current mtime unusable for this, so I rely on the agent's ledger time. The ledger, not the filesystem, is the only record that the spec preceded S5-A.
- Coordinator note: present in the spec in full. I could not compare it to an original, because no copy outside stage 5 files exists in the repository. The numbers in it (0.535, 0.348 to 0.821, 96/20, 6 of 7) all reproduce.
- No earlier-stage file is newer than the spec under `results/remediation_2026-11-05`, `results/hne_pt_morphology`, `ccrcc_data` or `data/external` (other than the new directory). No earlier `.py` under `ccrcc_analysis` is newer than the spec, except the stage 5 files and the two test files. `gene_sets.json` and `frozen_nephron_genes.json` hashes match their recorded values. Thresholds in the spec are those of the dated tables.
- Subset selection: exact equality (substring would give 110), no expression used in selection, set sizes 103, 102, 101, 95, 503 all as expected. No off-by-one found; Cox complete-case counts 97, 95, 96 match.

## Defects and cautions (interpretation, not arithmetic)

1. Label at the 4th decimal. Clear-cell without flagged, rebuilt, joint PT upper limit 0.9998 against 1.0016 all-tumor flips "specific to PT" to "not separable". The agent flags this and says it carries no meaning. I agree. The 3-decimal print shows 1.000 in both, so no sentence should be built on that cell.
2. Retrieval log wording. Three entries are logged `retrieved` but are proof-of-work HTML pages (1,814 and 1,817 bytes, content type text/html, two xlsx-named). Fine in RECEIPT.csv, misleading in the log's outcome column.
3. Chen 2016. The agent said the bucket listing's three keys were not read. I read them: JSON, TXT and XML of the article only, no supplement. So Chen tables are not on that route, which closes the gap. Chen remains unretrieved, and "not needed" holds only because Ricketts agrees with the 488 count.
4. Route 1 reading. The S3 open-data bucket is the PMC Open Data service, not the PMC viewer or Europe PMC. Calling it route 1 is defensible, but it is the agent's judgment and the user could treat it as a different route. Nothing downstream depends on it.
5. "Absent" TCGA cases (33). The restricted set drops absent and ChRCC alike. The table does not say why a case is absent (it may be a different exclusion from reclassification). The 0.646 estimate is therefore on cases the list explicitly keeps, which is the conservative reading. The proposed sentence "kept 485 of our 533 tumors" is correct.
6. Implication not written into the proposed text. In TCGA without flagged tumors both elements that produced the verdict of record flip (A3 met, subset not fired); CPTAC already met both. The earlier-stage `verdict.json` already carries an amended label of "mostly tumor-intrinsic" for the same reason. The agent derived no label, as the spec requires, and the proposed manuscript wording stays within that. The user should know that "mixture" depends on the 30 flagged TCGA tumors.
7. Myeloid reading. The reference-dependence the agent reports holds: below the range with R-E, inside given G. The proposed sentence for L121 states both. I would not put "below random" in an abstract or conclusion without the given-G clause.
8. FAO. The pass is against random sets with a wide CPTAC range (limits -0.001 to 0.640 at n = 110), and the roadmap's own limitation, that random sets are a weak null, applies. The proposed L290 wording says this. I found no overreach.
9. Not independently checked: CPTAC Firth, protein, FAO, myeloid, HIF, glycolysis, angiogenesis and index rows beyond the Cox, comparator and joint rows above; S5-D CPTAC sets; the random 10-gene percentiles; claims-registry rows; the tests and the report build; the manuscript sentences beyond the numbers.

## Conclusion

Every quantity I re-derived agrees with the agent's to the printed digit (Cox, joint, S5-D, TCGA list) or within draw noise with identical labels (random sets). I found no arithmetic defect and no leakage or off-by-one in the subset selection. The defects above are about wording, log labelling and one label sitting 0.0002 from its edge.
