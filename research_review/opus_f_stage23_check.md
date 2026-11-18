# Independent check of opus_f stages 2 and 3 (sonnet_a)

Working note for the next stage. Date 2026-11-05. Nothing in the repository was modified apart from this note and `results/remediation_2026-11-05/independent_check/` (code, `comparisons.csv`, `rp_morph_T1T2.npz`). No commits. Test suites were not run, because the stage 3 tests write into result directories.

## What I ran
All code is under `results/remediation_2026-11-05/independent_check/code/`. It was written from raw inputs and imports nothing from `ccrcc_analysis/remediation/`. Mean embeddings were recomputed from the 510 h5 files (max abs difference to opus_f's `mean_embeddings.npz` 3.8e-07). The Enrichr Hallmark file was parsed directly. The ridge, spline, partial correlation, REML and Cox code are mine (scikit-learn GroupKFold and lifelines only).

## Comparisons (full list in `comparisons.csv`)
| Claim | opus_f | Mine | Match |
|---|---|---|---|
| E-MTAB-1980 PT HR, n 99, 23 deaths, 10/10 genes | 0.670 (0.436, 1.029) | 0.6698 (0.4362, 1.0287) | exact |
| PT percentile among random 10-gene sets | 5.65 | 5.60 (1000 sets) | close |
| MIL within-site rho, k 7, 461 pts | 0.562 (0.500, 0.618), PI 0.469-0.642 | same to 3 decimals | exact |
| Ridge within-site rho | 0.528 (0.435, 0.611), PI 0.431-0.613 | same | exact |
| PT HR two-stage across sites, k 5, 150 deaths | 0.620 (0.489, 0.787), PI 0.480-0.802 | same | exact |
| Covariates-free HR k 4 | 0.479 (0.157, 1.461) | same | exact (I squared differs, D1) |
| One-stage HR, eligible sites | 0.6125 | 0.6125 | exact |
| Hallmark r with PT, TCGA | 0.3235 | 0.3235 | exact |
| Gate A1 R2 on RCS(PT), TCGA / CPTAC | 0.110 / 0.088 | 0.1101 / 0.0877 | exact |
| Gate A2 decile SD ratio | 0.902 / 0.913 | 0.895 / 0.874 | close, convention |
| Hallmark-myeloid partial r, TCGA n 483 | 0.4945 (0.352, 0.547) | 0.4945 (0.370, 0.548) | exact point, interval close |
| Same, CPTAC n 109 | 0.627 (0.471, 0.739) | 0.6273 (0.478, 0.740) | exact point |
| Hallmark rank of 50 for myeloid, TCGA / CPTAC | 4 / 5 | 4 / 5 | exact |
| Morphology T1 / T2, Hallmark, 510 pts | 0.32791 / 0.32826 | 0.32791 / 0.32826 | exact |
| Matched random T2 median / 97.5th | 0.262 / 0.293 | 0.265 / 0.293 (100 sets, all below observed) | within rounding |
| PT x Hallmark interaction HR, TCGA | 0.834 (0.720, 0.965), p 0.0148 | 0.8335 (0.7200, 0.9649), p 0.0148 | exact |
| Hallmark HR given PT | 1.013 (0.864, 1.189) | 1.0134 (0.8639, 1.1887) | exact |
| LR p, RCS(PT) vs linear / score | 0.0117 / 0.276 | 0.01165 / 0.2764 | exact |
| PT with HIF targets r | 0.508 / 0.453 | 0.5077 / 0.4532 | exact |
| Percentile in expression-matched random sets | 85.15 / 70.60 | 82.75 / 69.55 | close |
| PT-FAO r; PT-myeloid r | 0.725/0.745; -0.132/-0.305 | identical | exact |
| Flagged tumors TCGA / CPTAC | 30 / 8 | 30 / 8 | exact |
| CPTAC PT HR without flagged | 0.535 (0.348, 0.821) n 96 | 0.528 (0.340, 0.818) n 96, 20 deaths | close |

Passed attempts to break things: in-fold residualization is real (my from-scratch version, which residualizes only on training rows, reproduces T1 and T2 to 5 digits); folds are whole-site (asserted); the verdict labels for all 7 morphology scores follow the written rule when I re-applied it to `morphology_scores.csv`; spec, amendment and gene set SHA-256 values match the files and the code constants; the Hallmark file and Winter card match their receipts (Winter 95 of 95 genes on the card); CPTAC rescale to 1e6 is the same one I used and replicates the partial r; the same 483 complete cases are used for M0 to M3; shared genes with PT, FBP1, FAO (ALDOB, FBP1, PCK1) and with the myeloid module (IL6) are removed as stated.

Spec order, from file times: S2A spec 20:22:00, script 20:34, outputs 20:40. S2B, S2C, S2D, S2E specs all 20:28:09, scripts 20:28:54 to 20:50, outputs after. S3 spec 22:01:26, `gene_sets.json` 22:00:15 (before the spec, which says gene sets and overlaps were seen and no score computed), first outputs 22:10:14. Amendment 1 22:23:42 precedes its script (22:26:12) and outputs (22:29). Amendment 2 22:30:20 has the same second as its script `s3q_post_hoc2.py` and outputs 22:30:24 to 22:30:30. Nothing shows a spec written after the result it governs. File times cannot show what was read before writing, so this rests on the specs' own statements.

## Defects (verified)
**D1 low. The heterogeneity label rests on a non-Higgins I squared.** `meta_re.i_squared` is tau2/(tau2 + typical variance) with REML tau2. Spec S2B cites Higgins thresholds. For the covariates-free HR (k 4) this gives 0.859, "high". The Q-based I squared (Higgins 2003) is 0.716, "moderate", which is what the DL row in the same table shows. In the primary analyses the two definitions agree on the label (ridge Q-based 0.03, HR 0.12, MIL 0). Failure scenario: a reader quotes "I2 0" for the primary rows and "high" for the sensitivity, and the two are on different definitions. Report both.

**D2 low. Hartung-Knapp intervals are not truncated at q = 1.** Where Q is below its degrees of freedom the HK interval is narrower than the Wald one: MIL 0.500 to 0.618 against Wald 0.492 to 0.624, and the pooled E-MTAB/TCGA/CPTAC 0.586 to 0.740 against Wald 0.579 to 0.750. With the common max(1, q) rule MIL becomes 0.474 to 0.638. No label changes. The pooled HR is exploratory with k = 3 and tau2 = 0, so the narrower interval overstates precision.

**D3 medium. "Survival direction replicated" is true by a rule that does not mean replication.** `verdict.json` has `survival_direction_replicated: true` and `specific_beyond_RP: true` for Hallmark. The reading rule only asks that CPTAC and E-MTAB-1980 sit on the same side of 1. Actual Hallmark HRs given PT are TCGA 1.013 (0.864, 1.189), CPTAC 1.778 (1.085, 2.913) on 21 deaths and 4.2 deaths per parameter, E-MTAB-1980 1.032. Matched random scores in CPTAC give a median HR 1.58 (1.40 to 1.75), and in TCGA 1.05 (1.03 to 1.08), so the "beyond R-P" flag in TCGA means a lower HR than random, not a hazard. Failure scenario: a downstream summary reads "direction replicated, specific" as support for a prognostic hypoxia term. The TCGA result is a null.

**D4 medium. Label margins are on different scales.** SUPPORTED needs only to be beyond the random 97.5th percentile. EXCLUDED treats an upper limit of excess below 0.10 as negligible. The Hallmark morphology excess over the R-P median is 0.066 (interval -0.045 to 0.107). By the rule's own equivalence margin that is a negligible size; it is SUPPORTED only because the upper limit is 0.107, and it flips to EXCLUDED when 28 flagged tumors are removed. Failure scenario: `verdict.json` and `manuscript_role` carry SUPPORTED and FEASIBLE_NOW with no post hoc qualifier, and a consumer who reads only that file will not see that the effect is within the rule's own margin of negligible. FEASIBLE_NOW also cannot distinguish a positive from a negative finding by construction (opus_f says this).

**D5 medium. The immune "SUPPORTED" is not hypoxia-specific, and `verdict.json` does not say so.** I reproduced the rank: Hypoxia is 4th of 50 (TCGA, 0.495) and 5th (CPTAC, 0.627). TNF-alpha/NF-kB (0.647, 0.780), Inflammatory Response and IL-6/JAK/STAT3 rank above it, and Cholesterol Homeostasis (0.481), Complement (0.481) and Apoptosis (0.473) are within 0.02 of it in TCGA. The post hoc amendment's top-5 reading rule would call 4 and 5 "specific" for immune; opus_f's `p2_read.json` sets `specific_against_curated: false` only because of the image rank 11. Failure scenario: the immune limb is quoted alone as hypoxia-linked. The prose in report 11 already says the label is wider than the evidence; the machine-readable file does not.

**D6 low. Primary score chosen with knowledge of the narrow-set results.** The S3 spec lists, as seen before writing, that HIF targets fell inside random sets and FAO did not, and then picks the broad 183-gene Hallmark set as primary because it supports split-half reliability. Broad sets correlate strongly with the global factor G (r 0.857) and so reach a reliability gate easily; the R-P comparison is the only control. This is a forking path the spec discloses; it cannot be removed afterwards.

**D7 low. The gate cannot fail for a G-dominated score.** A1 (R2 on PT at most 0.70) observed 0.11 and 0.088, A2 (ratio at least 0.50) 0.90 and 0.87, A4 100th percentile. A gate with this much slack establishes statistical separability from PT, which Hallmark has because it is mostly a global factor, and says little about whether the second axis is hypoxia.

**D8 low. Wording in report 11, line 370.** "the CPTAC site field was not available and the permutation keeps site means, which is a plausible reason for its small positive null mean (0.038)". The 0.038 is the TCGA morphology permutation null (`perm_mean_T2` 0.0376 in `d_morphology/morphology_scores.csv`); there is no CPTAC morphology analysis. The sentence attaches a TCGA number to CPTAC.

**D9 low. Provenance.** `s3b_immune.py` has a modification time of 22:25:57, ten minutes after the `c_immune` outputs (22:15:37), and `s3_common.py` and `s3f` share nearby times. The headline `c_immune` values reproduce from my independent code, so I find no numeric consequence, but the README records no code hash, so a reader cannot tie those outputs to the final script.

**D10 low. Two random baselines for one quantity.** The S3 spec records PT with HIF targets at the 93.85th and 94.35th percentiles (stage 2), and the final stage 3 tables give 85.15 and 70.60. My own decile-matched draw gives 82.8 and 69.6, so the later numbers are the better supported. Both say "inside the range", but both sets of numbers circulate.

**D11 low. Buffa set is not exactly the card.** The card gives 50 genes; ALDOA was added by hand to reach the paper's 51 (noted in `gene_sets.json`). The name `buffa_metagene` hides this in tables.

**D12 info. Spline threshold.** PT nonlinearity P 0.0117 against the 0.01 cut keeps PT linear by 0.0017; the interaction was not rerun with a spline for PT. The interaction HR 0.834 (q 0.052) is conditional on that choice.

## Checks that passed or found nothing
No leakage found in the morphology pipeline (in-fold residualization, whole-site folds, image PT out-of-fold). CPTAC scale is correct. No hidden dichotomization beyond the declared binary stage, grade and flag. Hallmark, Winter and immotion gene lists match their sources apart from D11. The 7-score family is reported in full in `verdict.json`; it is not selectively reported. Survival models compare nested fits on the same 483 cases. Bulk wording: report 11 says bulk expression throughout and that no oxygen measure exists; I found no cell-level or mechanistic claim that outruns this, apart from the machine-readable labels in D4 and D5.

## Not reproduced
Permutation nulls and q values, R-PC sets, bootstrap excess intervals, Part E (mutation, copy number, necrosis, SPP1 proxy), Part F protein, tile clusters, GSE159115 cell-source splits, Firth models, frozen TCGA model transport, random-set HR distributions in CPTAC and E-MTAB-1980, the claims registry. Their numbers are as stated by opus_f and are not independently confirmed.
