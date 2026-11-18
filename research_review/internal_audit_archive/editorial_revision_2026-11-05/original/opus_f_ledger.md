# opus_f running ledger (stage 1: defect adjudication)

Started 2026-11-05 about 17:20. HEAD e9af89c plus uncommitted working tree. Running handoff for the later opus_f stages.
Each defect records the nine steps of Section IV.A: (1) verify, (2) consequence, (3) minimal correction, (4) implementation, (5) tests, (6) rerun, (7) before and after, (8) conclusion changed, (9) residual uncertainty.
All outputs: results/remediation_2026-11-05/<topic>/. Scripts: ccrcc_analysis/remediation/. Tests: ccrcc_analysis/tests/. Registry: research_review/claims_registry.csv (built by build_claims.py).

## New defects found during this stage (not in sonnet_a's list)
- D30: every CPTAC RNA module was z-scored on linear FPKM-like values (cptac_io.load_omic, classifier_states). TCGA uses log2(TPM+1). Fixed in cptac_io.py. Effect: CPTAC PT adjusted HR 0.586 [0.347, 0.990] becomes 0.732 [0.496, 1.080]; CPTAC PT~angiogenesis r +0.076 becomes +0.469.
- D19 extension: the "selection-free" glycolysis test used only panel genes (10 of 21). The 7/7 gain does not persist under depth matching (1/7) or with all expressed genes (1/7).
- D02 side findings: TCGA adjacent normals are bimodal (cortex-like and medulla-like); 30 TCGA and 8 CPTAC tumor-labelled samples lack CA9 and NDUFA4L2; TCGA-CW-5591 tumor and normal look swapped. sample_flags.csv.

## Corrections to sonnet_a's report
- D01: 0/800 is not the corrected value. Matched designs give 161 and 507. Malignant SS_2017 and SS_2022 did have their own donor's normal cells in the pool.
- D02: the 8.9 SD and 0.11 figures come from a linear-scale score; on log2(TPM+1) normals sit 2.26 SD (CPTAC) and 0.69 SD (TCGA) above tumors. Admixture "modest and plausible" is not supported by the index.
- D04: "image score has prognostic information the PT label does not contain" rests on a conditional LR test; delta C +0.0041 [-0.0155, +0.0170] and HR 0.846 after image grade and purity.
- D11: proxy null mean -0.017 used a fixed alpha; full pipeline null mean -0.058 (SD 0.054).
- D18: tie bug real, immaterial (0.6 percent zeros in the expressed set; Pearson 0.99999998).
- D28: h1_beyond_covariates is called by smoke_test.py, not by the pipeline.
- Checked-and-sound 10: the CPTAC .N filter is right but the HR it reproduces is on the wrong scale. Item 13: true for cell count, not for depth.
- Inventory and novelty matrix row 5: "CPTAC does not replicate the angiogenesis link" is reversed by D30.

## Defects
Format: verify | consequence | correction | implementation | tests | rerun | before -> after | changed? | uncertainty.

D01 | reproduced 491 exactly; 0/800 for V1, V2 | count is not a calibrated estimate | own donor out, matched sizes, depth thinning | sc_reference.py, scrna_patient_level.py, scrna_panel_split.py, d01_leave_self_out.py | test_remediation D01 group; mutation check | yes | 491 -> 0, 0, 161, 507; 0 in all designs after unit shift | YES: no per-gene claim at 7 vs 3 | one global unit-level gap remains (V4 15.81 vs 13.95), not interpretable as rewiring.
D02 | confirmed that repo had no measurement | every PT claim | index, slide records, single cell, linear bound, NNLS, CTM | d02*.py, nephron_index.py | D02 helper tests | yes | "not separable" -> mostly tumor-intrinsic with a benign minority (pre-specified label: mixture) | YES | PT-only benign tissue would not be seen by the index; DX block composition unmeasured.
D03 | confirmed from git (a220317 before 01bd9a6) | "pre-specified" is inaccurate | wording only; modules.py comment fixed | modules.py line 19 | none | none | see report table | wording | none.
D04 | reproduced 0.654, 0.637, 0.793, 0.713, LR 0.0196 | PT-specificity claim overread | nested contrasts, image grade and purity predictors, baselines | d04_h2_nested.py | ridge equivalence test | yes | see report | YES: image adds no measurable discrimination beyond RNA PT | intervals are conditional on OOF scores.
D05 | confirmed | provenance unknown for 510 bags | permanent limitation; remedy recorded | misc_verification.py | none | n/a | n/a | no | weights identity. Executed training source reproduces saved predictions exactly (repro_check.json).
D06 | confirmed | no independent image test | label as internal | none | none | n/a | n/a | no | encoder exposure.
D07 | reproduced 0.586 and missed scale | CPTAC significance | Firth, ridge penalty, TCGA-definition scale | firth_cox.py, d07_cptac.py | Cox planted effect tests | yes | 0.586 [0.347, 0.990] -> 0.732 [0.496, 1.080]; Firth 0.724 [0.502, 1.080] | YES: interval now includes 1 | 21 events; flag-excluded 0.528 [0.340, 0.818] is post hoc.
D08 | benchmark reproduced; counts reproduced; recurrence list reproduced | weak detector, immune-enriched list | enrichment and split-half | d08_network.py | none | yes | 3 of 7 recurrent genes are myeloid (OR 18.4, q 0.016); mean Jaccard 0.001 across 20 half splits | sharpened | half-sample power is low.
D13 | confirmed | families not as declared | table of actual tests; BY added for module_axes | misc_verification.py, module_axes.py | none | yes | d13_multiplicity_families.csv | no | none.
D14 | confirmed | definition-sensitivity | PanglaoDB PT, GSE PT-A top 50, PC1, sub-scores, gene-wise; post hoc random gene-set control | d14_pt_definitions.py, d14_random_sets.py | none | yes | HR 0.635 to 0.676 across PT definitions; PT HR below all 2000 random sets (median 0.942); ridge recovery at 99.85th percentile | no; robust | distal comparator HR 0.695, so specific against random genes, not against kidney epithelial sets.
D15 | confirmed mirror (+0.311, -0.311) | adjusted immune and stromal, amplitude claim | leave-other-out, leave-axis-out, BY | module_axes.py | test_infiltration, test_leave_out_amplitude; mutation checks | yes | immune +0.289, stromal -0.213; glycolysis +0.029; HIF +0.247 | partly | amplitude is not a defined factor.
D16 | confirmed | nested states | continuous and true 2x2 | d19_d20_d16.py, pt_state_classifier.py | none | yes | additive PT 0.725, myeloid 1.314, VEGF 0.847; interactions include 1 | no | descriptive.
D17 | confirmed; manifest built | stale artifacts | regenerate to new directory; manifest | misc_verification.py, d17_regenerated | none | yes | artifact_manifest.csv | no | documents remain for user.
D18 | tie bug verified, immaterial | "equivalent" | rankdata, margin 0.01 | buttner_headtohead.py, d18_buttner.py | test_spearman_to_ref; mutation check | yes | "equivalent" -> not established (90 percent intervals exceed margin) | YES wording | margin chosen by me.
D19 | reproduced 0.082, 0.236, 7/7, p 0.0083 | surviving network claim | all genes, depth thinning | d19_d20_d16.py | none | yes | 7/7 -> 1/7 or 0/7 with depth matching | YES: glycolysis gain not robust | thinning lowers power in all units.
D20 | confirmed | selection | spline, strata, IPW | d19_d20_d16.py | none | yes | HR 0.633 to 0.668 | no | none.
D21 | confirmed | representativeness | documentation; residual check | misc_verification.py | none | n/a | fraction 0.022 to 0.767; rho with |residual| 0.011 | no | no tumor selection.
D22 | confirmed: tests absent | bugs unguarded | test_remediation.py, conftest injection, mutation runner | yes | 106 tests pass; 12 of 12 guards fail against their bug | n/a | no | none.
D23 | confirmed | runner coverage | run_manifest.csv; legacy step commented | d23_manifest.py, run_all.py | none | n/a | n/a | no | H&E steps not added to runner.
D24 | noted only | hypoxia stage | none | none | none | none | none | deferred | see hypoxia stage. D30 changes CPTAC HIF correlations: PT~hif_target +0.453 on log2.
D25 | confirmed | none material | fold-safe label check | misc_verification.py | none | yes | mean fold rho 0.4961 vs 0.4959 | no | none.
D26 | confirmed | none | documented | misc_verification.py | none | n/a | same numbers | no | none.
D27 | confirmed: 26 tracked; reviewer features 0 | blinding | documented; no change | misc_verification.py | none | n/a | n/a | no | user decision.
D28 | partly: smoke test does call the function | minor | TSS strata fix in D04; documented | d04_h2_nested.py | none | yes | image HR with original strata 0.846 [0.678, 1.056] | no | none.
D29 | confirmed | silent-shifter counts margin-dependent | sensitivity | misc_verification.py | none | yes | margin 0.2: 29; 0.3: 74; 0.5: 169 (grade) | no | none.

## Pending entries, filled when MIL refits finish
D09, D10, D11, D12: see the end of this ledger.

## D09, D10, D11, D12 (MIL refits complete)
D09 | reproduced | ensemble read as one fit | report ensemble and single repeat; leave one site out | fast_ridge.py, d09_d11_ridge.py, mil_refits.py, mil_summary.py | test_fast_ridge, test_saved_folds | yes | ensemble 0.479; single-repeat mean 0.463; LOSO ridge pooled 0.512, MIL pooled 0.511 | no | 7 replicates only.
D10 | reproduced | intervals conditional | random partitions, site bootstrap refit, MIL seeds; ridge refit delta C | d09_d11_ridge.py, d10_unconditional_h2.py | none | yes | 0.410-0.539 -> ridge refit 0.251-0.535; MIL seeds 0.469-0.505 | lower limit | site bootstrap trains on fewer sites.
D11 | reproduced; audit proxy replaced | gate weak | 10,000 permutations with alpha reselected; 10 MIL runs | d09_d11_ridge.py | test_within_site_permutation | yes | null mean -0.058 SD 0.054, within site -0.120; p 0.0001; MIL perms mean -0.018 | gate replaced, H1 stands | MIL null has 10 runs. A prior retrospective run in runs/permutation_null_2026-11-05 agrees (not created here).

## D02 verdict (for later stages)
Pre-specified label: mixture (A3 misses in TCGA at p90 0.540 under the 95th percentile anchor; subset rule fires at 11.1 percent). Amended cortical anchor label: mostly tumor-intrinsic (median 0.083 and 0.115, p90 0.399 and 0.321, share above one half 0.075 and 0.073).
Working wording: "a bulk PT gene score that, in most tumors, reflects PT gene expression in tumor cells; benign kidney raises it in a minority of specimens and can dominate ALDOB and SLC34A1 individually; its survival, FAO, myeloid and image associations are not explained by measured benign nephron content."
Evidence lines: index gates pass; Spearman PT~index -0.039 and +0.038; HR 0.637 to 0.626; 8 of 10 genes above ambient; single-cell ratio predicts bulk ratio (0.96, 0.92); non-negativity bound exceeded in 98.7 and 99.1 percent; pathologist percent normal tracks the index and not PT, HR unchanged; NNLS gate failed; CTM on 7 slides only.
Not excluded: benign PT without distal nephron; composition of the FFPE DX block.
Tools for later stages: nephron_index.py (load_cohort, z_index, f_consensus, phenotype_flag), tumor_table_{TCGA,CPTAC}.csv (I_log, f_hat, f_cons, flag, corrected scores), bulk_io.py (whole-transcriptome cache), fast_ridge.py (fast ridge with nulls), firth_cox.py, cptac_io.load_omic (now log2 TPM by default; rna_scale="linear" for the old values).
Operational note: the machine had about 30 GB of swap in use during this stage. Two MIL processes at once slowed fits by 5 to 10 fold. Run one at a time.

D12 | reproduced 0.916 | shared trunk collinearity | independent ridge, independent MIL heads, shuffled label, random gene-set pairs | d12_coupling.py, mil_refits.py | none | yes | 0.916 -> ridge 0.846, MIL 0.870; control line predicts 0.88; shuffled label r 0.304 and 0.195 | YES: rule gives preserved for ridge (0.126), not interpretable for MIL (0.151); not specific to PT~FAO | one shuffled label only; 26 uncoupled pairs.
