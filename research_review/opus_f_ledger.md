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

# Stage 2 (Section IV.B) running ledger, started 2026-11-05 evening
Operating limits for this stage: 4 workers, one MIL process at most, new data under 1 GB, stop a task below 3 GB free.

## S2A third cohort (E-MTAB-1980), run 2026-11-05 20:25
Spec hash 2efacb55... written before outcomes were read. Clinical data: E-MTAB-1980 SDRF has no outcome; used cBioPortal ccrcc_utokyo_2013, cross-checked with Sato 2013 Supplementary Table 1 (0 substantive discrepancies; 2 case differences). Sex gate 101/101.
Primary: HR 0.670 (0.436, 1.029), n 99, 23 deaths, label "direction concordant, interval includes 1". Firth 0.695 (0.447, 1.038). TCGA same form 0.648, CPTAC 0.732. Pooled exploratory 0.659 (Wald 0.579, 0.750; HK 0.586, 0.740), tau2 0. Distal comparator 0.561 (0.357, 0.882); joint: not separable in E-MTAB and CPTAC, PT specific in TCGA. Random sets: PT at 5.65 percentile, not below 2.5, so not specific against random genes in this cohort. Index rho +0.020, no attenuation. PT~FAO 0.761, PT~myeloid -0.496.

## S2B site heterogeneity, run 2026-11-05 20:32
Within-site rho random effects: MIL 0.562 (HK 0.500, 0.618), PI 0.469 to 0.642, I2 0, tau2 0 (Q-profile upper 0.052), k 7. Ridge 0.528 (0.435, 0.611), PI 0.431 to 0.613. Labels: low heterogeneity; recovery expected at a new site. PT HR primary (site Cox with PT and fixed clinical LP), k 5: 0.620 (HK 0.489, 0.787), PI 0.480 to 0.802, I2 0, tau2 0 (upper 0.567). Labels: low; direction expected at a new site. One-stage: common HR 0.636 (0.544, 0.743) on 483, interaction LR p 0.284. Sensitivity with all covariates free, k 4: 0.479 (0.157, 1.461), I2 0.859 high, driven by CZ HR 0.131 on 17 deaths and 6 parameters.

## S2C module axes, run 2026-11-05 20:36
FAO stable and replicates: TCGA 0.725 (0.682, 0.769), CPTAC 0.745 (0.659, 0.815); beyond random sets in both. Myeloid: rule label no association in both (simultaneous U interval includes 0): TCGA -0.132 (-0.231, -0.034), sim (-0.303, 0.040); CPTAC -0.305 (-0.496, -0.099), sim (-0.651, 0.040). Below random range in both. KEY for hypoxia stage: PT~hif_target +0.508 and +0.453 is stable and replicates by the rule but is NOT beyond random gene sets (93.85 and 94.35 percentile); median random r 0.351 and 0.189. Same for angiogenesis, VEGF ligand, endothelial, glycolysis. CPTAC purity blocked (three routes failed).

## S2D flag and swap, run 2026-11-05 20:39
TCGA PT HR robust in all sets (0.637 to 0.635 flag out). H1 robust (MIL 0.479 to 0.446 flag out; ridge refit 0.448). Delta C robust. TCGA FAO and myeloid sensitive to flag: 0.725 to 0.773, -0.132 to -0.275, each outside the reference interval. CPTAC HR status changes without flagged tumors: 0.732 (0.496, 1.080) to 0.535 (0.348, 0.821), post hoc and not a replacement. CW-5591: not in the image cohort; all sets robust. Flagged tumors VHL nonsilent 1/24 vs 171/348, PBRM1 0/24 vs 153/348.

## S2E extras, run 2026-11-05 20:52
Protein: FAO r 0.622 (0.495, 0.727) replicated; myeloid 0.003 (-0.225, 0.236) on 5 of 13 proteins, not replicated. Within malignant cells: 6 of 7 positive excess; rule label not shown (SS_2017 excess about 0). 4-level grade and stage: robust in all cohorts. CDR: DSS 0.553 (0.461, 0.663), PFI 0.684 (0.586, 0.798), OS events agree 100 percent, robust.

## S2F texture of embedded tiles, spec 9562ebcd..., started 2026-11-05 evening
The stage 1 handoff called DX composition unmeasured because 7 slides were local; the external drive /Volumes/DATA with 197 slides is attached. CTM on the 1000 embedded tiles per slide, MD5 against GDC. Background job with checkpoints in s2f_slide_texture/tiles. CPU was too slow under memory pressure; MPS agrees (label agreement 1.0).

## S2F drive note, 2026-11-05 21:30
The external drive reads at 1 to 4 MB/s. An earlier run's drive_io_status.json records unresolved sustained-read stalls, and I did not read it before writing the spec. Amendment written before any share was read: MD5 stops after 10 slides, fixed random order after that, stop at 100 slides or 4 hours or a 15-minute slide or an I/O error. Report to the user: look at this drive; it holds personal files.

## S2F outcome, 2026-11-05 21:35
/Volumes/DATA left the system at about 21:29 during my read of TCGA-BP-4351 (TIFFReadRawTile got 0 bytes after about 5 minutes), then 187 instant missing-file failures. Not in ls /Volumes, diskutil or the USB listing; log show gave no cause. I did not try to remount. A terminal notification was sent to the user. 9 drive slides completed (MD5 match) plus 7 local GDC copies (MD5 match) gives 16 slides. Label: not determined, too few slides. Descriptive: 4 of 16 slides have at least 20 percent normal-texture tiles, up to 0.608; Spearman normal share with MIL image PT -0.292 (-0.838, 0.162), n 16, not representative.
Earlier in this stage I also ran a depth-limited find across the root of that drive by mistake while looking for slides, stopped after about 2 minutes. It read directory metadata only.

## Stage 2 close, 2026-11-05 evening
Deliverable: research_review/10_completed_analyses.tex and .pdf (build OK, undefined 0, missing_bib 0, overfull 0; check_report_numbers 0 missing). Triage: 9 run, 4 done in stage 1, 9 blocked, 10 not worth running. Registry rebuilt with build_claims.py; all stage 1 claim ids and values preserved. Stage 2 guards: 6 of 6 fail against their bug. Nothing committed. /Volumes/DATA was not mounted at close.

# Stage 3 (Section IV.C, Section VI) running ledger, started 2026-11-05 evening
Operating limits: 4 workers (the stage prompt fixes 4 under current swap, about 27 GB of 28.7 GB in use at start), one MIL process at most, new data under 1 GB, stop a task below 3 GB free. 12 GB free at start.

## S3 go or no-go, written before any conditional result (the user allowed this decision: "you can decide if its worth doing first")
Decision: worth doing, at reduced compute. Reasons: (1) Section VI of the master prompt requires the manuscript to say whether the question is testable, and it can only say that from a result; (2) a rule-based answer is useful in either direction, including a negative, since the stage 2 result that PT with HIF lies inside random gene sets already threatens the question; (3) every planned analysis is bulk RNA, public tables or ridge on saved mean embeddings, so no MIL fit, no external drive and little disk are needed. What I drop because it is not worth the memory under this swap load: any new MIL run. Tile-cluster vectors are run only if a fold-safe version fits within memory; otherwise recorded as not run.

## S3 retrieval and spec, 2026-11-05 evening
Gene lists retrieved from named sources with receipts (data/external/enrichr_hallmark, msigdb_cards, primary_texts, thorsson2018_panimmune, taylor2018_aneuploidy, xena_kirc_gistic, cbioportal_hypoxia). MSigDB card pages were public without a login, file downloads were not used. Parse catch: the card member table was read from the wrong column on first pass; the Table 2 cross-check found it. Winter trap: WINTER_HYPOXIA_METAGENE is the literature seed list; the derived genes are WINTER_HYPOXIA_UP. Buffa: card has 50 genes, paper says 51, ALDOA restored from Table 2. Blocked: Vuong 2026 Table S5 (1817-byte HTML page and a 297-byte XML error), so the SPP1 proxy uses main-text markers only. Gordan 2007 and Raval 2005: retrievable XML is abstract only. New for CPTAC: cBioPortal rcc_cptac_gdc has VHL calls and discrete copy number for all 110 clinical patients.
Spec written before any score was computed on any cohort: results/remediation_2026-11-05/hypoxia/SPEC_2026-11-05_S3.md.

## S3 Parts A and B, run 2026-11-05 evening
Gate passes in TCGA and CPTAC for hallmark_hypoxia (A1 0.110, 0.088; A2 0.902, 0.913; A3 0.948, 0.961; A4 100, 100; A5 0.498, 0.098). PT with hif_target sits at the 85.15 and 70.60 percentiles of expression-matched random sets, and at 42.95 and 40.70 when SD is matched too; Hallmark is below random in both. Random genes have mean pairwise r 0.281 in TCGA, 0.099 in CPTAC, 0.005 in E-MTAB-1980: a global factor exists in the RNA-seq cohorts. Hallmark correlates 0.857 with G in TCGA. Published cBioPortal scores agree poorly with gene-list scores (Spearman 0.314, 0.105, 0.423), to be diagnosed. Flag exclusion moves PT with hif_target to 0.385 and 0.154 and Hallmark in CPTAC to -0.218; the flag is defined on CA9 and NDUFA4L2, so part of this is mechanical for hif_target.

## S3 Parts C, D, E, F, run 2026-11-05 evening
Immune limb by rule: SUPPORTED (hallmark with myeloid: TCGA partial r 0.495, 0.352 to 0.547, R-P 0.380 to 0.426; CPTAC 0.627, 0.471 to 0.739, R-P 0.387 to 0.511; R-PC beyond in both). Hallmark with immune module INDETERMINATE. Discordant qualifier written into the spec in advance: Thorsson leukocyte fraction partial r -0.129, inside R-P. Morphology limb by rule: SUPPORTED (T1 0.328, T2 0.328; R-P q975 0.287, 0.293; R-PC percentile 100; permutation q 0.001; shuffled-label mean T2 -0.018 and -0.028). Excess of T2 over R-P median 0.066 with site interval -0.045 to 0.107, so random gene scores reach T2 0.262. T3 with composition covariates 0.165. Among secondaries, immotion_angio has T2 0.484 and excess 0.256; hif_target and vegf INDETERMINATE; Buffa, Winter, Ragnum EXCLUDED.
Parts E, F (exploratory): VHL and copy number terms add R2 0.041 to Hallmark in TCGA, none with q below 0.05. RNA-to-protein replicated for all 7 scores, but protein PT with protein HIF r 0.134 (-0.085, 0.317), inside random. E-MTAB HIF-alpha IHC field is + in all 101, so it cannot be analyzed. EPAS1 mRNA with PT +0.437, +0.425, +0.466; HIF1A -0.022, -0.304, -0.460.
Verdict from the rule so far: gate passes and both limbs decided, so FEASIBLE_NOW. To check: implementation, flagged-excluded labels promised by the spec, and what G is.

## S3 survival, flag labels, post hoc, tile clusters, run 2026-11-05 evening
Survival: TCGA Hallmark HR given PT 1.013 (0.864, 1.189), delta C -0.0037 (-0.0237, 0.0048); interaction HR 0.834, q 0.0517, so no by the rule. CPTAC HR 1.778 with 4.2 deaths per parameter, random median 1.576. E-MTAB 1.032. Reading: no added discrimination.
Flag labels (exploratory): immune stays SUPPORTED; morphology for Hallmark becomes EXCLUDED (T2 0.259, R-P q975 0.284, percentile 75.55). immotion_angio stays SUPPORTED. Verdict rule gives FEASIBLE_NOW in both sets because both limbs stay decided.
Post hoc: G is partly TPM composition (top-100 share rho -0.821; coherence 0.226 to 0.087 in TCGA, 0.079 to 0.043 in CPTAC). Published scores agree after G removal (0.314 to 0.785, 0.105 to 0.631, 0.423 to 0.606). Hallmark rank among 50 Hallmark sets: myeloid 4, 5, 10; images 11; specific against curated sets: no. Tumor-dominant Hallmark genes are inside random for myeloid and images, non-tumor-dominant are beyond it. PT HR robust to G (0.608); with renormalized G 0.543, rule reads sensitive, in the direction of a stronger HR. PT with myeloid given G -0.272 (-0.362, -0.182). HIF1A protein in 4 of 110, EPAS1 in 26 of 110.
Tile clusters: fold-safe run done; PT recovery from shares is poor (alpha at grid top in all folds, mean within-fold rho well below mean embeddings), so not informative for the limb.
Verdict from the rule: FEASIBLE_NOW, role additional_result. Next: claims, figures, reports 11 and 12.

## Stage 3 close, 2026-11-05 evening
Deliverables: research_review/11_hypoxia_feasibility.tex and .pdf, research_review/12_hypoxia_analysis_plan.tex and .pdf (both build OK, undefined 0, missing_bib 0, overfull 0; check_report_numbers 0 missing). Verdict from the written rule: FEASIBLE_NOW for hypoxia-associated expression; NOT_CURRENTLY_TESTABLE for low oxygen, fixed in advance. Role from the rule: additional_result. Stage 3 guards: 9 of 9 fail against their bug. Independent recomputation agrees (crosscheck.json). Nothing committed; protected paths unmodified; /Volumes/DATA not read; no MIL fit. Paths written: results/remediation_2026-11-05/hypoxia/, data/external/{enrichr_hallmark,msigdb_cards,primary_texts,thorsson2018_panimmune,taylor2018_aneuploidy,xena_kirc_gistic,cbioportal_hypoxia,vuong2026_supp}_2026-11-05/, ccrcc_analysis/remediation/s3*, build_claims.py, tests/conftest.py, tests/test_stage3.py, research_review/08b_opus_f_references.bib, claims_registry.csv, figures report_11 and report_12.

# Stage 4 (independent check adjudication, manifest), 2026-11-05 evening
Operating limits: 4 workers, one MIL process at most (none run), new data under 1 GB (5 MB used), stop below 3 GB free (12 GB free). The user allowed deciding first whether the work is worth doing. Decision: the adjudication and the manifest are worth doing, since the check found label-level issues that reach the machine-readable files, and report 13 is the required record. No MIL refit is needed for any of it.

## S4 spec and estimator fixes
Spec written before results: results/remediation_2026-11-05/s4_adjudication/SPEC_2026-11-05_S4.md, SHA-256 2a4d6142... Code snapshot taken before edits: code_snapshot_before_stage4.csv.
D1 fixed: i_squared_q in meta_re. Rule on Q-based I2: covariates-free site HR 0.859 high becomes 0.716 moderate; Firth 0.826 becomes 0.689 moderate. Primary labels stay low (MIL 0, ridge 0.032, HR 0.116).
D2 fixed: ci_hk_trunc in meta_re, multiplier floored at 1. MIL 0.474 to 0.638; pooled PT 0.495 to 0.876; pooled distal 0.495 to 0.945; without CZ, free covariates 0.435 to 1.004 (now includes 1), primary 0.497 to 0.847. Generalization labels unchanged. Recomputation of all saved rows: difference 0.0. First pass stopped at the 1e-9 gate because read_csv moved the last bit of inputs and the REML search; parser matched to each original script, tolerance not changed.

## S4 adjudication
D3 documented: rule flags stay, TCGA HR 1.013 null, specific means below random (median 1.054), qualifier in verdict_qualified.json. D4 documented, correction to the check: SUPPORTED branch never reads the excess, so the 0.107 is not why it is SUPPORTED. D5 documented, correction to the check: within 0.02 in TCGA are IL-2/STAT5, complement, cholesterol; apoptosis just outside. D6 documented with P12: FEASIBLE_NOW for 3 of 7 (Ragnum negative on both limbs), PARTIALLY_TESTABLE for 4. D7 documented with P11: 38 of 50 Hallmark sets pass, read as selects among curated sets; A1, A2, A3, A5 pass in 100 and 97 percent of R-P sets, read as not separating from random, so only A4 does. D8 fixed in report 11. D9 fixed: replay 40 of 40 columns, largest difference 0.0, labels identical; write_readme now records a code hash. D10 fixed: stage 2 percentiles matched on size only, marked superseded where stage 3 has a counterpart. D11 documented with P13: r at least 0.9986, T2 0.232 to 0.255, reads material. D12 documented with P14: Hallmark interaction with spline PT 0.857 (0.735, 0.999), q 0.085.
Further: report 09 null mean rounded to -0.057 (was -0.058). s3_common.matched_pt reported tolerance 0.05 when all 200 sets were found at 0.03; reporting fixed, no effect on drawn sets, old CSV columns left as written.

## Stage 4 close
Deliverables: research_review/13_reproducibility_manifest.tex and .pdf; reports 09, 10, 11 rebuilt; claims_registry.csv rebuilt with stage4(); s4_manifest/. Nothing committed. Protected paths not edited. No MIL fit. /Volumes/DATA not read.

# Stage 5 (population controls), 2026-11-06
Limits: no git action, /Volumes/DATA not read, no MIL or image refit, 4 workers, RSS under 4 GB (swap about 31.4 of 32 GB), stop below 3 GB free, downloads under 200 MB with receipts, new outputs only under results/remediation_2026-11-06/.

## S5 spec
Written 2026-11-06 03:39:09 EST before any stage 5 quantity was computed: results/remediation_2026-11-06/s5_population_controls/SPEC_2026-11-06_S5.md, SHA-256 36da64004e1409d9f34ce9ef6a92217d0ace08c67c2dad8c98711d9e25402c6f.

## S5 results, 2026-11-06
S5-A: gate reproduced 33 saved rows (726 values, largest difference 1.4e-14). FAO above random: r 0.725, 0.745 against R-E q975 0.597, 0.640; percentiles 100.00, 99.60; R-ES 99.95, 99.95. Myeloid below random: r -0.132, -0.305 against R-E q025 0.163, -0.107; percentiles 0.00, 0.00; R-ES 0.05, 0.20. Simultaneous-interval labels unchanged (FAO stable, replicates; myeloid no association). Given G: FAO 99.90, 99.50, beyond; myeloid 11.20, 6.00, inside. E-MTAB-1980, descriptive: FAO 99.95; myeloid 2.85, inside R-E.
S5-B CPTAC: counts 103 and 7 verified; R is 97 patients, 20 deaths; RF is 95, 20. HR rebuilt 0.588 (0.393, 0.881), all-tumor z 0.586 (0.390, 0.881), both sensitive by status against 0.732 (0.496, 1.080). Firth 0.587, 0.585. Protein 0.513, 0.514. HIF and glycolysis correlations sensitive. Comparator marginal 0.617 (0.371, 1.026), joint PT 0.581, comparator 1.018, not separable. RF rebuilt joint label reads specific at upper limit 0.9998 and all-tumor z not separable at 1.0016: not meaningful. Not a pre-specified replication; user decides primary. Normals: 2 of 75 paired with annotated tumors; the normal with histological evidence of tumor was not checked (no local table).
S5-B TCGA: Ricketts Table S1 retrieved through route 1 (PMC open data bucket, MD5 matches listing); 843 rows, 488 ccRCC. Join: 485 listed ccRCC, 15 ChRCC, 33 absent. HR 0.646 (0.555, 0.752), 445, 150; no purity 0.661 (0.569, 0.767), 476, 156; all robust. 30 flagged: 10 ccRCC, 11 ChRCC, 9 absent; TCGA-CW-5591 is listed ccRCC. I did not run the PMC proof-of-work page.
S5-C: filter keeps 64 of 137 (26 DCT, 11 CNT, 11 IC-A, 7 PC, 6 TAL, 3 IC-PC); measured 64, 62, 60. Marginal 0.793 (0.653, 0.962), 0.594 (0.293, 1.205), 0.515 (0.276, 0.962). Joint labels unchanged in every cohort, as stated before the run. Random percentiles filtered 0.35, 0.85, 0.80; PT 0.00, 5.95, 5.65. Podo never reaches 20 cells; one kept gene, CMYA5, has a below-threshold Podo mean above its table value.
S5-D: gates reproduced 56 values. Elements changed: A3 and subset in TCGA without flagged tumors (0.134, 0.420; 0.078). None in CPTAC. Verdict of record stays mixture; no label derived. CPTAC spline R2 is numerically unstable (-1.438, -85.474, -2869.711).
Tests: test_stage5.py 25 passed; 10 of 10 guards fail against their bug; full suite 216 passed. Claims: 322 rows added, 13,368 earlier rows unchanged. Report 14 built OK, 9 pages, undefined 0, missing_bib 0, overfull 0; check_report_numbers 0 missing. Nothing committed; /Volumes/DATA not read; no MIL.
