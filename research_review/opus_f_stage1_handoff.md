# opus_f stage 1 handoff (extracted from the workflow journal)

## Handoff
Start from research_review/opus_f_ledger.md and claims_registry.csv.

Six things change later work:
1. CPTAC RNA is now log2(TPM+1) by default in cptac_io.load_omic; pass rna_scale="linear" only to reproduce old values. The artifacts/ files for CPTAC still hold the old linear values; use d30_rerun/. This reverses the audit's 'CPTAC does not replicate angiogenesis' and raises CPTAC PT~HIF to +0.453, which matters for the hypoxia stage.
2. The CPTAC adjusted PT HR is 0.732 (0.496, 1.080); do not cite 0.586 or p 0.046.
3. The glycolysis 7/7 result and any per-gene rewiring count should not be reported as findings.
4. Treat the PT axis with the reworded claim in d02_verdict. Carry the phenotype flag (30 TCGA, 8 CPTAC; adjusted HR 2.97 in TCGA) as a sensitivity analysis, and note the possible TCGA-CW-5591 tumor/normal swap. Neither was reviewed by pathology.
5. Adjacent normals in TCGA are bimodal (cortex-like and medulla-like); use nephron_index.cortical_normals when anchoring to normal tissue.
6. Reusable tools: nephron_index.py, tumor_table_{TCGA,CPTAC}.csv, bulk_io.py, fast_ridge.py (permutation null in seconds), firth_cox.py, mil_refits.py (executed source; exact refit verified).

Operations: the machine ran with about 30 GB of swap in use, and two MIL processes at once slowed fits 5 to 10 fold, so run one at a time. Nothing was committed. results/hne_pt_morphology/runs/permutation_null_2026-11-05/ and results/manuscript_2026-11-05/ were not written by this stage. The first is a 500-seed ridge null that agrees with mine.

## Blockers
- D05: encoder weights (about 1.2 GB) exceed the 200 MB download limit. Remedy: re-embed about 20 slides at revision 2ae989a9c40cffaa27f0a6cb29cc94d1d6f9a5fd and compare per-tile cosine with stored vectors.
- D06: no image cohort outside the encoder's pretraining corpus is available locally.
- Primary H2 with exact-slide purity remains blocked: no validated slide purity exists, and reviewer annotations are empty (0 features in 25 files).
- DX block composition is unmeasured apart from 7 exploratory CTM slides; only 7 of 25 packet slides have local pixels.
- MSigDB gene sets redirect to a login, and no email may be sent, so PanglaoDB through Enrichr was used for the independent PT set.
- NNLS deconvolution failed its validation gate. BayesPrism was not installed in this stage, as instructed.

## D02 verdict
Pre-specified label: a mixture. Numerically, mostly tumor-intrinsic at the population level with a benign-admixed minority of about 5 to 11 percent of specimens. The amended cortical anchor labels it mostly tumor-intrinsic. Mostly benign admixture is not supported. Not separable does not apply, since the validity gates pass.

Evidence:
(a) The frozen 16-gene index is valid: AUC 0.989 TCGA and 0.999 CPTAC, detection limit 0.5 percent, sub-index mean Spearman 0.41 and 0.38. PT~index Spearman is -0.039 (-0.125, 0.050) and +0.038 (-0.156, 0.216). Out-of-bag R2 upper bounds are 0.063 and 0.165. Log-HR attenuation is -3.8 percent (HR 0.637 to 0.626). The FAO, myeloid and image associations persist conditional on the index. Detectable effect: added half-normal admixture SD 0.005 in TCGA (0.8 percent of PT variance) or SD 0.02 in CPTAC (7.3 percent) would have exceeded the observed Spearman upper bound.
(b) Pathologist percent normal (91.2 percent zeros, coarse, truncated by TCGA tissue selection, frozen sections flanking the RNA tissue, not the DX block) tracks the index (Spearman 0.214 TOP, 0.281 BOTTOM) but barely tracks PT (0.072, 0.075), and the HR is unchanged. Exploratory because of the disclosed coordinator probe.
(c) Eight of 10 PT genes exceed the same-sample ambient level; malignant-to-benign ratios predict bulk ratios (Spearman 0.96, 0.92). Malignant scores differ between patients, at n=7.
(d) The median tumor would need benign fraction 0.21 and 0.18 to supply its PT TPM; nephron genes bound it at 0.0002 and 0.00004.
(e) NNLS failed its validation gate (benign PT Spearman 0.739) and is not used.
(f) No CTM output existed; the first run covers 7 slides, descriptive only.

What this cannot show: benign PT without distal nephron is invisible to the index; FFPE DX block composition is unmeasured, so the image model could still read benign tissue on that block; f is an RNA fraction; a benign term can dominate ALDOB and SLC34A1 in individual tumors; pre-specified A3 misses in TCGA (p90 0.540), and the subset rule fires at 11.1 percent under the 95th percentile anchor.

Reworded claim: a bulk PT gene score that, in most tumors, reflects PT gene expression in tumor cells; benign kidney raises it in a minority of specimens and can dominate ALDOB and SLC34A1 individually; its survival, FAO, myeloid and image associations are not explained by measured benign nephron content.

## New output dirs
- results/remediation_2026-11-05/_cache
- results/remediation_2026-11-05/d01_scrna_reference
- results/remediation_2026-11-05/d02_scrna_tables
- results/remediation_2026-11-05/d02_verdict
- results/remediation_2026-11-05/d02a_nephron_index
- results/remediation_2026-11-05/d02b_gdc_slides_raw
- results/remediation_2026-11-05/d02b_slide_records
- results/remediation_2026-11-05/d02c_scrna_pt
- results/remediation_2026-11-05/d02e_nnls
- results/remediation_2026-11-05/d02f_ctm_audit
- results/remediation_2026-11-05/d04_h2_nested
- results/remediation_2026-11-05/d07_cptac
- results/remediation_2026-11-05/d08_network
- results/remediation_2026-11-05/d09_d11_mil_refits
- results/remediation_2026-11-05/d09_d11_ridge
- results/remediation_2026-11-05/d12_coupling
- results/remediation_2026-11-05/d14_pt_definitions
- results/remediation_2026-11-05/d15_module_axes
- results/remediation_2026-11-05/d16_two_axis
- results/remediation_2026-11-05/d17_regenerated
- results/remediation_2026-11-05/d18_buttner
- results/remediation_2026-11-05/d19_module_coordination
- results/remediation_2026-11-05/d20_purity_models
- results/remediation_2026-11-05/d22_tests
- results/remediation_2026-11-05/d23_run_manifest
- results/remediation_2026-11-05/d30_rerun
- results/remediation_2026-11-05/misc_verification
