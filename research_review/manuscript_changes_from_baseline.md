# Changes from the baseline in manuscript_revised.tex

Baseline: `research_review/baseline_manuscript/manuscript_baseline.tex` (unedited; hashes checked against `SHA256SUMS`).
Revision: `research_review/manuscript_revised.tex`, built to `manuscript_revised.pdf` (24 pages; abstract 294 words by a whitespace count of the source and 300 in the PDF text, where symbols split).
Number check: `research_review/claim_maps/manuscript_revised.csv` has 543 rows, each read from its output file and checked against the printed rounding.
Review: three independent reviewers read the write-ups. Every decision on their findings is in `research_review/phase3_revision_log.md`, and stage 5 changes are in its last section and in the last part of this file.

"Decision N" means item N under "How to state the results" in `phase3_brief.md`. "Stage 4" means an entry in `manuscript_impacts` of `phase2b_returns/stage4_adjudication.json`. IDs such as STAT-01, F01 and PR-01 are review findings. Section numbers are those of the revised manuscript.

## Whole document

| Section | Change | Reason |
|---|---|---|
| Bibliography | Changed to `publication/references_revised.bib`, plus one verified addition in `references_extra_manuscript_revised.bib`. 57 keys are cited. References are set at footnote size, with author lists cut to three names. | Brief; F22 needed Lawrentschuk 2005. |
| Layout | `\floatpagefraction` raised to 0.86, the `\clearpage` after the keywords removed, and `\FloatBarrier` before the Discussion removed. | Length. |
| Tables | Baseline Table 3 (discrimination) removed. Tables are now 1 cohorts and 2 admixture, because the eight distinctions moved to Supplementary Table S11 at stage 5. The RNA PT Delta C moved into the text. | Length. Figure 4b shows the same four intervals. |
| Supplement | Every "supporting material", "supporting analyses" and "study record" phrase became a specific Supplementary Table or Figure from the fixed numbering. All 13 tables and 8 figures are cited. | Brief; baseline notes, open issue 2. |
| Terms | "read" as a copula became "classed" or "labeled". Spelling set to American forms. | PR-25, PR-29. |

## Abstract

| Section | Change | Reason |
|---|---|---|
| Methods | E-MTAB-1980 added. CPTAC now states 7 of 110 annotated non-clear-cell by the source. | Decision 2; F01. |
| Results | External estimates on all patients share "directionally consistent but imprecise". The post hoc estimate on source-labeled clear-cell CPTAC tumors sits beside them. | Decision 2; stage 5, coordinator decision A. |
| Results | Specificity sentence added, with the comparator named as a PanglaoDB list, true on both CPTAC populations. | Decision 3; F04; stage 5, decision G. |
| Results | "the pre-specified admixture rule returned mixture" added, with its dependence on 30 flagged TCGA tumors. | Decision 1; stage 5, decision D. |
| Results | MIL and ridge now carry the ridge refit interval. The paired interval moved out at stage 5 to fit the word limit and stays in Results 3.5. | PR-03; word limit. |
| Results | Image PT beyond RNA PT, labeled post hoc. The RNA PT and image PT gains over clinical variables moved out at stage 5 to fit the word limit and stay in Results 3.7. | PR-03, STAT-04; word limit. |
| Results | Hypoxia sentence restricted to TCGA, with no oxygen measure. | Decision 13; STAT-08. |
| Conclusions | "morphological mechanism conclusively" became "morphological basis". Unverified embedded weights added. | Decision 18; PR-03. |
| Length | Removed: RNA targets fixed before image evaluation, the malignant-cell sentence, and the index-separation clause. All remain in Methods and Results. | Word limit. |

## 1 Introduction

| Section | Change | Reason |
|---|---|---|
| Paragraph 1 | Transporter and gluconeogenesis attribution to Wettersten removed; grade-dependent change kept, with FBP1 cited to Li 2014. | F13. |
| Paragraph 4 | Myeloid and adenosine prediction replaced: angiogenesis is predicted, and a TCGA meeting abstract reported little recovery of the other two. | F07. |
| Paragraph 5 | Hypoxia rationale added from HIF-alpha isoform pattern and 14q status, then the additional result. | PR-12, F16; decision 13. |

## 2 Materials and Methods

| Section | Change | Reason |
|---|---|---|
| 2.1 | E-MTAB-1980 added, with clinical data checked against the original report. | Stage 4. |
| 2.1 | TCGA-KIRC reclassification (488 of 537 kept on re-review) and CPTAC annotation (7 of 110, all in the survival model, 1 death) stated. Both populations are reported, post hoc for the source-labeled ones. | F01, F05; stage 5, decisions A, B. |
| 2.1 | Six normal-kidney samples from five people. | F27. |
| 2.1 | Timing sentence rewritten: each specification states what had already been seen. Seeds, partitions, refits, permutations, identical cases and nested contrasts named as post hoc. | STAT-01, STAT-04, PR-02. |
| 2.1 | E-MTAB-1980 not untouched: Khalil and Hamdan reported a related score in the same three cohorts and pooled CPTAC-3 and E-MTAB-1980. | Decision 2, corrected by STAT-13, F12, PR-09. |
| Table 1 | Rows added for TCGA no-purity, E-MTAB-1980 RNA and survival, TCGA on the published list, and CPTAC labeled clear-cell. Reasons added for each drop. | Stage 4; PR-17; stage 5. |
| 2.2 | E-MTAB-1980 probe rule. Comparator named as the PanglaoDB list, not restricted to distal expression. Table S3 gives lists or their named sources. | Stage 4; F04, PR-21. |
| 2.2 | Proxy sentence rewritten to the required wording. | Decision 14. |
| 2.3 | Cortex-rich anchor defined; cortical anchor labeled post hoc. Table S2 cited for thresholds and verdict. | PR-13; stage 4. |
| 2.4 | Encoder sentences rewritten: overlap probable and unverifiable, no pinned revision. Slide eligibility, saturation mask, no recorded stain normalization, scanner not analyzed. | Decision 15; PR-19. |
| 2.5 | New paragraph on site random effects. The multiplier floor and Q-based I squared stated as post hoc corrections. | Stage 4; STAT-05. |
| 2.5 | Renal-texture classification and the 60-slide rule added. | Decision 12. |
| 2.6 | OS definition, treatment and accrual stated as not analyzed, follow-up, Schoenfeld results, power and events per parameter. | PR-18. |
| 2.6 | DSS, PFI, four-level grade and stage, specificity rule, exploratory pooling. | Decisions 2, 3, 4. |
| 2.7 (new) | Random gene-set controls on expression-matched sets, with the rule fixed for FAO and myeloid. Curated controls, global factor, multiplicity, flag definition, robust rule, malignant-cell test. | STAT-03, F08, PR-01; decisions 5, 6, 8. |
| 2.8 (new) | Hypoxia specification, scoped to what was already known. Seven scores, gate, limbs, T2 and T3, oxygen fixed as not testable. | STAT-01, PR-02; decision 13. |

## 3 Results

| Section | Change | Reason |
|---|---|---|
| 3.1 | DSS, PFI, four-level grade and stage, and missing-purity comparison added. | Decision 4; PR-17. |
| 3.2 (new) | Split out of 3.1. Global factor first, with both random-set families named. PT HR classed robust and sensitive with the renormalized factor. | PR-12, STAT-02, STAT-20; decision 6. |
| 3.2 | FAO above the expression-matched range in both cohorts and given the global factor, with alternatives; PT-FAO attenuation stated. Size-matched qualifier and indirect comparison removed. | STAT-02, STAT-03, F15, PR-06; stage 5, decision E. |
| 3.2 | Myeloid rule label with post hoc qualifiers: below the expression-matched range unconditionally, inside it given the global factor. E-MTAB-1980 labeled a pre-specified secondary. | Decision 9; STAT-18, STAT-21; stage 5, decision F. |
| 3.2 | HIF and glycolysis inside random sets; amplitude values moved to Table S6. | Decisions 6, 7; PR-14. |
| 3.3 | E-MTAB-1980 index values added. Patient bootstrap intervals named. | Stage 4; STAT-09. |
| 3.3, Table 2 | Verdict of record stated. Tumors above one half described as mostly low-PT, with lowest-tertile and flagged counts. The two deciding elements change without 30 flagged TCGA tumors, post hoc, with no label derived. | Decision 1; F03; stage 5, decision D. |
| 3.4 | ALDOB detection, PT-A as a reference of convenience, gene-wise correspondence scoped. | F09, F18. |
| 3.4 | Upper end of the attributable-share range corrected from 0.40 to 0.39. | STAT-15. |
| 3.5 | Paired interval named. Random 10-gene reference added. Most recoverable of the predefined targets only. | STAT-09, PR-04; decision 11. |
| 3.5 | Site summaries with floored intervals, prediction intervals conditional on tau squared of 0, and Q-profile limits. | Decision 10; STAT-11. |
| 3.6 | Identical-case comparison labeled post hoc, with conditional intervals named. Slide composition added. | STAT-04, STAT-09; decision 12. |
| 3.7 | Delta C contrasts labeled post hoc, with intervals named; RNA PT value moved into text. | STAT-04, STAT-09. |
| 3.8 (new) | External estimates on all patients and on labeled clear-cell tumors, unadjusted E-MTAB-1980, protein, exploratory pooling on all patients. | Decision 2; PR-19; stage 5, decision A. |
| 3.8 | Specificity: comparator composition, the comparator by CPTAC population, the filtered comparator and its relation to the index, joint models with their form and n, random-set percentiles for PT in CPTAC and E-MTAB-1980. | Decision 3; F04, STAT-19, STAT-20, PR-07; stage 5, decision G. |
| 3.8 | Site heterogeneity classed low, not none; interaction P tied to five sites; moderate class stated, with its origin moved to the supplement. | STAT-05, STAT-10, STAT-16. |
| 3.8 | Flagged tumors: low expression, not absent; review wording; overlap with source annotation; cross-tabulation against the published table; a screen and not a diagnosis; the one VHL call is the possible swap. | Decision 5; F02, F11, F26; stage 5, decision C. |
| 3.9 (new) | Hypoxia subsection with Figure 6. Limb outcomes stated; gate calibration; ranks read by the fixed reading; cell source unresolved; survival; oxygen stated separately. | Decision 13; STAT-06, STAT-07, STAT-22, F10, F17, PR-05, PR-08, PR-21. |

## 4 Discussion

| Section | Change | Reason |
|---|---|---|
| Opening | Sentence added on external cohorts and specificity. | Decision 3. |
| 4.1 | External estimates compared with Tissue Memory Score values, on overlapping cohorts. Benign renal content named as an alternative; "retained renal tubular identity" removed. | Decision 2; F04, F12. |
| 4.1 | HIF and glycolysis caution rebuilt on FAO, the comparator and proxy overlap, with the comparator clause limited to E-MTAB-1980 and all CPTAC patients. Hakimi cited for transcript against flux. | Decisions 6, 7; F13; stage 5, decisions E, G. |
| 4.2 | "in line with the verdict of mixture" added, with its dependence on 30 flagged TCGA tumors. | Decision 1; stage 5, decision D. |
| 4.3 | Random-score implication, IMmotion150 as the robust result beyond PT, Hallmark rank and dependence on flagged tumors. | PR-04; stage 4. |
| 4.4 (new) | Hypoxia Discussion covering each item of master prompt Section VI. Origin of the question stated, including that the first correlation failed calibration; 14q and isoform variation. | Decision 13; F16. |
| 4.4 | Competing Vuong result disclosed; Ragnum described fairly; opposition with HIF and FAO claim removed; tumor size, necrosis cap and CPTAC ischemia added; falsification criterion defined; tracer limits in primary tumors added. | F06, F19, F20, F22, F23, STAT-12, F14, PR-11. |
| 4.5 | Encoder paragraph: transductive exposure against downstream supervised leakage; not external. Stacked concessions split. | Decision 15; PR-24. |
| 4.6 | Added: both CPTAC populations and the post hoc status of the second, the verdict's dependence, FAO on random sets as a weak null, conditional prediction intervals, shared donors and the P floor, calibration and subgroup gaps, flag composition, primary-score choice. | F01, F18, STAT-11, PR-10, PR-19. |

## 5 Conclusions and back matter

| Section | Change | Reason |
|---|---|---|
| Conclusions | External RNA direction on all patients, the post hoc CPTAC estimate on labeled tumors, and specificity added. Hypoxia restricted to TCGA with intervals that allow small effects. | Decisions 2, 3; STAT-08; stage 5, decision A. |
| Data availability | E-MTAB-1980, cBioPortal and receipted tables added. The public repository head lacks these analyses and has the linear-scale default; a versioned release is required before submission. | Decision 16; PR-14. |
| Declarations | Unchanged. You must supply these details. No AI-use statement was invented; see the log. | Decision 17; PR-15, PR-16. |
| Acknowledgments | E-MTAB-1980 added. | New cohort. |
| Supplementary Materials | Replaced with a one-sentence description of the actual supplement. | Brief; length. |

## Figures

| Section | Change | Reason |
|---|---|---|
| Figures 1 to 4 | Captions gain a plain data source and name the comparator list. Figures 2 and 4 keep their images and print smaller. Figure 1 adds numbers at risk under panel a, and Figure 3 moves one annotation in panel b; both are redrawn from the same tables into `figures/manuscript_revised/`, and `publication/figures/` is untouched. | Brief; coordinator, stage 5 tasks 4b and 4c; length. |
| Figure 5 (new) | External molecular comparison and site consistency, from `s2a_third_cohort/`, `s4_adjudication/` and `s2b_site_heterogeneity/`, with a labeled post hoc row for PT on clear-cell CPTAC tumors in panel a. Fisher z intervals in panel e computed for plotting only. | Brief; stage 5, task 4a. |
| Figure 6 (new) | Hypoxia conditional on PT, from `hypoxia/` outputs. True minus signs in tick labels at revision. | Brief; PR-27. |

Script: `figures/scripts/manuscript_revised_figures.py`.

## Baseline statements the outputs contradict

| Section | Change | Reason |
|---|---|---|
| Results, line 106; Discussion, line 212 | Positive HIF-target and glycolysis correlations were a contrast to an expected inverse pattern and a caution. | They lie inside expression-matched random sets (85.15, 70.60; glycolysis 58.15, 38.60), HIF targets have no protein counterpart (0.134), and they fall without flagged tumors (0.385, 0.154). |
| Results, line 106 | "Correlations with myeloid inflammation were negative." | The simultaneous-interval rule returns no association in both cohorts (-0.303 to 0.040; -0.651 to 0.040). |
| Results, line 106 | Amplitude values 0.029 and 0.247 sat beside 10-gene correlations. | They come from the 11-gene score with FBP1 in 518 tumors, also adjusted for infiltration, grade, stage, age and sex. |
| Results, line 102 | The marginal distal HR was said to show the association "was not specific to this PT panel". | The TCGA joint model favors PT (0.680; comparator 0.901). Specificity is not established outside TCGA, on a weak comparator. |
| Results (baseline text) | Attributable shares "ranged from 0.21 to 0.40". | 0.394771 prints as 0.39. Found in review (STAT-15). |
| Line 251 | "The existing supplementary information is supplied unchanged." | No supplement with this numbering existed. |
| Lines 240 to 242 | The data statement left the release status open. | The public repository head lacks these analyses and has the CPTAC linear-scale default. |

## For your review

| Section | Change | Reason |
|---|---|---|
| CPTAC population | Both estimates are printed: 0.732 on all patients and 0.588 on the 103 labeled tumors, post hoc. The wording holds whichever you name primary. | Your decision; the project status report states the recommendation written before the run and what changes under each choice. |
| Tabulations | Table 2 counts, comparator composition, donor-mean ratios and Table S1 characteristics are read from saved tables with no model fitted. | They sit at the edge of "no new statistics". Strike them if you read that limit more strictly. |
| Multi-output MIL (0.487) and fold sizes (88 to 139) | Not in the main text. | Check that the supplement carries them if you want them kept. |
| Figure 5a | Uses the no-purity TCGA estimate (0.648, 518 patients) so all three cohorts share one form. The main-text TCGA HR stays 0.637. | Stated in the caption. |

## Stage 5 integration

| Section | Change | Reason |
|---|---|---|
| Whole document | Tightened from 26 to 24 pages: about 228 words of net cuts after the stage 5 additions, Figures 1 to 4 and 6 printed smaller, reference author lists cut to three names. | Coordinator, stage 5 task 2. |
| Moved to the supplement | MIL architecture and training settings; simulated-mixture draw count and detection definition; the statement that the moderate site class replaced an earlier high value; the eight-distinctions table. | Already in, or added to, the supplement. No disclosure left both documents. |
| Now only in the supplement | Anchor-corrected FAO ranges and low-index PT-FAO; TPM coherence values; Schoenfeld P values; PT with FBP1 HR; spline-index HR; Firth values; whole-site and refit Delta C values; four-criteria proportions; nested stacking and residual correlation values; ranks of named inflammatory sets. | Already in Tables S4, S5, S6, S9 or the Supplementary Methods. |
| Removed from the main text | Sentences on "was not computed", the indirect VEGF comparison, and the size-matched qualifier, because stage 5 ran these analyses. Also Discussion sentences that repeated Results: the ridge against MIL reading, IMmotion150 and Hallmark ranks in 4.3, the second-axis composition sentence in 4.4, and four caption sentences. | Stage 5; length. |
| 3.1 | TCGA estimate on the published list, 0.646, classed robust; 0.637 stays the TCGA estimate. | Stage 5, decision B. |
