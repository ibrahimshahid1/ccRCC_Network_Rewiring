# Phase 3 revision log

Role: `opus_w`, reviser. Run dated 5 November 2026 as the task states; the machine clock had passed into 6 November. Nothing was committed. HEAD is `e9af89c`.

This log records a decision on each of the 85 review findings (25 statistics, 27 biology, 33 journal), what was checked, and what remains open. "Applied" means the text now says what the finding asked, after the evidence was checked. "Partly applied" means the wording was corrected or the gap disclosed, and the remainder could not be done, usually because this phase adds no analyses. "Rejected" means not applied, with the reason given.

## Read this first

1. **The 0.732 population is the largest open question, and it is yours to decide.** All CPTAC estimates, including the abstract's 0.732, include 7 of 110 tumors that Clark 2019 annotated as non-ccRCC and excluded from its ccRCC cohort. Six of the 8 tumors flagged post hoc are among those 7. This is now disclosed in the abstract, Methods, Table 1, Results, Limitations and Tables S8 and S13. No estimate on the 103 clear-cell tumors was computed, because the task forbids new analyses and the brief fixes 0.732 as the reference. The paper therefore states that it has not shown the CPTAC reading holds for ccRCC alone. Roadmap item I8 specifies the analysis.
2. **FAO's "above random" claim rests on a weaker reference than the HIF result it is contrasted with.** The wording now says "size-matched" everywhere. The direct expression-matched reference was not run (roadmap I7).
3. **The check tool has almost no power, so "0 not found" means little.** See "Number checks".

## How the tree was found

An earlier reviser pass had edited the manuscript and supplement (backups in the scratchpad at `pre_phase3_rev/`, scripts `apply_ms.py` and `apply_sup.py`) and stopped before finishing. It had not touched the three internal documents, the figure scripts, the manuscript claim map or the changes file, and it left no log. The manuscript `.tex` was also one step behind its script, with an abstract of 306 words.

I treated those edits as unverified, checked them against sources, kept what held, and corrected these:

| Problem in the earlier pass | Correction |
|---|---|
| Printed 7.8 percent and a 90th percentile of 0.421 in unflagged tumors. This partly re-applies two elements of a dated rule to a post hoc subset, in the direction that weakens the verdict of record, without rebuilding the tumor background term. | Removed from the manuscript and Table S2. The gap is stated and listed in Table S13. Lowest-tertile and flagged counts stay. |
| Manuscript cited Table S10 for the PT-B ratios, which are in Table S2. | Citation corrected. |
| PR-21's fix removed the only citation to Figure S8, breaking the both-directions requirement. | Cited at the TCGA Delta C result; panel d shows it. |
| Manuscript cited Table S8 for the CPTAC annotation, but S8 did not mention it. | Added to the S8 caption. |
| "The gate discriminates little" went beyond the calibration's own fixed reading, "selects among curated sets" (38 is below its limit of 45). | Reworded to state both facts. The limit is now in Table S9. |
| Table S1 still said "5 normal specimens" (F27). | Corrected. |
| The random 10-gene reference was added to the manuscript but not the supplement (PR-04). | Added to the supplement. |
| Three uses of "independent recomputation" remained in the supplement (PR-16). | Replaced. |
| Manuscript claim map described the pre-revision text. | Rebuilt; see "Number checks". |

Two errors of my own were caught before finishing. I first wrote that color and focus heuristics "were recorded but not used to exclude tiles", but the README says that setting applies to future extraction and does not alter the original bags, so the sentence was narrowed. I also wrote that the glycolysis gain was one of report 06's two candidates; they are H&E recovery and the hypoxia question, so the sentence was removed.

## Where reviewers and the brief disagreed

Output files outrank prose under the brief, so findings that held were applied even where they change coordinator wording. Please review these:

| Brief item | Brief wording | Now | Evidence |
|---|---|---|---|
| Decision 2 | Khalil and Hamdan "pooled the same three cohorts" | Reported in the same three cohorts and pooled CPTAC-3 and E-MTAB-1980 | PubMed abstract, PMID 42542400 ([DOI](https://doi.org/10.1016/j.urolonc.2026.07.011)) |
| Decision 5 | Samples "lack" expression; "no pathologist has reviewed them" | Low expression below the thresholds; pathology review not obtained for this study | `sample_flags.csv` (CA9 up to 20.0, NDUFA4L2 up to 81.1 TPM); Clark 2019 states each case had pathologist review |
| Decision 6 | "PT survival and PT-FAO do not weaken" | PT HR classed robust and classed sensitive with the renormalized factor; PT-FAO attenuated from 0.725 to 0.670, below its unadjusted interval | `p9_pt_axes_given_G.csv`, `p9_pt_hr_given_G.csv` |
| Decision 8 | "The only axis above the random range" | "Size-matched" added | `random_reference.csv`; no FAO row in `calibration_pt_with_scores.csv` |
| Decision 13 | "Ranks 4 and 5 of 50 so it is not specific"; "3 of 7 give the same reading" | Ranks meet the immune arm of the fixed reading, and the overall reading is not specific because the image rank is 11; limb-level wording for the 3 of 7 | `p2_read.json`, amendment P2, `p12_rule_per_score.csv` |

No label from a dated rule was changed.

## Decisions on each finding

Reviewer locations refer to the earlier section numbers. Old 3.1 is now 3.1, 3.2 and part of 3.8; old 3.2 to 3.8 are now 3.3 to 3.9.

### Statistics

| ID | Severity | Decision | Reason |
|---|---|---|---|
| STAT-01 | critical | applied | Specifications S3, S2C and S2B confirm what was already seen. Methods 2.1 and 2.8 now say so. |
| STAT-02 | major | applied | 0.725 to 0.670 confirmed, outside the interval. Fixed in the manuscript, status report and roadmap I3. 0.543 added. |
| STAT-03 | major | applied | FAO and myeloid reference confirmed size-matched only. Methods, Results and Discussion name the class. The reference was not computed (no new analyses); it is in S13 and roadmap I7. |
| STAT-04 | major | applied | Post hoc labels added at the abstract, 2.1, 2.3, Table 2, 3.4, 3.6, 3.7 and the leave-CZ-out reading. |
| STAT-05 | major | applied | `labels_recomputed.json` confirms the change from high to moderate. Disclosed in 2.5 and 3.8. 0.859 is not printed outside the status report. |
| STAT-06 | major | applied | `p12_rule_per_score.csv` confirms the limb patterns. |
| STAT-07 | major | applied | Fixed reading stated in the manuscript, supplement, status report, assessment and roadmap. |
| STAT-08 | major | applied | Conclusions restricted to TCGA, with intervals that allow small effects. |
| STAT-09 | major | applied | Intervals renamed for what they estimate. |
| STAT-10 | major | applied | I squared 0.116 and tau squared upper limit 0.567 confirmed. |
| STAT-11 | major | applied | tau squared of 0 confirmed for all three. Stated beside the intervals, in Limitations and in the S7 caption, including the row where the prediction interval is narrower. |
| STAT-12 | major | applied | No FAO row in `pairwise_scores.csv`. Clause replaced with "was not tested". |
| STAT-13 | major | applied | Abstract confirmed. Fixed in the manuscript, status report and assessment. |
| STAT-14 | major | applied | `flag_rate_matched.csv` confirmed. S4 cell labeled rate-matched, pre-specified and descriptive. |
| STAT-15 | major | applied | 0.394771 confirmed. Printed 0.39. Baseline text carried 0.40. |
| STAT-16 | minor | applied | `labels.json` confirmed. Interaction P tied to five sites in text and S7. |
| STAT-17 | minor | applied | Code read in `d07_cptac.py` and `s2d_flag_swap.py`. S4 row renamed. |
| STAT-18 | minor | applied | S2A Secondary 2 confirmed. |
| STAT-19 | minor | applied | Joint-model form and n added; topic sentence corrected. |
| STAT-20 | minor | applied | 0 of 2,000 HRs below 0.694719 confirmed. Both random families named. S4 cell filled. |
| STAT-21 | minor | applied | Percentiles and marginal intervals confirmed and added as post hoc. |
| STAT-22 | minor | applied | Calibration added. The wording also states the fixed "selects among curated sets" reading. |
| STAT-23 | minor | applied | S4 caption corrected. |
| STAT-24 | minor | applied | 0.668 row confirmed flag-excluded. Fixed in the status report and assessment. "No measurable" and "without hedging" removed. |
| STAT-25 | minor | rejected | The defect is real, but the brief pins Figures 1 to 4 and the finding itself asks for a decision. A layout-only redraw needs your permission. |

### Biology

| ID | Severity | Decision | Reason |
|---|---|---|---|
| F01 | critical | partly_applied | 103 and 7, all 7 in the 104, 1 death, and 6 of 8 flagged all confirmed from local tables; Clark quotation confirmed. Disclosed throughout. The estimate on 103 is a new analysis and 0.732 is coordinator-fixed, so it goes to S13 and roadmap I8. Whether the excluded normals are among our 75 was not checked and is stated. |
| F02 | critical | partly_applied | False statement replaced in all documents. The published CPTAC label is used. The join of 30 TCGA barcodes to published tables was not done and is stated. |
| F03 | critical | partly_applied | All counts reproduced from the tumor tables and added, with the denominator explanation. The row re-evaluating rule elements in unflagged tumors was rejected: it needs a recomputed background term, so it is a new analysis, and a partial version would weaken the verdict of record. In S13. The reviewer's p90 "about 0.415" is 0.421. |
| F04 | critical | partly_applied | List renamed; composition, PCK1 and the index beside it disclosed; "retained tubular identity" removed; benign content named. Filtered rerun is new, so roadmap I9. Composition confirmed, except that genes reaching 1 CP10K number 74, not the reviewer's 64; 16 is unchanged. |
| F05 | major | partly_applied | Ricketts and Chen now cited and the reclassification stated. The sensitivity on a published list is new, so S13 and roadmap I8. |
| F06 | major | applied | Competing Vuong result quoted from retrieved text and disclosed. Tumor size added. |
| F07 | major | applied | Introduction and Discussion corrected, with the meeting-abstract status stated. |
| F08 | major | applied | Same evidence as STAT-03. Methods corrected. Run deferred to roadmap I7. |
| F09 | major | applied | PT-A named a reference of convenience; descriptive PT-B ratios in S2; labels now high-ratio and low-ratio. |
| F10 | major | applied | Calibration, limb-level wording, the pimonidazole-derived Ragnum result and the term rule all addressed. |
| F11 | major | applied | The one VHL call confirmed as TCGA-CW-5591, p.Q195\*, from the somatic table. Event rates and HR 2.97 read as unstable; misclassification named. |
| F12 | major | applied | "Overlapping cohorts" used; pooling corrected. |
| F13 | major | applied | Unsupported transporter and gluconeogenesis attribution removed; Li 2014 cited for FBP1; Hakimi cited for transcript against flux. |
| F14 | major | applied | Same evidence as STAT-12. |
| F15 | major | applied | Alternatives named, with corrected and low-index values as post hoc. |
| F16 | major | applied | Real origin stated. HIF-alpha and 14q replace the VHL clause. Genetic R squared reported. |
| F17 | major | applied | "Myeloid-labeled inflammatory module"; cell-type values confirmed and in S9. |
| F18 | major | applied | Donor overlap and floor confirmed. ALDOB and the gene-wise scope stated. |
| F19 | minor | applied | Clark quotation confirmed. FOS and HMOX1 confirmed in the set. |
| F20 | minor | applied | Ragnum described fairly in the manuscript, supplement and assessment. |
| F21 | minor | applied | Assessment corrected. |
| F22 | minor | applied | Lawrentschuk 2005 added to the extra bibliography, checked below. |
| F23 | minor | applied | Criterion redefined, with the post hoc reading stated against it. |
| F24 | minor | applied | Same evidence as STAT-14. |
| F25 | minor | applied | Rows now read "related, not the same finding". |
| F26 | minor | applied | Maximum 20.0 and 81.1 TPM confirmed. |
| F27 | minor | applied | Six samples, five people. Fixed in 2.1 and S1. |

### Journal

| ID | Severity | Decision | Reason |
|---|---|---|---|
| PR-01 | critical | applied | Methods, Results, Limitations, S13 and roadmap corrected. |
| PR-02 | critical | applied | Same evidence as STAT-01. |
| PR-03 | major | partly_applied | Discrimination, paired interval, refit interval and weights added at exactly 300 words. R squared, the deconvolution gate and slide composition stay in Results because of the word limit. |
| PR-04 | major | applied | Values confirmed. In the manuscript and supplement. |
| PR-05 | major | applied | Limb outcomes stated. The 4.4 sentence replaced. |
| PR-06 | major | applied | Same evidence as STAT-02. |
| PR-07 | major | applied | Corrected. The sentence appears once. |
| PR-08 | major | applied | Same evidence as STAT-22. |
| PR-09 | major | applied | Same evidence as STAT-13. |
| PR-10 | major | applied | NDUFA4L2 in no score and CA9 in 4 scores confirmed from `gene_sets.json`. Mechanical share stated as not quantified. |
| PR-11 | major | applied | Same evidence as STAT-12. |
| PR-12 | major | applied | 3.1 split; external and site material in one retitled section; flagged tumors and the factor introduced before use; hypoxia rationale in the Introduction. |
| PR-13 | major | applied | Anchor defined and named consistently; cortical anchor labeled post hoc. |
| PR-14 | major | applied | Amplitude moved to S6, with its construction defined. Version language removed. |
| PR-15 | major | partly_applied | The head-to-head was added to S13. Release, declarations and the encoder check are your decisions or new work. The manuscript cannot be submitted until they are done. |
| PR-16 | major | partly_applied | Recomputation wording corrected. No AI-use statement was written, because decision 17 forbids inventing declarations. You should add one. |
| PR-17 | major | partly_applied | Reasons in Table 1, characteristics in S1 and the missing-purity comparison added. A flow figure was rejected because figure numbering is fixed; Table 1 carries the flow. |
| PR-18 | major | partly_applied | Endpoint, follow-up, power, events per parameter and Schoenfeld results added. Treatment and accrual stated as not analyzed. A nonlinear PT check is not reported in the main text. |
| PR-19 | major | partly_applied | Unadjusted 0.421, slide eligibility, tissue mask, stain and scanner statements added; other gaps in S13. Numbers at risk are blocked by pinned Figure 1. Checklists and a public-involvement statement were not written. |
| PR-20 | major | applied | Each listed phrase removed. S9 prints plain words. |
| PR-21 | major | applied | S3 wording corrected. 1.431 cited to S9. Figure S8 cited elsewhere so it stays cited. |
| PR-22 | major | applied | Section filled from the updated changes file. Limitations updated. |
| PR-23 | major | applied | I7 added with all eight fields and a claim row. I8 and I9 added for F01, F05 and F04. Note on I1 to I6 added. Schematic redrawn. |
| PR-24 | minor | applied | Stacked concessions split; meta-sentences removed; "Four results" with the oxygen limit stated separately. |
| PR-25 | minor | applied | Replaced in the manuscript and supplement copulas. Some remain in internal documents, where they are harmless. |
| PR-26 | minor | applied | Each listed phrase replaced. Reader's name now in the byline only. |
| PR-27 | minor | partly_applied | Figure 6 and Figure S8 fixed. Figure 3b and its panel title are pinned. |
| PR-28 | minor | applied | Term replaced. The two remaining "image model" uses are qualified ("ridge image model", "RNA-image model"). |
| PR-29 | minor | applied | Spelling, en dash and M3 fixed. Sweep clean. |
| PR-30 | minor | applied | Form and n stated; both families named; Discussion values in S9; "Taylor" replaced. |
| PR-31 | minor | rejected | The order holds as stated (first citations begin T8, T1, T3, T2), but the brief fixes the numbering. Renumber at journal formatting if required. |
| PR-32 | minor | applied | Range corrected. Footnote added to all three internal bylines. |
| PR-33 | minor | applied | Conclusion corrected. |

## Builds

All five print OK with `undefined=0`, `missing_bib=0`, `overfull=0`, `not_found_lines=0`:
`manuscript_revised` 26 pages, `supplementary_methods` 45, `project_status` 24, `scientific_assessment` 16, `research_roadmap` 31.

Length: the manuscript grew from 23 to 26 pages because of what review required, against a target of about 22. The abstract is 300 words.

## Number checks

**The tool.** `check_manuscript_numbers.py` assumes `\begin{abstract}`, which the supplement lacks, so it crashed with `ValueError` and could never have checked that file. I added a fallback to `\begin{document}`; nothing else in it changed.

**Its assumption of usefulness does not hold.** It only asks whether a decimal exists somewhere in 13,437 rows. I measured this: 100.0 percent of two-decimal and 99.9 percent of three-decimal values in [0, 1) already pass. Both known errors, 0.058 and 0.40, pass. It also ignores sign and integers. Its clean result for the manuscript is close to uninformative and is not evidence that the numbers are right.

**Reported numbers, all resolved.**
- Manuscript: 0 reported.
- Supplement: 3 reported.
  - 2.272: `pi_hi` 2.271963 in `s4_adjudication/loo_recomputed.csv`, correct.
  - 35.44: SPP1 tumor donor mean from `d02_scrna_tables/pseudobulk_cp10k.npz`, correct; absent from the registry because it was read directly.
  - 3.10: from the version string `matplotlib 3.10.9`, not a result.

**What actually checks the numbers.** The claim maps, row by row.
- `claim_maps/manuscript_revised.csv`: 453 rows, each re-read from its source with a half-up rounding check by the builder, 0 problems. Coverage: no new token is unmapped, and no number in the abstract or conclusions is unmapped.
- Eight rows were dropped because the value is no longer printed: 0.029 and 0.247 (now in S6), "about a tenth", the E-MTAB-1980 "no substantive discrepancy" row, and four verbal rows, three of which were restored under their new wording.
- Independent re-application of selectors with the statistics reviewer's checker:

| Map | Rows | Value matched | Text found | Raw differs | Rounding flags | File times | Selector not parsed |
|---|---|---|---|---|---|---|---|
| manuscript_revised | 453 | 369 | 29 | 0 | 4 | 1 | 50 |
| supplementary_methods | 1,877 | 1,589 | 98 | 0 | 1 | 18 | 171 |

All 5 rounding flags are percent-scale values (11.0%, 8.8%, about 1%, 99.85 twice), which are correct. The one manuscript "file times" row is a gene count (137) from a list. The rows with unparsed selectors have prose selectors or DOI sources, so this checker did not re-derive them; their values come from the builders.

## Supplementary numbering

Checked against the compiled label table of the supplement. Tables S1 to S13 and Figures S1 to S8 all exist with the printed number, in the fixed order and topics, and each is cited in the manuscript body. Every citation was also read in context against the item's content, which is how the Table S10, Table S8 and Figure S8 problems above were found. Supplement references to "Table 2" are to Table 2 of cited papers.

## Rendering

All pages of all five documents were rendered to the scratchpad at 60 dpi and viewed as contact sheets, with Figure 6 at 110 dpi and the roadmap schematic and changes table at 70 to 90 dpi. Two defects found this way were fixed: a backslash escape in the changes table, and a legend pushed off the schematic. Contact sheets show layout and do not allow every table cell to be read by eye. Figure 3b still shows the pinned collision.

## Tests

`.venv/bin/python -m pytest -q tests hne_pipeline/tests ccrcc_analysis/tests` (absolute paths): `191 passed, 7 warnings in 35.94s`.

## Literature checked in this run

Passages used in fixes were searched in the saved article text of Clark 2019, Ricketts 2018, Vuong 2026 and Zhang 2021. According to PubMed: Lawrentschuk 2005 reports only mild tracer uptake in RCC and no significant difference from normal kidney ([DOI](https://doi.org/10.1111/j.1464-410X.2005.05681.x)); Vuong 2026 reports SPP1 macrophages that infrequently infiltrate baseline tumors and worse outcomes with pretreatment hypoxia ([DOI](https://doi.org/10.1016/j.ccell.2026.05.007)). Other attributions (including Young, Hakimi, Wettersten, Du, Spruessel, Hugonnet, Ragnum, Hassanpour, Manescu, Shen, Monzon, Shenoy, Gordan and Raval) rest on the biology reviewer's reading and were not re-read here.

## Judgment calls to review

- **Tabulations.** Table 2 and S2 subset counts and median purity, comparator composition, donor-mean ratios and S1 cohort characteristics are computed from saved tables with no model fitted. They sit at the edge of "no new statistics". I kept them because the findings cannot be fixed without them, and drew the line at anything that re-evaluates a dated rule. Strike them if you read the limit more strictly.
- **Check tool edited.** A one-line fallback, as above.
- **Ranks 2a to 2c** in the roadmap are my judgment, and I7 to I9 are proposals.
- **Byline footnotes** were added to the three internal documents, a small departure from the title block, as PR-32 asked.

## Not verified

- Whether the source study's excluded normals are among our 75.
- TCGA flagged barcodes against published re-review tables.
- Claim-map rows with prose selectors were not re-derived independently of their builders.
- The other limits of the reviewers' own checks stand: CTM and GrandQC tile-level masks, raw GDC data and Kaplan-Meier curve shapes were not rebuilt. `/Volumes/DATA` was not read.
- No human has reviewed any of this.

## Open items

1. Decide the intended CPTAC and TCGA population (0.732 and roadmap I8).
2. Allow the analyses this phase could not run: direct FAO and myeloid reference (I7), filtered comparator (I9), admixture rule without flagged tumors, and exact comparison with published scores (N8).
3. Commit and release; the manuscript cannot be submitted until its availability statement names a release.
4. Supply affiliation, contributions, funding, competing interests and ethics, and decide on an AI-use statement.
5. Permit the encoder weights download (about 1.2 GB).
6. Obtain pathology review of the flagged tumors.
7. Decide on a layout-only redraw of Figure 3b, and numbers at risk for Figure 1a.
8. Complete TRIPOD+AI and REMARK checklists and a public-involvement statement at submission, and renumber supplementary items if the journal requires citation order.
9. Decide whether 26 pages needs cutting.

## Stage 5 integration

Role: `opus_w`, integrator, 6 November 2026. No git action. No new statistic, model, permutation or resampling. `/Volumes/DATA` was not read, and nothing was downloaded. All numbers below were read from stage 5 output tables under `results/remediation_2026-11-06/s5_population_controls/`, and output tables were preferred over the proposed text in `claims_affected`.

### What changed

| Document | Change |
|---|---|
| `manuscript_revised.tex` | Coordinator decisions A to H applied. Abstract 294 words in the source and 300 in the PDF text. Tightened from 26 to 24 pages: net 228 fewer words in the body after stage 5 additions, Table 3 moved out, Figures 1 to 4 and 6 printed smaller, reference author lists cut to three names. Table 1 gained two rows and lost wrapped text. |
| `supplementary_methods.tex` | Edited through `figures/scripts/supplementary_template.tex` and `supplementary_tables.py`, because the `.tex` is assembled and its header says so. S1 (Ricketts table, URL, bytes, full SHA-256), S2 (new block of rule elements), S3 (filtered lists with genes), S4 (source-labeled block, filtered-comparator block, CPTAC random row), S6 (R-E, R-ES, given-G and rule rows for FAO and myeloid; labeled clear-cell rows for all five scores), S8 (cross-tabulation), S12 (one row), S13 (rows removed, three added), Figure S3. Numbering unchanged. |
| Figures | Figure 5a post hoc row. Figure 3 layout-only redraw. Figure 1 numbers at risk. Figure S3 now has four panels. The assessment figure uses the expression-matched reference for FAO and myeloid, and the roadmap schematic was re-ranked. `publication/figures/` was not touched. |
| `project_status.tex` | Stage 5 in the executed table, changed table, incomplete list and establishes sections; report 14, the Ricketts route and the independent check; new section "Decisions for you", in priority order; changes table regenerated from the updated `manuscript_changes_from_baseline.md`. |
| `scientific_assessment.tex` | Ratings and sentences updated; external rating stays moderate and is marked not upgraded; admixture row now says the mixture verdict is largely a statement about 30 flagged tumors; broader renal gene content marked the stronger reading outside TCGA. |
| `research_roadmap.tex` | I7, I8, I9 recorded as done, read against their stated criteria (`tab:done`). I10 and I11 added. Pooling with restricted CPTAC cut. Re-ranked. U11 added. |
| Claim maps | `manuscript_revised.csv` 543 rows (422 kept, 121 new, 31 dropped because the value left that location; script at the scratchpad, `s5_claim_map.py`). `supplementary_methods.csv` 2,218 rows, rebuilt by its builder. No rounding problem on any row read from stage 5 tables, by a half-up check. Coverage: no number new against the baseline is unmapped in the manuscript, apart from a line-spacing value of 1.0, and none in the abstract or conclusions. |

### Technical detail moved, and where it now is

| Passage | Now in |
|---|---|
| MIL architecture and training settings | Supplement, Validation design (added) |
| Simulated-mixture draws and detection definition | Supplement, Negative-control panel (added) |
| Moderate class replaced an earlier high value | Supplement, Site random-effects summaries (added) |
| Table 3, eight distinctions | Table S11, already there; manuscript paragraph keeps the key distinctions |
| Anchor-corrected FAO, low-index PT-FAO | Supplement, PT score correlations |
| Second-family TPM coherence (0.226, 0.087) | Supplement, PT score correlations |
| Schoenfeld P values | Supplement, Survival robustness |
| PT with FBP1 HR; spline-index HR; Firth values | Table S4 |
| Whole-site and refit Delta C values | Supplement, Discrimination |
| Nested stacking and residual correlation values | Table S5 |
| Four-criteria proportions; named inflammatory sets | Table S9 |

Sentences removed because they repeated Results and carried no disclosure: the ridge against MIL interpretation and the IMmotion150 and Hallmark ranks in Discussion 4.3, the second-axis sentence in 4.4, and four caption sentences. One sentence on multiple post hoc sensitivities left the Limitations; status labels and Table S12 carry that.

### Departures from the prompt, and why

1. **"Stage 2 rule" and "stage 5 specification" do not appear in manuscript-facing text.** The baseline notes bar internal stage names there. Results say "the written robustness rule classed it sensitive", and the supplement says "the population-controls specification". The internal documents use the stage names.
2. **"Estimates of record" from `claims_affected` was not used for CPTAC or TCGA population statements in the manuscript**, because decision A requires wording that stays true whichever population is named primary. "Verdict of record" is kept for the admixture rule.
3. **Abstract cuts beyond what the prompt named.** To reach the limit, these left the abstract and stay in Results: the paired interval (PR-03), the RNA PT and image PT gains (PR-03), the random 10-gene percentile (brief decision 3), the reason the clear-cell estimate was expected, and the filtered comparator proposed in `claims_affected`. The abstract keeps "post hoc and not a pre-specified replication".
4. **Table 3 was removed from the main paper**, since Table S11 holds it. The prompt allowed moving technical detail and did not name this table.
5. **Two of the three unrun analyses stay on the roadmap as I10 and I11**, because I judged each could change a printed reading. Only pooling was cut. The re-ranking, including N2 to 4 and N8 to 8, is my judgment.
6. **Additions beyond the task list:** labeled clear-cell rows for all five scores in Table S6, a Table S12 row, a TCGA no-purity panel in Figure S3, a redraw of the assessment figure, and a re-ranked roadmap schematic. These print existing output-table values.
7. **Figure 5b has an empty row** beside the post hoc row, because the prompt asked for it in panel a only. Its y ticks were removed. The caption says so.
8. **Figure 1 is taller** (6.0 to 6.7 inches) to hold the risk table without shrinking panel a, and the panel b axis keeps panel a's baseline. Data and panels are otherwise the same.
9. **`s5_claim_map.py` was used in place of `build_claim_map.py`.** The old builder would have rebuilt pre-stage-5 sentences, so the new script starts from the earlier map, drops rows no longer printed where mapped, and adds new rows. The old `coverage.py` was used unchanged.

10. **Element codes.** The manuscript prose uses words only. The supplement's "Verdict of record" subsection keeps the codes it already used (A1 to A5, E1 to E4), since it sits beside Table S2 and defines them; I read the limit as applying to the manuscript.

### Checks run

- Figure 3: pixel-identical to the original outside panel b (0 differing pixels in the other three quadrants), and the same text tokens. All 17 input files in `publication/figure_input_manifest.json` still match their hashes.
- Figure 1: same text tokens as the original plus the risk table. Numbers at risk were asserted equal to the risk set of the fitted Kaplan-Meier table in code. 529 patients and 173 deaths were asserted.
- Old phrases searched in all five documents: "size-matched", "not computed", "was not checked", "no estimate on", "neither interval", "on its own", "did not check", "not cross-checked", "We kept them", "indirect comparison", "VEGF ligand score", "below random", "191 tests", "453 rows", "26 pages", "four stages". Remaining hits are correct: the table rows and status entries that keep size-matched percentiles on record, `nc` definitions, rows that state old values in the changes tables, unrelated checks, and myeloid statements that carry the given-factor clause.
- Numbering: labels S1 to S13 and S1 to S8 resolve in the compiled supplement, in order, and every one is cited in the manuscript body.

### Could not verify

- Whether any of our 75 normals is the one the source study excluded for histological evidence of tumor. No local table lists them.
- Why 33 of our tumors are absent from the Ricketts table. The table does not say.
- The order of the specification against the first outputs rests on the ledger and on `retrieval_log.csv`, because reruns reset the file times. The coordinator note has no independent original to compare with.
- The independent check did not reach CPTAC Firth, protein and other correlation rows, CPTAC admixture subsets, the random 10-gene percentiles, the registry rows, or the tests and report build.
- Printed values in this pass come from tables, and the numbers of pre-existing sentences were carried from the earlier map without a new read beyond the checks above. Literature statements were not re-read, and no PubMed lookup was needed, since no citation was added.
- Pages were viewed as contact sheets and selected enlarged images, which do not allow every table cell to be read by eye. No human has reviewed this pass.
