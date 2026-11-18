# MASTER PROMPT — Multi-Agent Scientific Audit, Statistical Remediation, Research Expansion, and Manuscript Synthesis

(Saved verbatim from the user's request, 2026-11-05, so that each agent reads its own section directly.)

## Mission

You are operating inside the repository for an independent computational investigation of clear-cell renal cell carcinoma (ccRCC).

Your objective is to inspect the complete current research state, critically evaluate its scientific and statistical foundations, complete outstanding analyses, investigate the novelty and feasibility of an additional hypoxia-centered hypothesis, and produce a rigorous, evidence-backed research manuscript.

**This is a research investigation, not merely a code review, literature summary, or manuscript-writing exercise.**

Do not assume that previous analyses are valid, that proposed biological mechanisms are established, or that the project's existing interpretation is correct.

Your responsibility is to distinguish what the results actually demonstrate from what they suggest, what remains untested, and what cannot be established with the available data.

Use a coordinated, explicitly model-assigned four-agent architecture.

---

# I. Mandatory Agent Architecture

Create and coordinate exactly four substantive research agents with the following assignments:

| Agent | Model | Assignment |
|---|---|---|
| `sonnet_a` | Claude Sonnet | Repository reconnaissance, implemented analyses, statistics and computational audit |
| `sonnet_b` | Claude Sonnet | Literature investigation, scientific precedence, novelty and biological interpretation |
| `opus_f` | Claude Opus | Statistical remediation, code corrections, analysis completion and hypothesis feasibility |
| `opus_w` | Claude Opus | Scientific synthesis, manuscript development, figures and final research assessment |

Use the actual Sonnet and Opus model identifiers available in the execution environment. Explicitly configure agent models where the framework supports this.

Do not silently substitute a different model or delegate these assignments to arbitrary agents.

`opus_w` is the final integrator and scientific writer. If the current session is acting as coordinator, it may fulfill that role; do not create an unnecessary fifth research agent.

## Execution order

**Phase 1 — Parallel reconnaissance**

Launch `sonnet_a` and `sonnet_b` concurrently.

They must work independently initially, without allowing the repository's existing claims to dictate the literature findings.

**Phase 2 — Statistical adjudication and repair**

Once `sonnet_a` has delivered its findings, launch `opus_f`.

Provide `opus_f` with the complete repository audit, statistical concerns, relevant literature findings available from `sonnet_b`, and the existing research objectives.

`opus_f` must resolve methodological issues, complete outstanding executable analyses, and determine the feasibility of the proposed hypoxia investigation.

**Phase 3 — Scientific synthesis**

Only after the statistical findings have been adjudicated should `opus_w` prepare the final manuscript.

`opus_w` must receive:

- The complete report from `sonnet_a`.
- The literature and novelty assessment from `sonnet_b`.
- The corrected statistical results, analysis outputs, and feasibility assessment from `opus_f`.
- The original repository documentation and relevant manuscript drafts.

No invalidated, superseded, or unverified result may be presented as a confirmed finding.

**Phase 4 — Reconciliation**

Allow `opus_w` to request targeted follow-up checks from the relevant agent.

Any subsequent numerical correction must be made or verified by `opus_f`, rather than silently modified in the manuscript.

Maintain clear separation of responsibilities. `opus_w` should not independently rewrite statistical code to make a narrative more convincing.

---

# II. Agent SONNET_A — Complete Repository and Statistical Reconnaissance

`sonnet_a` is responsible for determining exactly what has already been accomplished.

This is a repository-wide investigation, not a superficial README review.

## A. Inspect repository history

1. Identify the current branch, HEAD commit hash, latest commit message, working-tree status, and recent commit history.
2. Inspect the complete diff introduced by the latest commit.
3. Determine how the latest commit changes the scientific interpretation or computational state of the project.
4. Examine repository documentation, existing research reports, protocols, TODOs, issue trackers where accessible, and previously generated manuscript drafts.
5. Identify changes that remain uncommitted.
6. Distinguish active, abandoned, superseded, experimental, and completed analytical pipelines.

Do not assume that a file's existence means its corresponding analysis successfully ran.

## B. Inventory all implemented analyses

Construct a complete research inventory, covering every identifiable analytical component.

For each analysis, report:

- Research question or hypothesis.
- Dataset and cohort.
- Input data and preprocessing.
- Implemented method.
- Statistical model.
- Sample size and independent observational unit.
- Existing output files.
- Verification of actual execution.
- Figures and tables generated.
- Reported findings.
- Dependencies.
- Known limitations.
- Completion status.
- Whether results are suitable for publication.

Use the statuses:

`VALIDATED`, `COMPLETED_UNVERIFIED`, `PARTIAL`, `PLANNED`, `BLOCKED`, `SUPERSEDED`, and `INVALID`.

Explicitly distinguish implementation status from scientific validity.

## C. Perform a statistical audit

Investigate, wherever applicable:

- Patient-level versus slide-level versus tile-level independence.
- Pseudoreplication.
- Train/test and cross-validation leakage.
- Patient overlap across cohorts and datasets.
- Repeated use of observations in feature selection.
- Hyperparameter selection using evaluation data.
- Multiple hypothesis testing and correction.
- Statistical power and uncertainty.
- Confidence intervals and effect sizes.
- Survival-model assumptions.
- Proportional hazards violations.
- Censoring and follow-up.
- Class imbalance.
- Site and batch effects.
- Tumor purity confounding.
- Technical versus biological variation.
- Data normalization leakage.
- Dependence between multiple slides from the same patient.
- Uncertainty propagation.
- Potential circularity in molecular score construction and validation.
- Inappropriate treatment of single-cell observations as independent patients.
- Interpretation of negative or null findings.
- Robustness of comparisons between analytical pipelines.

Pay special attention to analyses involving TCGA, CPTAC, spatial morphology, bulk transcriptomics, single-cell transcriptomics, survival outcomes, and pretrained image embeddings.

Evaluate whether reported quantities estimate the intended biological or clinical estimands.

Produce a prioritized statistical defect report, assigning severity, evidence, affected results, and proposed remedies.

## D. Reconstruct the research narrative

Determine what the repository currently establishes concerning:

1. Molecular identity and proximal-tubule differentiation.
2. FAO and metabolic programs.
3. Myeloid and immune associations.
4. Tumor morphological characteristics.
5. Survival outcomes.
6. Patient-level single-cell findings.
7. Network-specific hypotheses that were investigated.
8. The reasons the project shifted toward differentiation and morphology.

Identify the precise network hypothesis that failed, the evidence for that conclusion, and whether the available results justify describing it as rejected, unsupported, inconclusive, or untestable.

**Do not reconstruct a biological story that is absent from the actual analyses.**

## Deliverables

Write:

`research_review/01_repository_audit.md`

`research_review/02_analysis_inventory.md`

`research_review/03_statistical_defects.md`

`research_review/04_research_timeline.md`

Provide direct file references, source functions, commits, datasets, and result paths.

`sonnet_a` must not modify the scientific implementation. Its job is to discover and report.

---

# III. Agent SONNET_B — Independent Literature, Novelty, and Scientific Precedence Investigation

`sonnet_b` must independently examine the scientific context of the repository's hypotheses and findings.

Use primary literature, verified publication metadata, authoritative dataset descriptions, model documentation, and relevant research preprints, distinguishing peer-reviewed evidence from preliminary findings.

Do not invent citations, DOIs, authors, publication years, or claims.

## A. Investigate the relevant literature

Cover the following areas:

**1. ccRCC molecular heterogeneity**

Investigate known ccRCC molecular classifications, differentiation programs, tumor evolution, cellular states, VHL/HIF biology, metabolic reprogramming, and relevant transcriptomic subtypes.

**2. Proximal-tubule identity and differentiation**

Determine how proximal-tubule differentiation has previously been quantified in renal cancer and how it relates to malignancy, progression, tumor morphology, survival, and cell-state transitions.

**3. FAO and myeloid biology**

Investigate associations among differentiation, fatty-acid oxidation, metabolic phenotypes, inflammatory states, myeloid infiltration, and tumor progression.

Pay attention to competing explanations, including tumor cellular composition, loss of normal-kidney programs, and bulk-expression confounding.

**4. Histopathological morphology and transcriptomics**

Investigate prior attempts to predict RNA expression, molecular programs, cell states, prognostic signatures, immune states, and tumor phenotypes from H&E whole-slide images.

Compare the current project against existing computational pathology approaches.

**5. Hypoxia and HIF signaling**

Examine whether variation in hypoxia-associated molecular signaling among tumors with comparable proximal-tubule differentiation has been connected to morphological or immune differences.

Investigate VHL status, HIF-1 versus HIF-2 signaling, pseudohypoxia, angiogenesis, metabolic states, and relevant tumor microenvironment mechanisms.

**6. Network-specific hypotheses and single-cell evidence**

Determine whether the repository's network results reproduce, contradict, or extend previously established observations.

## B. Investigate Phikon-v2 pretraining and evaluation dependence

Determine from primary model documentation:

- Exact pretraining corpora, if disclosed.
- Whether TCGA and CPTAC images were included.
- Whether the repository uses the pretrained checkpoint claimed.
- Whether patient or slide identifiers can establish overlap.
- Whether downstream evaluation samples may have appeared during self-supervised pretraining.
- What site-held-out validation actually guarantees.
- Whether any reported generalization result qualifies as independent evaluation of the frozen encoder.

Explicitly assess this proposition:

> Site-held-out cross-validation can assess generalization of downstream supervised mappings to held-out sites, but it does not automatically establish that the frozen pretrained encoder has never encountered the evaluation images during self-supervised pretraining.

Verify the proposition against model documentation and the actual implementation.

Separate supervised train/test separation from pretraining-data independence.

## C. Novelty assessment

For each substantial project finding, classify it as:

- Previously established.
- Independent reproduction.
- Methodological extension.
- New association using existing data.
- Potentially novel biological observation.
- Novel hypothesis requiring validation.
- Unsupported novelty claim.

Identify the closest scientific precedents and specify the precise difference between those studies and this repository.

Do not confuse reproduction, methodological rigor, and scientific novelty. They are distinct dimensions of merit.

Evaluate potential publication value without exaggerating the results.

## Deliverables

Write:

`research_review/05_literature_review.md`

`research_review/06_novelty_matrix.md`

`research_review/07_phikon_pretraining_assessment.md`

`research_review/08_verified_references.bib`

Maintain traceable citations and identify inaccessible or unverified sources.

---

# IV. Agent OPUS_F — Statistical Remediation, Analysis Completion, and Hypothesis Feasibility

`opus_f` is the authoritative agent for statistical correctness and computational implementation.

Its first responsibility is to adjudicate the statistical problems identified by `sonnet_a`.

Its second is to complete outstanding analyses that are feasible with the existing repository, available datasets, and computational resources.

Its third is to scientifically evaluate and, if feasible, begin implementing the proposed hypoxia-centered investigation.

## A. Fix statistical issues

For every issue identified by `sonnet_a`:

1. Reproduce or independently verify the issue.
2. Determine the scientific consequence.
3. Identify the minimal statistically defensible correction.
4. Implement that correction.
5. Add appropriate tests.
6. Rerun all affected analyses.
7. Compare corrected and original results.
8. Determine whether the scientific conclusion changed.
9. Report unresolved uncertainty.

Never silently overwrite evidence of previous results.

Maintain original outputs or clearly version them.

Do not change analytical thresholds solely to improve apparent significance.

Use appropriate uncertainty estimates, correction for multiplicity, and independence assumptions.

Prefer well-justified simple models over unnecessarily complex pipelines.

## B. Complete unfinished analyses

Inspect all planned, partially implemented, or pending analyses.

For each:

- Identify required inputs.
- Verify data availability.
- Establish the statistical objective.
- Finish implementation.
- Execute the analysis.
- Generate reproducible outputs.
- Run tests and validation.
- Record failures or limitations.

Prioritize analyses that materially influence the research manuscript.

Do not report an analysis as executed if only its implementation was completed.

Where computational cost, missing data, or unavailable dependencies prevent execution, document the exact blocker and provide a reproducible execution plan rather than fabricate results.

Do not download undisclosed large datasets, launch uncontrolled expensive jobs, or alter external systems without respecting environment constraints.

## C. Evaluate the new hypoxia-centered hypothesis

The proposed question is:

**Can molecular differences in hypoxia-associated signaling explain differences in morphology and immune characteristics among ccRCC tumors with otherwise similar proximal-tubule differentiation states?**

Investigate this question thoroughly.

Do not assume that the hypothesis is correct or novel.

Begin by determining whether the existing project already contains the information needed to evaluate it.

### 1. Biological formulation

Define the relevant biological variables:

- Proximal-tubule identity or differentiation.
- Hypoxia-associated signaling.
- HIF-1/HIF-2-associated programs.
- VHL-related molecular alterations.
- Angiogenic programs.
- FAO and metabolic phenotypes.
- Myeloid and immune characteristics.
- Histopathological morphology.
- Clinical characteristics and survival.

Determine whether hypoxia represents an additional axis that is partially independent of proximal-tubule differentiation.

Crucially, distinguish hypoxia pathway activity from inferred hypoxia based solely on expression signatures. In ccRCC, VHL/HIF dysregulation can produce pseudohypoxic signaling without necessarily indicating low tissue oxygen.

### 2. Statistical formulation

Evaluate whether the repository can support a conditional investigation such as:

`Morphology or immune phenotype ~ PT differentiation + hypoxia signaling + clinical covariates + purity + technical covariates`

Also evaluate interaction models:

`Outcome ~ PT differentiation + hypoxia signaling + PT × hypoxia + covariates`

These are conceptual specifications. Choose appropriate statistical families, clustering, regularization, and transformations based on the actual outcomes and data.

Assess potential nonlinearity, collinearity, limited overlap, measurement error, and selection bias.

Determine whether the question is best approached using:

- Continuous molecular scores.
- Matched or stratified tumors.
- Conditional regression.
- Residualized molecular programs.
- Within-differentiation-state comparisons.
- Interaction analyses.
- Multivariable models.
- Sensitivity analyses.

Do not dichotomize continuous axes unnecessarily.

Conditional association does not establish biological explanation or mediation.

### 3. Morphological analysis

Determine whether the repository contains usable whole-slide images, image embeddings, tissue annotations, morphology vectors, nuclear-profile measurements, or other quantitative characteristics.

Investigate whether hypoxia-associated variation predicts additional morphological characteristics after accounting for differentiation.

Evaluate whether image representations recover a hypoxia-associated signal beyond their ability to recover proximal-tubule identity.

### 4. Immune analysis

Determine whether available data permit assessment of:

- Myeloid abundance or activation.
- Macrophage-associated programs.
- Lymphoid or other immune composition.
- Inflammatory transcriptional programs.
- Immune spatial organization, if spatial data exist.
- Immune relationships conditional on PT differentiation.

Distinguish bulk transcriptomic deconvolution from directly measured immune-cell populations.

Avoid interpreting bulk RNA correlations as cell-level biological mechanisms.

### 5. Feasibility determination

Give a clear verdict:

`FEASIBLE_NOW`, `FEASIBLE_WITH_ADDITIONAL_DATA`, `PARTIALLY_TESTABLE`, or `NOT_CURRENTLY_TESTABLE`.

Explain exactly why.

Identify required datasets, additional measurements, study design, likely confounders, and validation requirements.

If feasible now, implement and run the most informative statistically defensible initial analysis, subject to available resources.

If not feasible, prepare an executable analysis specification rather than pretending it was tested.

Assess whether this direction should become the manuscript's central hypothesis, an additional result, or a proposed future investigation.

## Deliverables

Write:

`research_review/09_statistical_remediation.md`

`research_review/10_completed_analyses.md`

`research_review/11_hypoxia_feasibility.md`

`research_review/12_hypoxia_analysis_plan.md`

`research_review/13_reproducibility_manifest.md`

Also provide corrected analysis artifacts, tests, figures, and appropriately documented code changes.

---

# V. Agent OPUS_W — Scientific Integration and Research Manuscript

`opus_w` must synthesize the scientifically verified findings, not simply rewrite the existing research report.

Read and critically assess all agent deliverables, actual result files, figures, and manuscript drafts.

The finished manuscript must present a coherent scientific argument grounded in evidence.

**The following four-part scientific sequence is mandatory. Preserve its order.**

## PART 1 — Establish the Molecular Axis

The first central results section must establish the project's molecular and biological foundation.

Explain:

1. How the proximal-tubule differentiation or identity axis was defined.
2. What the frozen proximal-tubule identity score measures.
3. Which reference data and biological programs underlie the score.
4. Whether the score was defined independently of downstream evaluation outcomes.
5. How the score varies across patients and cohorts.
6. Its association with survival outcomes.
7. Its relationship to FAO, metabolic programs, and myeloid characteristics.

Explain the actual direction, effect sizes, uncertainty, and consistency of these associations.

Clarify whether the molecular axis reflects differentiation, tumor cellular composition, normal-tissue contamination, tumor progression, or a combination of these.

Do not imply that correlation establishes a mechanism.

The reader must understand what biological variation has been identified before the manuscript begins discussing morphology.

## PART 2 — Test Whether the Molecular Axis Is Morphologically Recoverable

The second central results section must evaluate whether histopathological images carry recoverable information about the molecular axis.

Explicitly document:

**A. Exact patient-to-slide matching**

Explain how molecular profiles were linked to WSI data.

Report match completeness, exclusions, ambiguous matches, multiple slides per patient, and relevant identifiers.

Ensure that multiple slides belonging to the same patient cannot contaminate training and evaluation partitions.

**B. Frozen RNA targets**

Explain which molecular targets were fixed before image-model fitting.

Distinguish a truly frozen externally defined molecular score from a target learned using evaluation patients.

**C. Image feature extraction**

Document the actual WSI preprocessing, tissue selection, tile extraction, feature aggregation, and frozen encoder.

Explain the use and limitations of Phikon-v2 or whatever image model the repository actually employs.

**D. Site-separated validation**

Describe exactly how sites, centers, patients, and slides were partitioned.

Evaluate site-held-out cross-validation and distinguish its claims from fully independent external testing.

**E. Simple versus complex models**

Compare the image-modeling approaches actually implemented.

Include appropriate simple baselines and more complex models where justified.

Assess whether complexity improves held-out performance or merely increases overfitting risk.

**F. Performance interpretation**

Report appropriate regression or classification metrics, uncertainty, cross-validation variation, and negative results.

Distinguish morphological recoverability from clinical utility and independent biological validation.

Do not overstate generalization.

## PART 3 — Test Competing Explanations

The third central results section must investigate whether the observed associations or image-based predictions can be explained by other variables.

Compare:

- Clinical characteristics.
- Tumor grade and stage, where available.
- Tumor purity.
- Normal-kidney contamination.
- Site or cohort effects.
- Relevant molecular covariates.
- Histological and image-derived features.
- Combinations of clinical and image features.

Determine whether image features provide measurable information beyond standard predictors.

Determine whether differentiation-associated morphology remains identifiable after accounting for obvious confounding explanations.

Use appropriate nested comparisons, cross-validated performance differences, adjustment models, and uncertainty estimates.

Make three concepts explicitly distinct:

**Association:** Whether variables show a statistical relationship.

**Discrimination or predictive recoverability:** Whether a model distinguishes or predicts outcomes in held-out observations.

**Independent validation:** Whether findings survive testing in genuinely independent, appropriately defined data.

Do not collapse these into a single claim.

Where only one form of evidence exists, say so.

## PART 4 — Explain the Network Investigation and Scientific Pivot

The fourth central results section must reconstruct the earlier network investigation.

Explain:

1. The original network-specific biological hypothesis.
2. Why it was initially plausible.
3. Which analyses tested it.
4. What the analyses actually found.
5. Why the original network-specific prediction failed, was unsupported, or remained inconclusive.
6. The patient-level single-cell findings.
7. Whether single-cell conclusions remain valid after accounting for within-patient dependence.
8. How those results changed the project's scientific direction.
9. Why differentiation and morphology became more informative research targets.

Present the failed or unsupported network hypothesis transparently.

Do not hide negative findings merely to produce a cleaner story.

Explain whether the transition to the differentiation/morphology framework was hypothesis-driven, exploratory, or post hoc.

A scientifically credible manuscript should make this evolution understandable.

---

# VI. Mandatory Hypoxia Investigation in the Final Manuscript

The manuscript must discuss the new research question:

**Among ccRCC tumors with similar proximal-tubule differentiation, could differences in hypoxia-associated molecular signaling account for heterogeneity in morphology and immune characteristics?**

The treatment of this question depends on the results of `opus_f`.

If the hypothesis was tested and the analysis is valid, include an appropriate results section with figures and explicit limitations.

If the analysis is preliminary, label it exploratory.

If the analysis is not yet executable or lacks appropriate data, discuss it as a biologically motivated, testable hypothesis or future direction.

Do not invent results to fill the manuscript.

The manuscript must explain:

- Why this hypothesis follows logically from the current findings.
- Whether hypoxia-associated signaling and PT differentiation can be distinguished empirically.
- Existing literature supporting or competing with the hypothesis.
- Whether the data support conditional relationships.
- Potential purity, stage, grade, site, and composition confounding.
- What further observations would strengthen or falsify the hypothesis.
- What experiments or independent cohorts would be required to establish a mechanistic interpretation.

Evaluate whether differentiation and hypoxia may represent complementary dimensions of ccRCC heterogeneity rather than competing subtype labels.

Do not claim discovery of a new subtype without independent evidence of a stable, biologically meaningful, reproducible tumor class.

---

# VII. Special Methodological Requirement — Phikon-v2

This issue deserves explicit, independent consideration in both the statistical audit and manuscript.

Phikon-v2 may have undergone self-supervised pretraining involving TCGA and CPTAC whole-slide images. Verify the precise facts using trustworthy documentation.

If evaluation slides were present during pretraining, then downstream site-held-out supervised cross-validation does not prove those images were unseen by the frozen encoder.

However, it may still assess generalization of newly trained downstream prediction mappings when their training and evaluation separation is otherwise correct.

Evaluate these distinctions carefully:

1. Exposure of images during foundation-model pretraining.
2. Exposure of molecular targets or outcome labels during supervised fitting.
3. Patient-level separation.
4. Slide-level separation.
5. Site-level separation.
6. Cohort-level independence.
7. Independence of the molecular target construction.
8. Independence of external validation data.

Determine whether any actual image or patient overlap can be verified, rather than assuming overlap solely from the names of the pretraining datasets.

Explain precisely what claims are and are not justified.

Distinguish transductive image exposure, downstream supervised leakage, ordinary domain transfer, and genuine independence.

Include an explicit methodological limitation where warranted.

Do not discard otherwise valid downstream analyses solely because the encoder may have encountered unlabeled images during pretraining. Instead, state the appropriate restricted interpretation.

---

# VIII. Scientific and Statistical Standards

All agents must follow the standards below.

## Evidence provenance

Every substantial result must be traceable through:

`Claim → Analysis → Code → Input dataset → Observational unit → Statistical method → Output → Figure/Table`

Maintain references to commit hashes, relevant code paths, cohort versions, sample sizes, and exact output artifacts.

Distinguish verified numerical results from interpretations and hypotheses.

## Reproducibility

Use fixed random seeds where appropriate.

Record software dependencies, execution commands, model checkpoints, dataset versions, and analysis configurations.

Preserve audit trails and avoid destructive modifications.

Add or repair tests for statistical and analytical code.

## Statistical interpretation

Do not confuse statistical significance with biological importance.

Report effect sizes and uncertainty.

Avoid inappropriate causal language.

Correct for multiplicity where applicable.

Evaluate sensitivity to plausible confounders.

Do not select the most favorable result from multiple unreported specifications.

Maintain an explicit distinction between exploratory analysis and confirmatory testing.

## Scientific writing

Do not manufacture novelty.

Do not claim mechanism from correlation.

Do not describe model performance as independent validation unless independence is defensible.

Do not ignore negative results.

Use precise terminology, realistic limitations, and verified citations.

Prefer a narrower defensible conclusion over an expansive unsupported one.

---

# IX. Required Figures and Tables

`opus_w` must inventory existing figures and determine which are usable, outdated, redundant, or statistically invalid.

Generate or commission corrected figures only from verified results.

Prioritize:

1. Molecular-axis definition and distribution.
2. Molecular associations with FAO, myeloid programs, and survival.
3. Patient-to-slide matching and evaluation design.
4. Image-based molecular recoverability and baseline comparisons.
5. Clinical, purity-adjusted, and image-feature comparisons.
6. Network investigation and patient-level single-cell evidence.
7. Hypoxia-centered exploratory results, if actually generated.

Exact figure selection should follow the available evidence.

All figures require descriptive captions, cohort/sample definitions, and appropriate uncertainty.

If an intended figure cannot be produced, document the missing evidence.

Do not fabricate plots or use hypothetical data as observed findings.

---

# X. Final Research Deliverables

The project must produce the following:

## 1. Full manuscript draft

`research_review/manuscript_draft.md`

Include:

- Scientific title.
- Abstract.
- Introduction.
- Materials and Methods.
- Results organized around the mandatory four-part narrative.
- Hypoxia hypothesis assessment in an appropriate evidence-based location.
- Discussion.
- Limitations.
- Conclusions.
- References.
- Figure and table callouts.

The draft should be substantive and publication-oriented.

Do not use placeholder statements for available verified results.

If an essential result is missing, identify the gap explicitly.

## 2. Supplementary methods and results

`research_review/supplementary_methods.md`

Provide detailed analytical methods, validation design, supplementary findings, sensitivity analyses, and reproducibility details.

## 3. Project status report

`research_review/project_status.md`

Explain:

- What the latest commit accomplished.
- What analyses currently exist.
- What has been validated.
- What was corrected.
- What was newly executed.
- Which results changed after correction.
- Which planned analyses remain incomplete.
- What the project actually establishes.
- What remains uncertain.
- What the next research steps should be.

## 4. Scientific novelty and project-value assessment

`research_review/scientific_assessment.md`

Evaluate:

- Reliability of the evidence.
- Methodological quality.
- Reproducibility.
- Novelty.
- Biological significance.
- Clinical relevance, if any.
- External validation.
- Research maturity.
- Potential publication contribution.
- Scientific limitations.

Provide both a skeptical assessment and a constructive path forward.

Do not equate analytical complexity with scientific contribution.

## 5. Prioritized research roadmap

`research_review/research_roadmap.md`

Separate:

**Immediate:** Necessary corrections and missing analyses that can be completed with existing resources.

**Near-term:** Hypothesis testing, robustness checks, and additional comparisons.

**Long-term:** Independent cohorts, orthogonal assays, external validation, and mechanistic investigations.

For each proposed analysis, specify:

- Hypothesis.
- Required data.
- Statistical methodology.
- Evaluation design.
- Anticipated limitations.
- What result would support the hypothesis.
- What result would weaken or falsify it.
- Estimated implementation difficulty or computational burden, where possible.

Prioritize scientific information gain rather than analytical volume.

---

# XI. Coordination and Execution Rules

1. Start `sonnet_a` and `sonnet_b` in parallel.
2. Require both agents to create inspectable reports.
3. Send `sonnet_a`'s statistical findings to `opus_f`.
4. Make relevant literature findings available to `opus_f` for the hypoxia feasibility assessment.
5. Give `opus_f` responsibility for all statistical corrections and analysis execution.
6. Wait for corrected analytical outputs before manuscript synthesis.
7. Provide `opus_w` with all validated research evidence.
8. Require `opus_w` to preserve the four-part scientific narrative.
9. Allow targeted follow-up investigations when contradictions appear.
10. Validate the final manuscript's numerical statements against actual analysis outputs.

The two Sonnet agents should not perform redundant repository investigations. Their responsibilities must remain distinct.

Likewise, `opus_f` and `opus_w` must not compete to own statistical conclusions: `opus_f` validates and produces results; `opus_w` evaluates their implications and writes them.

Do not spawn additional substantive research agents without necessity.

If the execution environment does not support concurrent subagents, execute the same four roles sequentially while preserving separate responsibilities and outputs. Disclose any model-assignment limitation.

Do not stop after writing an analysis plan. Execute the feasible work.

Do not silently modify the hypothesis or research objectives to fit favorable outcomes.

If the current repository state contradicts the proposed manuscript narrative, report that contradiction and revise the scientific interpretation rather than forcing the evidence into the requested storyline.

Keep every major numerical claim traceable.

---

# XII. Final Response

When the workflow is complete, return a concise but substantive research briefing addressing:

1. What was discovered in the latest commit and repository.
2. Which existing analyses were statistically sound or unsound.
3. What `opus_f` repaired and executed.
4. What the strongest confirmed findings are.
5. What the literature establishes about novelty and precedence.
6. How convincing the molecular differentiation axis is.
7. Whether morphology reliably recovers that axis.
8. Whether competing explanations account for the findings.
9. What the network investigation established and why the project pivoted.
10. Whether the proposed hypoxia-centered investigation is novel, feasible, and scientifically worthwhile.
11. What additional analyses are required, including exact study designs.
12. Whether the resulting manuscript is genuinely defensible and what would most improve it.

Provide paths to the manuscript, figures, corrected analysis artifacts, and agent reports.

Explicitly separate completed execution from proposed future work.

**Ultimate objective:** Determine what this ccRCC investigation has actually discovered, establish the provenance and statistical defensibility of its evidence, complete its unfinished analytical program, and produce a scientifically coherent manuscript that accurately communicates both its existing contributions and its most promising next hypothesis.

Begin the coordinated investigation now.
