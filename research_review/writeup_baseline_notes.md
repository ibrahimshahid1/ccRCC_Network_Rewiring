# Baseline for all remaining write-ups (set by the user, 2026-11-05)

The user asked that the write-ups be based on `/Users/ibrahimshahid/Downloads/SHAHIDIBRAHIM27410.pdf`.
That file is byte-identical to the 18-page `research_review/manuscript_draft.pdf` built at 19:57 from `manuscript_draft.tex`. A read-only snapshot of the PDF, TeX source, style file, bibliography and figures, with hashes, is in `research_review/baseline_manuscript/`. Compare against the snapshot, because `manuscript_draft.tex` can still change.

## Framing to follow
- Title: *Proximal-tubule-associated transcriptional variation in clear-cell renal cell carcinoma: benign renal admixture and prediction from diagnostic histology.*
- Three connected analyses: the molecular axis and its clinical associations; tissue-composition explanations from bulk and single-cell data; histological prediction across held-out tissue source sites.
- It keeps four things distinct: association, evidence against specific admixture models, predictive recovery, and incremental prognostic discrimination.
- PT expression and survival is explicitly not presented as a new discovery. The conclusion is constrained: a bulk transcriptional axis with an image-predictable component, cellular source and morphological basis unresolved, external pretraining-aware validation required.
- Co-expression and network work is secondary and lives in the supporting record, not the main results. This replaces the mandatory four-part Results order of the master prompt for the manuscript, because the user asked for it. The supplement must therefore actually carry the network evidence.

## Terms
| Use | Instead of |
|---|---|
| PT-associated expression; PT score | PT differentiation axis, as if differentiation were established |
| data-informed 10-gene PT score | pre-specified or frozen primary |
| non-PT nephron index; negative-control panel | benign index |
| measured non-PT nephron admixture does not fully account for | not explained by benign kidney |
| model-based benign-content estimate; modeled benign-attributable share | benign fraction, contamination rate |
| normal-kidney similarity proxy (Büttner-inspired, not a verified implementation of the S3 score) | Büttner score, S3 score |
| directionally consistent but imprecise; external molecular comparison | replication |
| site-held-out; within TCGA | validated, generalizes |
| image PT; MIL; mean-pooled ridge | image model, unqualified |
| secondary co-expression analyses | network layer |

## Notation and voice
- HR format: `HR, 0.637; 95% CI, 0.551–0.736`, followed by `483 patients, 164 deaths`. En dash inside intervals, except `−0.0155 to 0.0170` where a bound is negative.
- Greek rho for Spearman, r for Pearson, Delta C for discrimination, capital P, `clear-cell`, en dash in `RNA–image`, `PT–FAO`.
- First person plural, past tense in Methods and Results. Each interval is named for what it estimates: conditional site-cluster, seed range, partition percentile, refit interval. Keep the permutation P value tied to ridge.
- No draft markers, no repository paths, commit hashes, defect IDs or agent names in manuscript-facing text.
- Page style: `research_review/publication/journalstyle.sty`, compiled from `research_review/` with `pdflatex`, `biber` and `pdflatex` twice. `build_reports.sh` cannot build this style because of its relative graphics path.

## Open issues in the baseline, to resolve in the next revision and not silently
1. The Author Contributions section says details "require author confirmation before submission". The user must supply affiliation, contributions, funding, competing interests and the ethics statement.
2. The text cites Supplementary Figure S2, Supplementary Table S5 and "supporting material", and says the "existing supplementary information is supplied unchanged", but no supplement with that numbering exists. `supplementary_methods` must supply it, with numbering that matches.
3. The pre-specified decision table and its verdict of **mixture** are not stated. The text says only that fixed thresholds are retained in supporting analyses. The result must appear, at least in the supplement, as the verdict of record.
4. The new analyses (third RNA cohort, site heterogeneity, hypoxia) are not in it yet.

## Corrections this baseline implies elsewhere
- The all-patient ridge null mean is −0.05748, which rounds to −0.057 as the baseline says. `09_statistical_remediation.tex` and `ccRCC_PT_histology_manuscript.tex` say −0.058 and need correcting.
- Any statement that treats the repository's head-to-head comparator as the published Büttner S3 score must use the proxy wording, after checking `ccrcc_analysis/buttner_headtohead.py`.
