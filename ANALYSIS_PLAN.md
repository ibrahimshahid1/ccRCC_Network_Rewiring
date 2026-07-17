# Analysis plan — multiplicity families and endpoints (concern 8)

Declared so that the module/axis/survival analyses have a fixed family structure
and correction method rather than a post-hoc selection of significant tests.

## Primary endpoint
PT-identity (a-priori 11-gene module, mean-expression) prognostic for overall
survival in TCGA KIRC after age + sex + grade + stage + tumor-purity proxy.
Decision: Cox HR with 95% CI; PH checked (Schoenfeld); bootstrap OOB C-index gain.
Pre-specified as the single primary test (no correction needed).

## Family A — Aim-1 differentiation-metabolism axes (`module_axes.py`)
Members: PT-identity correlation with {hif_target, glycolysis, hypoxia_glycolysis,
mtor_stress, emt, angiogenesis, immune, stromal}, each unadjusted and partial
(purity+grade+stage+age+sex) = 16 tests. Correction: Benjamini-Hochberg across
all 16. Report q_unadj and q_adj.

## Family B — module clinical associations (`bulk_module_test.py`)
Members: {pt_identity, hypoxia_glycolysis} x {grade, stage} x {raw, purity-adj}
plus driver-mutation associations {VHL, PBRM1, BAP1, SETD2} x {2 modules}.
Correction: BH within Family B; report q.

## Family C — survival model ladder (`survival_full.py`)
Members: incremental terms M3–M7 (PT-identity, HIF/glycolysis, FBP1, PT-coordination).
The primary endpoint (PT-identity, M3) is pre-specified; M4–M7 are secondary and
reported with LR-test p-values, interpreted descriptively (hierarchical gatekeeping:
secondary terms examined only because the primary was significant).

## External replication (`cptac_external.py`)
CPTAC ccRCC (n~110, 21 deaths). Pre-specified: PT-identity RNA + protein Cox,
direction and effect-size replication. Underpowered for significance; not corrected.

## Single-cell (`scrna_patient_level.py`)
Patient-as-unit. Primary: glycolysis-module coordination, malignant vs normal,
exact Mann-Whitney (one-sided). Secondary modules reported with the same test;
interpreted descriptively given 7-vs-3 power.
