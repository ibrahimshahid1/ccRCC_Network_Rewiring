# Methods-decision memo — remediation round (2026-06-26)

Decisions for addressing the ten "Known violations" (README) / nine raised concerns.
Each decision lists the rationale and, where relevant, the supporting literature.

## 1 + 6. Patient-level single-cell inference (cell-independence + miscalibrated null)

**Decision.** Replace per-cell label permutation with **patient-as-unit** inference.

**Rationale.** Squair et al., *Confronting false discoveries in single-cell differential
expression*, Nat Commun 2021 (PMC8479118): single-cell methods that treat cells as
independent and ignore between-replicate (between-**patient**) variation are biased and
inflate false discoveries; the top methods aggregate cells into per-replicate pseudobulks
before testing. The current cell-level permutation null is the direct cause of the
798/800 "rewired" fraction (concern 6) — the inflated fraction *is* the symptom of the
mis-specified null.

**Data structure** (`scrna_panel.npz`):
- Malignant = **7 patients** (SS_2005/2006/2007/2017/2022/2023/2026; 192–3443 cells).
- Normal PT = **3 usable donors** (SS_2014=719, SS_2017=553, SS_2022=666; SS_2007 has 3 cells → drop).
- **SS_2017 and SS_2022 contribute both malignant and normal PT cells → within-donor paired** for those two (removes donor confounding).

**Design.**
- Unit of analysis = patient/donor. Per-patient within-module coordination `M(C,S)=mean|corr|`.
- Primary: 7 malignant vs 3 normal, **exact Mann–Whitney**; report all per-unit values and the
  "7/7 malignant above the normal envelope" statement.
- Paired sensitivity: within-donor coordination delta for SS_2017 and SS_2022.
- Per-gene rewiring reported as **cross-patient direction consistency**, not pooled cell p-values.
- Recalibrated null: within-patient cell permutation → per-patient null, combined across patients.

## 2. TCGA duplicate patients

**Decision.** Collapse to one sample per patient before all contrasts/Cox; keep the primary-tumor
`-01A` barcode in every case. The 5 duplicates are vial/sample-type repeats
(B2-5635, B2-5633, B2-3923, B2-3924 = 01A/01B; DV-A4W0 = 01A primary vs 05A). 538→533 tumors.

## 3. TOST equivalence margin (per-assay calibration)

**Decision.** Replace the fixed `0.30` (applied to both bulk log2-TPM and residualized single-cell)
with a **standardized, per-assay SESOI** margin: `margin_g = d* × SD_assay,g`, `d*` a fixed
standardized smallest-effect-of-interest (default 0.3–0.375), `SD` the pooled within-condition gene
SD computed **separately per assay**.

**Rationale.** Lakens 2017 (*Equivalence Tests*, SPPS) / Lakens, Scheel & Isager 2018: equivalence
bounds must equal the smallest effect size of interest, are ideally standardized, and must match the
measurement scale — a single raw bound across two different assay scales is not interpretable.

## 4. Equivalence multiplicity

**Decision.** BH-adjust the TOST equivalence p-values and propagate to the silent-shifter call;
report raw and adjusted. Expected direction: correction makes equivalence *harder* to declare →
strengthens "rewired-AND-DE, not silent."

## 5. Gene-panel selection circularity

**Decision.** (a) Single-cell **data-split**: select the variable panel on one split, test rewiring on
the held-out split. (b) Report sensitivity of the transition to panel size. (c) Document that
confirmatory analyses use a-priori biological gene sets and that single-cell discovery vs TCGA
validation are independent cohorts; verify the PT module was frozen before TCGA was used.

## 7. Stale artifacts

**Decision.** Add the missing aggressiveness-recurrence aggregator; regenerate every downstream
artifact from one method commit; add a provenance manifest (commit, params, input hashes, timestamps);
reconcile `survival_analysis.py` (currently a stale, null legacy 60-gene LIONESS score) with the live
PT-identity result in `bulk_module_test.py`.

## 8. Module multiplicity plan

**Decision.** Pre-declare families (Aim-1 axis correlations; module-endpoint tests; driver tests),
apply BH within each, fix primary vs secondary endpoints in a written analysis plan before re-running.

## 9. Clinical rigor

- **PH diagnostics.** Schoenfeld-residual tests (lifelines `proportional_hazard_test`) on every Cox;
  add stratification / time-interaction sensitivity if violated.
- **External validation = CPTAC ccRCC** (local, n=110). `clinical.csv` has "Overall survival, days",
  "Survival status (1, dead; 0, alive)", grade, stage, age, sex; RNA + protein available. Score the
  PT-identity module on CPTAC and run the adjusted Cox. Modest event count → framed as replication.

## Head-to-head network score (per user)

Build a per-patient **LIONESS within-module coordination** score in bulk TCGA and test incremental
prognostic value beyond the mean-expression module + FBP1 + HIF/glycolysis + clinical, using the
existing `lioness_node_strength` machinery. This is the "what does the network add" test.

---
*Sources:* Squair et al. 2021 Nat Commun (PMC8479118); Lakens 2017 SPPS / Lakens, Scheel & Isager 2018 AMPPS.
