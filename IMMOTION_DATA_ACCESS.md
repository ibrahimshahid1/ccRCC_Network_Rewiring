# E6 — Treated-cohort data access: IMmotion / JAVELIN (brief)

Status: 2026-07-01. Purpose: resolve the binding constraint on E6 (the treated-cohort
interaction, the only route to the word *predictive biomarker*). This brief maps what
is public vs. controlled, states what we actually need and why, gives an actionable
access path with a drafted request, and **pre-registers the interaction design now** so
that when data arrives the analysis is already frozen (the E6 forking-paths risk).

---

## 1. What we need, and why signature scores are not enough

The test that earns "predictive" is the treatment interaction:

```
PFS ~ arm + PT_state + arm:PT_state + covariates      (primary)
ORR ~ arm + PT_state + arm:PT_state + covariates      (secondary)
```

`arm:PT_state` is the biomarker term. The main effect of `PT_state` is only *prognostic*
(which TCGA already established, HR 0.64). To compute our `PT_state`
(`PT_identity_no_FBP1`, amplitude-controlled) on trial patients we need **per-patient,
per-gene tumor RNA**, plus **arm + PFS/ORR + clinical covariates**.

This is the crux: **published per-patient *signature scores* or cluster labels are not
sufficient** — we cannot recompute our own PT score from someone else's angiogenesis /
T-effector / myeloid summary numbers. Per-gene expression is required, and that is the
part held under controlled access.

## 2. Availability map (verified against primary sources)

| Cohort | Primary paper | Deposited | Accession | Access | Public layer |
|---|---|---|---|---|---|
| **IMmotion151** (Ph3, atezo+bev vs sunitinib, ~823 RNA tumors, 7 NMF clusters) | Motzer et al., *Cancer Cell* 2020 (PMC8436590) | RNA-seq, somatic alterations, clinical outcomes | **EGAS00001004353** | **Controlled** — Genentech data-access committee | Suppl. Table S1 (patient/tumor characteristics + outcomes + gene alterations), S3 (cluster gene/pathway level), S4 (subgroup PFS). **No per-gene expression.** |
| **IMmotion150** (Ph2, adds atezo monotherapy arm, ~165 atezo RNA) | McDermott et al., *Nat Med* 2018 (PMID 29867230) | Tumor transcriptome + WES + phenotype | **EGAS00001004343** (dataset **EGAD00001004183**) | **Controlled** — Genentech IMmotion150 data-access committee | Supplement only. No per-gene expression release. |
| **JAVELIN Renal 101** (Ph3, avelumab+axitinib vs sunitinib, n=886; "Renal 101 Immuno" 26-gene GES) | Motzer/Choueiri et al., *Nat Med* 2020 (PMID 32895571, PMC8493486) | Tumor RNA + WES + IHC | Sponsor-controlled (Pfizer) — **route not yet confirmed** (see §6) | **Controlled** | Signature *definitions* in paper. |

**Key negative finding.** Unlike the bladder-cancer trial IMvigor210 — which has a public
processed-expression R package (`IMvigor210CoreBiologies`) — **neither IMmotion trial has a
public processed-expression release.** CRI iAtlas is TCGA/PanCancer-based and does not host
IMmotion per-patient expression. There is no public shortcut to the interaction test.

## 3. What this means for E6

- The real interaction test is a **controlled-data** task, gated on the **Genentech
  data-access committee** (both IMmotion trials go through it). This is an application, not
  a download.
- **Recommended anchor = IMmotion151** for discovery: phase 3, best-powered, clean 2-arm
  contrast (atezo+bev vs sunitinib) that matches our directional hypotheses.
- **IMmotion150** as secondary/validation: smaller, but the atezo-monotherapy arm isolates a
  cleaner ICI signal.
- **JAVELIN Renal 101** as external validation: different regimen (avelumab+axitinib), so it
  tests generality of the VEGF-axis vs ICI-combination logic — pursue access separately.
- **Power reality (carry over from E6):** interactions need ~4× the n of a main effect. Even
  at n≈800 / 2 arms only *moderate* interactions are detectable. Declare the minimum
  detectable interaction up front (fill in §5 once n and event count are known).

## 4. Access path (actionable)

1. **EGA + Genentech DAC application** for `EGAS00001004353` (IMmotion151) and
   `EGAS00001004343` (IMmotion150). Typical requirements: named PI + institution, a short
   research proposal, IRB/ethics determination (or exemption), a signed data-use / transfer
   agreement, and a data-security attestation. Budget weeks-to-months for review.
2. **Parallel author/collaboration contact** (Genentech corresponding authors). A
   collaboration — or a share of *scored* signatures against outcomes — can be faster than a
   raw-data transfer and is worth opening in parallel.
3. **JAVELIN 101:** confirm the Pfizer data-request route (see §6) and treat as validation.

## 5. Pre-registration — FREEZE BEFORE touching any trial data

This is the part that converts E6 from a forking-paths hazard into a clean test.

**Frozen state operationalization.** `PT_state = PT_identity_no_FBP1` — the 11-gene PT
module minus FBP1 (`modules.PT_IDENTITY` \ {FBP1}), amplitude-controlled exactly as in
`pt_state_classifier.py`; **continuous**; scored on trial expression with the same
per-gene z-score → mean-module method (`modules.module_score`). Version the gene set in
`PROVENANCE.md` before any outcome analysis.

**Primary model (single pre-specified interaction).**
`PFS ~ arm * PT_state + age + sex + IMDC/MSKCC risk (+ sample site)`. Secondary: `ORR`
logistic, same terms. No other interaction is primary.

**Directional hypotheses** (from our TCGA/CPTAC axis map + published IMmotion biology, so
they are pre-committed, not fit):
- **PT-high = angiogenic / VEGF-ligand pole → relatively better on the VEGF-axis arm
  (sunitinib).** Mirrors the published IMmotion result that a high angiogenesis signature
  favors sunitinib.
- **PT-low / myeloid-inflamed pole → the ICI-combination-relevant / myeloid-mediated-
  resistance group.** Mirrors the published T-effector→atezo+bev and myeloid-inflammation
  resistance findings.
- Our own CPTAC replication supports the anchor: PT-low↔myeloid replicates (r=-0.34,
  p=3e-4); PT-high↔HIF/VEGF-ligand replicates (r=+0.26). endothelial/T-effector did **not**
  replicate — so the frozen directional claim rests on the myeloid and VEGF-ligand poles,
  not the vessel or T-effector axes.

**Minimum detectable interaction:** _TBD — compute from delivered n and event count before
unblinding._ Discovery = IMmotion151; validation = IMmotion150 and/or JAVELIN. **No
predictive claim without replication.**

## 6. Do-now, honest, no-DAC-required (positioning only)

While access is pending, one legitimate analysis needs nothing controlled:
- Take IMmotion151 published subgroup PFS (Suppl. Table S4) + the published
  angiogenesis / T-effector / myeloid signature *directions*, and check that our PT→axis map
  (PT-high↔angiogenic, PT-low↔myeloid) is **consistent** with which published clusters
  benefit from which arm.
- This is **corroboration/positioning, not the interaction test** — it uses their clusters,
  not our per-patient score. State that limitation wherever it appears.

## 7. Verification log (for §2 claims)

- **IMmotion151 `EGAS00001004353`** — verified from the paper's own *Data and Code
  Availability* statement: "RNA-seq, somatic alteration, and clinical outcomes data … are
  deposited in the European Genome-Phenome Archive under accession number EGAS00001004353."
  High confidence.
- **IMmotion150 `EGAS00001004343` / `EGAD00001004183`** — from the EGA dataset record
  ("Molecular and phenotypic data for patients enrolled in the IMmotion150 trial") and
  secondary confirmation; **re-check the accession on the EGA dataset page** before
  submitting the application. Medium-high confidence.
- **JAVELIN Renal 101 access route** — **not confirmed here** (the PMC page was bot-blocked
  during this pass). Action: read the *Data availability* section of PMID 32895571 directly
  and record the exact route (likely a controlled Pfizer / Vivli-type request).

---

## Drafted DAC request (drop-in proposal text)

> **Title.** Proximal-tubule differentiation state as a predictive axis for first-line
> therapy in metastatic clear-cell RCC.
>
> **Background & rationale.** In an independent single-cell + TCGA + CPTAC program we
> defined a network-derived proximal-tubule (PT) differentiation state. Loss of PT identity
> marks a 2-pole tumor axis — a differentiated / angiogenic / VEGF-ligand / oxidative pole
> and a dedifferentiated / myeloid-inflamed / mesenchymal pole — that is prognostic in TCGA
> KIRC beyond clinical stage, grade, purity, FBP1, and canonical HIF/glycolysis (Cox HR
> 0.64), and whose myeloid and VEGF-ligand poles replicate at the transcript level in CPTAC.
>
> **Objective.** Test whether the frozen, continuous PT-state score modifies treatment
> benefit — i.e. an `arm × PT_state` interaction for PFS (primary) and ORR (secondary) —
> in IMmotion151 (discovery) and IMmotion150 (validation).
>
> **Data requested.** Per-patient baseline tumor RNA-seq (gene-level), treatment arm,
> PFS/ORR, and standard clinical covariates (age, sex, IMDC/MSKCC risk, sample site).
>
> **Analysis.** The PT-state operationalization is frozen in advance (11-gene PT module
> minus FBP1, amplitude-controlled). Single pre-specified primary interaction; directional
> hypotheses pre-committed (PT-high → relatively better on the VEGF-axis arm; PT-low/myeloid
> → the ICI-combination-relevant group). Minimum detectable interaction computed before
> unblinding. No predictive claim without cross-cohort replication.
>
> **Team / governance.** [PI, institution, IRB determination, DUA signatory, security
> attestation — to complete.]

---

## Sources
- Motzer et al., *Molecular subsets in renal cancer determine outcome to checkpoint and angiogenesis blockade*, Cancer Cell 2020 — https://pmc.ncbi.nlm.nih.gov/articles/PMC8436590/ (data availability: EGAS00001004353)
- IMmotion150 EGA dataset record — https://ega-archive.org/datasets/EGAD00001004183 (study EGAS00001004343; McDermott et al., Nat Med 2018, PMID 29867230)
- Motzer/Choueiri et al., *Avelumab plus axitinib vs sunitinib: biomarker analysis of JAVELIN Renal 101*, Nat Med 2020 — https://pmc.ncbi.nlm.nih.gov/articles/PMC8493486/ (PMID 32895571)
- IMmotion151 final OS + molecular analysis — https://pmc.ncbi.nlm.nih.gov/articles/PMC8855230/
- CRI iAtlas (TCGA-based; not IMmotion per-patient expression) — https://pmc.ncbi.nlm.nih.gov/articles/PMC7658727/
