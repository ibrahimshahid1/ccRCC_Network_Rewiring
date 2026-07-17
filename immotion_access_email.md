# IMmotion151/150 data-access request — email draft

**Before sending — routing (pick the channel, or do all three):**
1. **EGA data-access committee** for dataset `EGAS00001004353` (IMmotion151) / `EGAS00001004343`
   (IMmotion150): open the dataset page on ega-archive.org and use its "Request Access" /
   DAC contact. This is the formal route.
2. **Corresponding author(s)** of Motzer et al., *Cancer Cell* 2020 (IMmotion151) and
   McDermott et al., *Nat Med* 2018 (IMmotion150) — take the address from the paper's
   corresponding-author footnote. This is the human "see what happens" route.
3. **Genentech / Roche clinical-study data request portal** (Vivli-style), if the DAC
   directs you there.

**Two honest tips that materially raise your odds:** (a) send from an **institutional
email**, not Gmail — data-access committees weight this heavily; (b) name a **PI / faculty
sponsor** and your **institution's IRB** status. If you don't have those yet, the realistic
first move is the collaboration framing below (ask to work *with* them), not a raw-data
transfer.

---

**Subject:** Data-access request — IMmotion151/150 tumor RNA-seq for a pre-specified biomarker analysis (proximal-tubule differentiation state in ccRCC)

Dear Dr. [corresponding author] / IMmotion data-access committee,

I am writing to request access to baseline tumor RNA-seq and outcome data from IMmotion151
(and, if possible, IMmotion150) for a single, pre-specified biomarker analysis in metastatic
clear-cell RCC. [One sentence on who you are: name, role, institution, PI/sponsor.]

In an independent analysis of single-cell (GSE159115), TCGA-KIRC, and CPTAC ccRCC data, we
defined a network-derived **proximal-tubule (PT) differentiation state**. Loss of PT identity
marks a two-pole tumor axis — a differentiated / angiogenic / VEGF-ligand / oxidative pole and
a dedifferentiated / myeloid-inflamed / mesenchymal pole. The continuous PT score is
prognostic for overall survival in TCGA-KIRC beyond stage, grade, tumor purity, FBP1, and
canonical HIF/glycolysis (Cox HR ≈ 0.64), and its myeloid and VEGF-ligand poles replicate at
the transcript level in CPTAC.

The question we cannot answer without a treated, randomized cohort is whether this state is
**predictive rather than only prognostic** — i.e. whether it modifies treatment benefit. We
would test a single pre-specified interaction:

> `PFS ~ arm + PT_state + arm:PT_state + covariates` (primary), and the analogous ORR model
> (secondary), with IMmotion151 as discovery and IMmotion150 as validation.

The PT-state operationalization is **frozen in advance** (an 11-gene PT module minus FBP1,
amplitude-controlled), with pre-committed directional hypotheses (PT-high → relatively better
on the VEGF-axis arm; PT-low/myeloid → the ICI-combination-relevant group), and no predictive
claim without cross-cohort replication. I am glad to share the full pre-registration.

Specifically, I am requesting: **per-patient baseline tumor RNA-seq (gene-level expression),
treatment arm, PFS/ORR, and standard clinical covariates** (age, sex, IMDC/MSKCC risk, sample
site). I am happy to complete the EGA data-access application, a data-use / transfer
agreement, IRB determination, and any security attestation you require, and to work under
whatever governance you prefer — **including as a collaboration with co-authorship** if that
is the more appropriate mechanism.

Thank you for considering this request, and for making the IMmotion molecular data available
to the research community. I would welcome the chance to discuss the analysis or adjust it to
fit your data-sharing framework.

With appreciation,

[Your name]
[Title / program, Institution]
[Institutional email · ORCID · PI or sponsor name]
