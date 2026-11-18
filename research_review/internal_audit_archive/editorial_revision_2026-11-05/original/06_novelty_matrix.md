# 06. Novelty matrix (sonnet_b, Stage 3)

Date: 2026-11-05. The project claims were read only after `05_literature_review.md` sections 1 to 8 were saved. Claims below are treated as unverified; I did not audit code or statistics and did not rerun anything. Numbers quoted from the project are copied from its reports, not recomputed.

Claim sources read: `results/hne_pt_morphology/runs/xps_2026-11-04_v1/CONTINUATION_REPORT.md` and its `results_report.md` header, `README.md` (top section), `PROJECT_REPORT_2026-08-24.md` (sections 1.1 to 1.4 and headings), `writeup/project_summary.tex` (abstract and conclusion), all `ccrcc_analysis/artifacts/*_report.md`. I did not read `writeup/scope_report.tex` or `network_information_bound.tex` beyond a grep, nor most of the 116 KB project report.

Reading guide. Classifications are those of Master Prompt III.C. Prior for "already known" is set high. A finding is labelled potentially novel only if my targeted searches failed to find a precedent, and the searches are listed in the appendix. All searches are weak evidence: PubMed free-text search ANDs every term, I read abstracts only, and Consensus returned at most 3 papers per call. "Not found" never means "does not exist".

Three distinct dimensions are kept apart in every row: **reproduction** (confirms known), **rigor** (method quality), **novelty** (new knowledge).

## A. Headline observations

1. The central finding (a proximal-tubule identity axis that is prognostic in TCGA-KIRC) is **previously established** twice for bulk TCGA data (Büttner 2015; Khalil 2026) and at single-cell level (Young 2018). The project's own head-to-head against Büttner finds equivalence, which agrees with this reading. The project's writeup says its contribution is "mechanistic and integrative, not a new biomarker"; that framing is consistent with the literature.
2. I found **no precedent** for (a) predicting a PT-identity score from H&E in ccRCC, and (b) the specific hypoxia-conditional-on-PT question. Both are absences from weak searches. (a) is a new target in an established genre (H&E to RNA programs, including a ccRCC conference abstract for Angio/Myeloid scores).
3. The project's statistically most defensible "novel-looking" pieces are negative or methodological results (network coordination adds nothing over mean expression; cell-level versus patient-level pseudo-replication; purity and amplitude controls). These are rigor, not biological novelty.
4. Khalil 2026 (Urol Oncol, retrieved from PubMed) is a very close recent precedent that the project's own bibliography did not appear to include (the DOI bibliography has no matching entry; I did not search the project's other documents for it).

## B. Matrix

Columns: finding as claimed | classification | closest precedents (with what was read) | precise difference | publication-value comment.

| # | Project finding (as claimed) | Classification | Closest precedents | Precise difference | Comment |
|---|---|---|---|---|---|
| 1 | An 11-gene PT-identity module (PCK1, FBP1, LRP2, CUBN etc.; primary version without FBP1) is prognostic in TCGA-KIRC (HR about 0.64 per SD, n=483 to 529, 164 to 173 events) and adjusted for grade, stage, ABSOLUTE purity. | **Previously established; independent reproduction.** | Büttner 2015 (`buttner2015`, abstract: similarity to proximal tubule, survival, validated independently, improves on ccA/ccB, ClearCode34 and clinicopathologic score). Khalil 2026 (`khalil2026tms`, abstract: PT identity score, HR 0.595/SD, adjusts for stage, purity, TMB, replicates in E-MTAB-1980 and CPTAC-3). | Project: 11 hand-picked genes versus Büttner's genome-wide similarity (17,321 genes by the project's writeup) and Khalil's GTEx PCA centroid. Project's own test: PT module added over Büttner gives +0.004 OOB C-index, CI spans zero. | Not publishable as a prognostic finding. Value is interpretability and a sanity-check reproduction. |
| 2 | PT identity falls with grade and stage; lower in SETD2-mutant, higher in VHL/PBRM1-mutant (bulk). | **Previously established / reproduction.** | Khalil 2026 (falls with ISUP grade, BAP1 lower, PBRM1 higher). Wettersten 2015 (`wettersten2015`, grade-dependent metabolic shift). TCGA 2013 (`tcga2013ccrcc`; aggressive tumours show metabolic shift, m1/ccA better survival). | The VHL-mutant higher PT association is odd to interpret (VHL is nearly universal in ccRCC; mutant vs wild-type comparison in 172 versus 200 tumours reflects detection and purity, not obviously biology); not examined in the literature I read. | Reproduction only. |
| 3 | PT identity is a FAO/oxidative signature (RNA r=+0.72 with a FAO module; +0.63 after amplitude control). | **Previously established (qualitatively); independent reproduction.** | Du 2017 (`du2017cpt1a`, CPT1A repressed by HIF1/HIF2, lipid droplets); Hakimi 2016 and Wettersten 2015 (loss of oxidative metabolism with progression); TCGA 2013 (down-regulated TCA/AMPK). | The specific quantification of FAO gene-set correlation with an 11-gene PT module. Caveat for audit: both modules are renal/mitochondrial metabolic genes expressed in proximal tubule, so a correlation can arise from normal-kidney content (benign admixture) as well as tumour dedifferentiation. | Not new. The amplitude-control framing is rigor. |
| 4 | PT-low pole is myeloid/EMT/stromal (bulk, TCGA r about -0.2 after adjustment; CPTAC RNA r=-0.32 to -0.35, n=109). | **Independent reproduction of a known qualitative picture; at best a new association using existing data.** | IMmotion150 (`mcdermott2018`, myeloid signature differentially associated with PFS); Motzer 2020 (`motzer2020cancercell`, seven subsets with distinct angiogenesis, immune, metabolism, stromal programs); Braun 2021 (`braun2021cancercell`, M2-like macrophages increase with stage); Rhee 2018 (immune genes inversely related to purity). | Project relates a PT-identity axis to a myeloid signature. I found no paper doing that exact correlation. But advanced stage, higher grade, lower purity and more immune/stromal content go together, so the correlation could be generic. The project partially adjusts (infiltration, grade, stage). | Low-to-moderate value. Not a mechanism. |
| 5 | PT-high tumours have higher angiogenesis/HIF-target/VEGF-ligand scores (r about +0.48 to +0.49 adjusted; lower after amplitude control: +0.19 to +0.30). Project rejects its earlier "PT-low = HIF/glycolytic" shorthand. | **New association using existing data (not independently replicated).** CPTAC RNA does not replicate the Angio link (r=+0.02 to +0.06, p about 0.5 to 0.8), though HIF target r=+0.22 (p=0.02) does. | Gordan 2008 (`gordan2008`), TCGA 2013 and ccA/ccB literature relate differentiated/angiogenic states; Motzer 2020 (angiogenesis subsets). I read abstracts only and could not confirm from them that angiogenesis tracks differentiation in published subtypes. | The positive HIF-vs-PT correlation is plausible if HIF targets partly reflect normal-kidney and endothelial content. The CPTAC non-replication of the angiogenesis link weakens the claim. | Treat as exploratory. Must not be called a replicated result. |
| 6 | Four-state classifier (PThi/VEGF etc.) and survival by state. | **Unsupported novelty claim** (project itself concludes "continuum is the honest representation": k=3 unstable, PAC 0.245, ARI 0.33 TCGA to CPTAC). | IMmotion/Motzer subsets (angiogenesis/immune/myeloid groups). | Project's states are quantile-style cuts, not stable clusters. | Do not publish states. Continuum is fine. |
| 7 | Single-cell: malignant versus normal-PT shows **glycolytic coordination gain** (7/7 malignant patients above max normal donor; exact p=0.0083; n=7 patients, 3 normal donors); PT-identity coordination not significant (1/7). | **Novel hypothesis requiring validation (weak).** | No ccRCC precedent found for module-coordination gain. Single-cell association measures are method-sensitive (Skinnider 2019, `skinnider2019`, abstract). Bulk co-expression is composition-confounded (Bruns 2025, `bruns2025`; Aran 2015). Glycolytic upregulation in ccRCC itself is established (TCGA 2013; Wettersten 2015). | The new element is coordination (mean within-module correlation) of glycolysis genes rather than their mean. Only 7 patients and 3 donors, one donor with 3 cells, malignant versus normal-PT cells differ in type, count and depth; mean-expression rise alone can raise within-module correlation in sparse counts. These alternative explanations are not excluded in the artifacts I read. The project's own timing analysis ("coordination before level") is a null/fragile result by its own verdict. | Hypothesis-level only. A reviewer would ask for depth/dropout controls. |
| 8 | Per-patient network-coordination (LIONESS) adds no prognostic value over mean expression; information-theoretic ceiling theorem. | **Methodological extension / negative result.** I did not read the proofs. | Differential co-expression is established (de la Fuente 2010; Tesson 2010; Chowdhury 2020 survey). The literature I read warns that bulk co-expression changes can reflect composition (Bruns 2025). I found no paper with the same formal ceiling. | Project contribution is a worked, calibrated negative result in ccRCC. | Useful as a cautionary methods note, not as a biological discovery. |
| 9 | "Silent shifter" concept (rewiring with positive TOST equivalence of mean) and a calibrated rewiring statistic with synthetic planted-truth gates. | **Methodological extension (novelty of the TOST filter unverified).** | de la Fuente 2010 argues differential networking captures changes missed by differential expression; DiffCoEx (Tesson 2010). My post-claim searches for "differential co-expression without differential expression" and "TOST equivalence + differential correlation" returned nothing relevant (weak). | The explicit equivalence test on the mean is the stated new part. The conceptual idea that connectivity can change without mean change is not new. | Methods-level at best; the project reports it was answered "largely in the negative". |
| 10 | Tumour-to-macrophage ligand-receptor: PT-low patients show higher potential for LGALS9-CD44 and SPP1-CD44 (n=7 patients; 1 pair passes q<=0.10; random-pair best-pair p=0.042; mean p=0.144). | **Unsupported novelty claim; hypothesis only.** | SPP1+ TAMs in ccRCC (Vuong 2026, `vuong2026`, abstract); TREM2 macrophages and high-grade ccRCC (Raghubar 2023, `raghubar2023`); tumour-epithelium effects on immune infiltration (Zhang 2021 PNAS). | n=7 and a permutation of 7 patient scores; selection of 44 pairs. | Do not present as a finding. |
| 11 | **H&E to PT identity:** frozen Phikon-v2 plus attention MIL, Spearman 0.479 (site-bootstrap CI 0.410 to 0.539), n=510; mean-pool ridge 0.457; MIL minus ridge Δρ 0.022 (CI -0.013 to 0.065); beats grade/stage/site/ABSOLUTE baseline by Δρ 0.199 (CI 0.117 to 0.301, n=469). | **Methodological application / independent reproduction of an established genre on a new target.** For the specific target (PT identity from ccRCC H&E) I found no precedent; weak search. | HE2RNA (`schmauch2020he2rna`), SEQUOIA (`pizurica2024sequoia`), tRNAsformer, Fu 2020 (`fu2020`: expression-histology associations "reflect tumor composition"); ccRCC: Hassanpour 2022 abstract (angio r 0.65, myeloid r 0.10, 202-slide test set); Marostica 2021; Acosta 2022. Nuclear grade from WSI (Zheng 2025). | Target is a short renal-differentiation module, not Angio. Because PT identity is strongly tied to grade and to tumour versus benign composition, the recovered signal may largely reflect grade-associated nuclear and cytoplasmic morphology and composition. The project's baseline adjustment (grade, stage, site, ABSOLUTE) addresses part of this. Also the encoder was exposed to TCGA images (file 07), single cohort, no external image cohort. | Moderate as an internal proof of concept. Needs an independent image cohort not in PANCAN-XL. |
| 12 | Image-predicted PT associates with survival (HR/SD 0.654, 95% CI 0.555 to 0.772, +ABSOLUTE; incremental OOB ΔC 0.0199, interval -0.0218 to 0.0447). | **Independent reproduction (weak); incremental value unestablished.** | Cheng 2017, Tabibu 2019, Marostica 2021 (image-based prognosis in ccRCC). | The project itself marks incremental discrimination as uncertain. | Not novel; honest interval already reported. |
| 13 | H3: image-predicted PT-FAO coupling r=0.916 versus RNA 0.72 ("amplified, not quantitatively reproduced"). | **Unsupported novelty claim; expected artifact of shared latent factor in predictions.** | General principle: predicted outputs from one shared representation correlate more than the targets. I did not retrieve a paper stating it, so label this my inference. | n/a | Do not present as biological coupling. |
| 14 | Hypoxia-centered hypothesis (Master Prompt IV.C): variation in hypoxia signalling among tumours with similar PT differentiation explains morphology and immune differences. | **Novel hypothesis requiring validation. No direct precedent found (weak absence).** The prior that bits of it are already known is high. | HIF-1 vs HIF-2 subtypes among VHL-deficient tumours (Gordan 2008); 14q/HIF1A (Shen 2011, Monzon 2011; contested by Shenoy 2020); HIF to FAO (Du 2017); hypoxia and SPP1+ TAMs (Vuong 2026); PT identity prognosis (Büttner 2015, Khalil 2026); H&E-to-hypoxia in breast (Manescu 2025). | No retrieved paper conditions on PT differentiation. Key conceptual risk: in VHL-null ccRCC, Buffa/Winter/Ragnum-type signatures built from HIF targets probably read constitutive HIF output rather than oxygen tension (my inference from signature construction; Vuong 2026 says "pseudohypoxic" and uses SPP1+ TAMs as "a proxy of true hypoxia"). The residual after PT adjustment may therefore be HIF isoform dominance, 14q status, vascular content or necrosis, not hypoxia. | Feasible and plausibly publishable as a stated-with-caveats exploratory analysis; claim of novelty must be restricted to "not found in our search". |
| 15 | Benign PT admixture as a confound (project's own analysis). | **Previously recognised confounder, rigor not novelty.** | Aran 2015 (purity confounds correlations and clustering), Yoshihara 2013, Rhee 2018 (purity effect on OXPHOS and immune genes). I found no ccRCC-specific benign-nephron admixture study. | The project notes ABSOLUTE/CPE do not identify benign PT contamination specifically and proposes a pathology pilot and deconvolution. | The unresolved item that most limits every PT-related claim: PT-high may partly mean "more normal kidney". |

## C. Interpretation of the pattern

- Strongest literature-supported conclusion: the project reproduces, with sensible controls, an axis already described. Its value for publication is as a careful reproduction plus the H&E recoverability result, not as new biology.
- What could be genuinely new if it holds up: (i) PT identity recoverable from routine H&E (row 11), and (ii) the hypoxia-conditional question (row 14). Both need independent validation, and (ii) needs a definition of hypoxia that separates HIF output from oxygen tension.
- What the project should not claim as novel: PT-prognosis (rows 1, 2), PT-FAO (row 3), PT-myeloid (row 4, only qualitatively new), coupling amplification (row 13), ligand-receptor (row 10), state classifier (row 6).

## D. Searches supporting claims of absence

Absence claims: "no ccRCC H&E-to-PT-identity precedent", "no hypoxia-conditional-on-PT precedent", "no ccRCC module-coordination precedent", "no TOST + differential correlation precedent", "no ccRCC benign-admixture study". Queries are in the appendix. For each, the relevant queries returned zero hits or irrelevant hits; because PubMed ANDs all terms and many of my queries were long, zero-hit results are low-sensitivity. Consensus (3 papers per query) found the Hassanpour abstract and Acosta/Chen deep-learning papers but no PT or hypoxia H&E papers.

## E. Unverified or unreachable

- Hassanpour 2022 is a meeting abstract; its DOI and full text were not retrieved (Consensus record only).
- I did not read abstracts for Kaelin 2008, Turajlic 2018 or Gerlinger 2012 (PMIDs matched by citation only).
- Full texts were not read except TCGA 2013 (PMC) and Phikon-v2 (arXiv PDF).
- I did not read `scope_report.tex`, `network_information_bound.tex` beyond grep, or most of the 116 KB project report.
- Assumed to be real but not checked here: the claim that the project's IMmotion, JAVELIN gene lists reproduce the published signatures (I did not retrieve the published gene lists; abstracts do not list genes).

## Appendix: search log (query, tool, date)

All searches dated 2026-11-05. "PubMed E-utilities" means `esearch` through Bash (NCBI), sorted by relevance, with the number of hits shown. Entries after the marker "POST-CLAIM" were run after reading the project claims.
- PubMed E-utilities esearch | ccRCC AND HNF4A | count 5
- PubMed E-utilities esearch | clear cell renal cell carcinoma AND (dedifferentiation OR "kidney identity") AND (transcriptome OR "gene expression") AND survival | count 12
- PubMed E-utilities esearch | Tissue Memory Score proximal tubular identity ccRCC | count 1
- PubMed E-utilities esearch | ccRCC AND (HNF4A OR HNF1B OR "hepatocyte nuclear factor") AND renal cell carcinoma | count 16
- PubMed E-utilities esearch | renal cell carcinoma AND "fatty acid oxidation" AND (CPT1A OR "lipid metabolism") AND clear cell AND prognosis | count 4
- PubMed E-utilities esearch | Hakimi metabolomic ccRCC glutamine metabolism pathway Cancer Cell 2016 | count 0
- PubMed E-utilities esearch | Ricketts metabolic landscape kidney cancer TCGA Cell Reports 2018 | count 0
- PubMed E-utilities esearch | clear cell renal cell carcinoma macrophage AND (differentiation OR metabolic) AND tumor-intrinsic AND single-cell | count 1
- PubMed E-utilities esearch | ccRCC tumor-associated macrophages stage grade bulk deconvolution CIBERSORT prognosis | count 0
- PubMed E-utilities esearch | ccRCC CPT1A fatty acid oxidation downregulation Du Nat Med 2017 | count 0
- PubMed E-utilities esearch | HIF-2alpha HIF-1alpha clear cell renal cell carcinoma VHL oncogenic tumor suppressor | count 20
- PubMed E-utilities esearch | HIF1A tumor suppressor renal cell carcinoma chromosome 14q loss | count 4
- PubMed E-utilities esearch | pseudohypoxia VHL renal cell carcinoma hypoxia signature | count 0
- PubMed E-utilities esearch | Buffa hypoxia metagene Winter hypoxia signature | count 2
- PubMed E-utilities esearch | Ragnum hypoxia signature prostate | count 5
- PubMed E-utilities esearch | pimonidazole renal cell carcinoma hypoxia | count 7
- PubMed E-utilities esearch | belzutifan HIF-2alpha inhibitor von Hippel-Lindau | count 64
- PubMed E-utilities esearch | Large meta-analysis of multiple cancers reveals a common, compact and highly prognostic hypoxia metagene | count 1
- PubMed E-utilities esearch | hypoxia signature renal cell carcinoma TCGA KIRC prognosis Buffa | count 0
- PubMed E-utilities esearch | hypoxia gene signature clear cell renal cell carcinoma HIF activity VHL mutation expression | count 7
- PubMed E-utilities esearch | clear cell renal cell carcinoma "hypoxia" signature immune infiltration TCGA | count 7
- PubMed E-utilities esearch | "HIF-2α" "HIF-1α" ccRCC subtype gene expression signature hypoxia tumor microenvironment | count 0
- PubMed E-utilities esearch | HE2RNA transcriptome-wide expression prediction histology | count 0
- PubMed E-utilities esearch | Schmauch deep learning model to predict RNA-Seq expression of tumours from whole slide images | count 1
- PubMed E-utilities esearch | Integrating spatial gene expression and breast tumour morphology via deep learning | count 2
- PubMed E-utilities esearch | tRNAsformer | count 1
- PubMed E-utilities esearch | SEQUOIA transformer spatially resolved gene expression whole slide images | count 1
- PubMed E-utilities esearch | Hierarchical image pyramid transformer | count 43
- PubMed E-utilities esearch | Pan-cancer image-based detection of clinically actionable genetic alterations | count 2
- PubMed E-utilities esearch | Kather deep learning microsatellite instability histology | count 16
- PubMed E-utilities esearch | Fu pan-cancer computational histopathology reveals mutations tumor composition and prognosis | count 1
- PubMed E-utilities esearch | renal cell carcinoma deep learning H&E prediction of molecular subtype OR gene expression OR "angiogenesis" | count 2100288
- PubMed E-utilities esearch | ccRCC whole slide image HIF OR hypoxia deep learning | count 194
- PubMed E-utilities esearch | clear cell renal cell carcinoma nuclear grade deep learning whole slide image survival | count 4
- PubMed E-utilities esearch | Tabibu classification of renal cell carcinoma histopathology deep learning | count 1
- PubMed E-utilities esearch | Marostica Development of a histopathology informatics pipeline for classification and prediction of clinical outcomes in subtypes of renal cell carcinoma | count 1
- PubMed E-utilities esearch | Phikon self-supervised vision transformer histopathology pan-cancer TCGA benchmarks Filiot | count 0
- PubMed E-utilities esearch | foundation model pathology UNI general-purpose | count 3
- PubMed E-utilities esearch | Virchow foundation model pathology | count 128
- PubMed E-utilities esearch | Prov-GigaPath whole-slide foundation model | count 11
- PubMed E-utilities esearch | CONCH vision-language pathology | count 6
- PubMed E-utilities esearch | benign kidney contamination tumor purity renal cell carcinoma TCGA normal tissue admixture | count 0
- PubMed E-utilities esearch | Estimating tumour purity from gene expression ESTIMATE stromal immune | count 136
- PubMed E-utilities esearch | Systematic pan-cancer analysis of tumour purity | count 19
- PubMed E-utilities esearch | consensus measurement of tumor purity ABSOLUTE | count 2
- PubMed E-utilities esearch | differential coexpression analysis cancer | count 4299
- PubMed E-utilities esearch | Skinnider evaluating measures of association for single-cell transcriptomics | count 1
- PubMed E-utilities esearch | single-cell co-expression network inference dropout depth spurious correlation | count 0
- PubMed E-utilities esearch | gene co-expression network ccRCC differential network rewiring WGCNA | count 0
- PubMed E-utilities esearch | clear cell renal cell carcinoma co-expression module hub genes TCGA WGCNA | count 15
- PubMed E-utilities esearch | Understanding the pitfalls of co-expression analysis scRNA-seq | count 0
- PubMed E-utilities esearch | HIF-alpha effects on c-Myc distinguish two subtypes of sporadic VHL-deficient clear cell renal carcinoma | count 1
- PubMed E-utilities esearch | Chromosome 14q loss defines a molecular subtype of clear-cell renal cell carcinoma associated with poor prognosis | count 1
- PubMed E-utilities esearch | HIF-1alpha HIF-2alpha expression immunohistochemistry clear cell renal cell carcinoma prognosis | count 13
- PubMed E-utilities esearch | VHL mutation status HIF target gene expression heterogeneity clear cell renal cell carcinoma tumors | count 3
- PubMed E-utilities esearch | TREM2 OR "lipid-associated macrophages" clear cell renal cell carcinoma | count 12
- PubMed E-utilities esearch | clear cell renal cell carcinoma tumour-associated macrophages metabolic fatty acid tumor cell crosstalk single-cell | count 0
- PubMed E-utilities esearch | From differential expression to differential networking identification of dysfunctional regulatory networks in diseases | count 78
- PubMed E-utilities esearch | DiffCoEx a simple and sensitive method to find differentially coexpressed gene modules | count 1
- PubMed E-utilities esearch | differential co-expression analysis review gene networks disease | count 50
- PubMed E-utilities esearch | cell type composition confounds gene co-expression bulk tissue | count 3
- PubMed E-utilities esearch | data leakage pathology foundation models pretraining TCGA downstream evaluation | count 0
- PubMed E-utilities esearch | pathology foundation model benchmark independent cohorts pretraining data overlap | count 0
- PubMed E-utilities esearch | Phikon self-supervised learning with vision transformers on histology images pan-cancer | count 0
- PubMed E-utilities esearch | ccRCC single-cell tumor cell programs proximal tubule-like OR "PT-like" malignant cells | count 4
- PubMed E-utilities esearch | renal cell carcinoma spatial transcriptomics tumor cell differentiation macrophage hypoxia | count 0
- PubMed E-utilities esearch | IMmotion151 angiogenesis score myeloid score ccRCC biological subtypes | count 0
- PubMed E-utilities esearch | clear cell renal cell carcinoma ClearCode34 OR ccA ccB proximal tubule metabolism differentiation | count 16
- PubMed E-utilities esearch | Angiogenesis gene signature H&E deep learning renal cell carcinoma | count 0
- PubMed E-utilities esearch | kidney cancer "tumor purity" OR "normal kidney contamination" bulk RNA-seq benign adjacent | count 0
- PubMed E-utilities esearch | TCGA KIRC normal adjacent tissue contamination tumor expression benign nephron | count 0
- PubMed E-utilities esearch | Pan-cancer analysis of whole genomes histology gene expression correlation spatial transcriptomics kidney tumor | count 0
- PubMed E-utilities esearch | spatial transcriptomics clear cell renal cell carcinoma hypoxia macrophage | count 3
- PubMed E-utilities esearch | Hypoxia gene signature does not reflect HIF activity VHL-deficient OR pseudohypoxia kidney cancer | count 2428
- PubMed E-utilities esearch | HIF-2α target gene signature predicts response belzutifan OR PT2385 biomarker ccRCC | count 3
- PubMed E-utilities esearch | Grade-dependent metabolic reprogramming in kidney cancer revealed by combined proteomics and metabolomics analysis | count 1
- PubMed E-utilities esearch | clear cell renal cell carcinoma angiogenesis signature tumor grade differentiation inversely proximal tubule genes | count 0
- PubMed E-utilities esearch | renal cell carcinoma EPAS1 HIF2A expression tumor grade stage TCGA transcriptomic hypoxia score | count 0
- PubMed E-utilities esearch | hypoxia score angiogenesis score immune infiltration clear cell renal cell carcinoma VHL | count 0
- PubMed E-utilities esearch | ccRCC hypoxia macrophage infiltration SPP1 tumor | count 1
- PubMed E-utilities esearch | renal cell carcinoma histology image hypoxia OR HIF prediction OR "hypoxic" deep learning H&E | count 8
- PubMed E-utilities esearch | Computational pathology prediction of gene expression signatures renal cell carcinoma TCGA histology | count 23
- PubMed E-utilities esearch | HIF target genes CA9 expression ccRCC prognosis morphology necrosis | count 0
- PubMed E-utilities esearch | H&E image features predict transcriptional programs spatial transcriptomics kidney cancer | count 0
- PubMed E-utilities esearch | Mapping the cell of origin of clear cell renal cell carcinoma OR "cellular origin" proximal tubule PAX8  | count 0

**POST-CLAIM (everything below was run after reading the project claims; the last five are metadata lookups)**

- PubMed E-utilities esearch | ccRCC ccA ccB subtype angiogenesis fatty acid metabolism hypoxia genes enriched | count 0
- PubMed E-utilities esearch | clear cell renal cell carcinoma myeloid inflammation signature poor prognosis grade angiogenesis inversely | count 0
- PubMed E-utilities esearch | renal cell carcinoma FBP1 loss HNF4A proximal tubule gluconeogenesis tumour suppressor lipid | count 0
- PubMed E-utilities esearch | IMmotion150 OR IMmotion151 angiogenesis myeloid signature tumour grade OR differentiation OR sarcomatoid | count 2212466
- PubMed E-utilities esearch | deconvolution ccRCC bulk RNA-seq normal kidney epithelium proportion tumour microenvironment CIBERSORT | count 0
- PubMed E-utilities esearch | differential co-expression genes without differential expression mean expression unchanged connectivity change | count 0
- PubMed E-utilities esearch | TOST equivalence test gene expression differential correlation | count 0
- PubMed E-utilities esearch | single-cell malignant versus normal co-expression module coordination increase cancer glycolysis | count 0
- PubMed E-utilities esearch | SPP1 CD44 macrophage tumour cell ligand receptor renal cell carcinoma | count 1
- PubMed E-utilities esearch | Acosta[Author] AND intratumoral resolution of driver gene mutation heterogeneity in renal cancer using deep learning | count 1
- PubMed E-utilities esearch | Deep Learning-Based Classification of Epithelial-Mesenchymal Transition for Predicting Response to Therapy in Clear Cell Renal Cell Carcinoma | count 1
- PubMed E-utilities esearch | Von Hippel-Lindau protein signalling in clear cell renal cell carcinoma Nature Reviews Urology | count 4
- PubMed E-utilities esearch | Contrasting properties of hypoxia-inducible factor 1 (HIF-1) and HIF-2 in von Hippel-Lindau-associated renal cell carcinoma | count 1
- PubMed E-utilities esearch | Estimating clear cell renal cell carcinoma transcriptomic signatures using machine learning and histopathology images | count 1

Other tool calls (not counted above):
- PubMed MCP `lookup_article_by_citation` (journal, year, volume, first page, author) for: TCGA 2013, Brannon 2010, Beuselinck 2015, Brooks 2014, McDermott 2018, Motzer 2020 (Cancer Cell), Clark 2019, Krishna 2021, Bi 2021, Li 2014 FBP1, Hakimi 2016, Ricketts 2018, Braun 2020, Motzer 2020 (JAVELIN), Obradovic 2021, Au 2021, Gordan 2007, Chen 2016, Cheng 2017, Du 2017, Lu 2024 (CONCH), Kaelin 2008, Gerlinger 2012, Turajlic 2018 (2026-11-05, before the claims were read). A Wettersten 2017 citation guess returned NOT_FOUND; the actual paper is Wettersten 2015.
- PubMed MCP `search_articles`: natural-language queries for TCGA 2013, Young 2018, PT differentiation, Zhang 2021, Mapping single-cell kidney (Li 2022), Braun 2021, Bi 2021 (2026-11-05, before the claims were read). The query translation ANDed all terms, so these were used only to locate PMIDs.
- Consensus `search` (3 results each, no filters): "H&E whole slide image prediction of gene expression clear cell renal cell carcinoma deep learning"; "hypoxia signature in VHL-deficient clear cell renal cell carcinoma HIF-1 versus HIF-2 pseudohypoxia"; "differential co-expression network rewiring cancer single-cell dropout pitfalls" (2026-11-05, before the claims were read).
- bioRxiv/medRxiv `get_preprint` DOI 10.1101/2023.07.21.23292757 (Phikon v1). arXiv listing page for 2206.02647 (HIPT) via curl; arXiv PDF 2409.09173 (Phikon-v2) via WebFetch then local pdftotext; Hugging Face model card, API, commit list, raw `preprocessor_config.json` and raw README via WebFetch; PMC XML for TCGA 2013 (PMC3771322) via NCBI efetch.
