# 05. Independent literature review (sonnet_b, Stage 1)

Author: `sonnet_b`. Date of searching: 2026-11-05.
Stage-1 independence: this document (sections 1 to 8) was written from the questions in Master Prompt Section III.A only. I had NOT opened the repository's README, reports, writeups, artifacts or results when it was written. Section 9 is a post-claim addendum (marked as such) added after Stage 3.

## How evidence was gathered, and what each citation rests on

- Every reference below was retrieved during this run. Tools: NCBI PubMed (via the PubMed MCP `lookup_article_by_citation` and via E-utilities `esearch`/`efetch` from Bash), Consensus (3 results per call), bioRxiv/medRxiv API, the arXiv listing page, Hugging Face (model card, API, commit list, raw `preprocessor_config.json`), and PMC full text (TCGA 2013).
- "Abstract" means I read the abstract text returned by the tool. "Full text" means I read body text. I read **abstracts only** for everything except TCGA 2013 (PMC full text, used for the m1 to m4 statement) and the Phikon-v2 arXiv PDF (full text, used in file 07). No claim below should be read as resting on more than that.
- PubMed keyword search was poor (it ANDs every term). Hence absence in my searches is weak evidence, see file 06 for the logged queries.
- Citation keys refer to `08_verified_references.bib`.
- Items marked **PREPRINT** are not peer reviewed. Items marked **CONFERENCE ABSTRACT** are not full papers.

## 1. ccRCC molecular heterogeneity: classifications, differentiation, VHL/HIF, metabolism

**Transcriptomic subtypes.**
- Brannon 2010 (`brannon2010`, abstract): unsupervised consensus clustering of expression arrays defined two ccRCC subtypes, ccA and ccB, with different survival.
- ClearCode34 (`brooks2014clearcode34`, abstract): a 34-gene predictor built to assign the ccA/ccB classification in clinical samples and used for risk stratification of localized disease.
- Beuselinck 2015 (`beuselinck2015`, abstract): transcriptome clusters in 53 metastatic-bound ccRCC treated with sunitinib; molecular subtypes were associated with sunitinib response.
- TCGA 2013 (`tcga2013ccrcc`, **full text from PMC**): unsupervised clustering found four stable mRNA subsets m1 to m4 (and miRNA mi1 to mi4); the text states m1 corresponds to ccA, ccB splits between m2 and m3, and m4 probably accounts for the roughly 15 percent previously unclassified by ccA/ccB; the ccA survival advantage was seen again for m1. The same paper reports that aggressive tumours show a metabolic shift (down-regulated TCA cycle genes and AMPK complex, upregulated pentose phosphate pathway and fatty acid synthesis genes), read in the PMC text and abstract.
- Ricketts 2018 (`ricketts2018`, abstract): the TCGA pan-RCC paper (843 RCC: 488 clear cell); altered metabolic pathways correlate with subtype-specific outcome.
- Clark 2019 CPTAC (`clark2019`, abstract): proteogenomic characterization of treatment-naive ccRCC with paired normal adjacent tissue; notes a genomic-instability subgroup and dysregulated oxidative-phosphorylation related metabolism.
- Treatment-linked subsets: IMmotion150 (`mcdermott2018`, abstract): angiogenesis, T-effector/IFN-gamma and myeloid inflammatory expression signatures were strongly and differentially associated with PFS across sunitinib, atezolizumab and atezolizumab plus bevacizumab. Motzer 2020 (`motzer2020cancercell`, abstract): integrated analysis of 823 advanced RCC tumours (IMmotion151) gives seven transcriptomic subsets with angiogenesis, immune, cell-cycle, metabolism and stromal programs. JAVELIN Renal 101 (`motzer2020javelin`, abstract): baseline tumour analysis in 886 patients found PD-L1 and TMB did not separate PFS, while angiogenesis and immune features did. CheckMate-trial cohorts: Braun 2020 (`braun2020natmed`, abstract) analysed 592 advanced ccRCC from PD-1 blockade trials; CD8 infiltration and TMB were not associated with response, chromosomal alterations were.
- Evolution: Turajlic 2018 and Gerlinger 2012 exist in PubMed (matched by citation lookup, PMIDs 29656895 and 22397650), but I did not read their abstracts and do not cite them as support; see UNVERIFIED section of the bib.

**VHL/HIF.** The central biology is VHL loss, HIF stabilisation and a pseudohypoxic state (see section 5).

**Metabolic reprogramming.**
- Hakimi 2016 (`hakimi2016`, abstract): metabolomics of 138 matched ccRCC/normal pairs, broad shifts in central carbon, one-carbon and antioxidant metabolism; progression associated with glutathione and cysteine/methionine increases; bridged to TCGA transcriptomes.
- Wettersten 2015 (`wettersten2015`, abstract): grade-dependent reprogramming; in higher-grade tumours the Warburg effect is more prominent at the expense of the TCA cycle and oxidative metabolism.
- FBP1: Li 2014 (`li2014fbp1`, abstract): FBP1 opposes ccRCC progression; the abstract places lipid and glycogen accumulation in the context of HIF stabilisation after VHL loss. I read only the first part of the abstract.
- Lipid and FAO: Du 2017 (`du2017cpt1a`, abstract): CPT1A, the rate-limiting step of mitochondrial fatty-acid transport, is a direct HIF target repressed by both HIF1 and HIF2, which diverts fatty acids to lipid droplets. This is important: it ties FAO suppression directly to HIF activity, not only to loss of proximal-tubule identity. A further hit, Zhou 2023 (`zhou2023mlycd`, PMID 37729394, title only), concerns malonyl-CoA decarboxylase and FAO in RCC; I only saw the title.
- PCK1/HNF4A/HNF1A specifically: PubMed searches returned HNF4A and HNF1A items in ccRCC (title level: ABAT/ALDH6A1 regulated by HNF4A in ccRCC, MAOB-HNF1A axis, HNF1B degradation by dimethyl fumarate) but I did not retrieve the TCGA 2013 or other paper that systematically lists PCK1, and I make no claim about it beyond: HNF4A is described in a kidney-organoid study (`yoshimura2023hnf4a`, abstract) as promoting proximal-tubule differentiation with reabsorption genes depending on it. I could not retrieve a dedicated ccRCC paper on a PCK1/HNF4A/HNF1A differentiation axis; this is a gap in my coverage, not evidence of absence.

## 2. Proximal-tubule identity and differentiation: how it has been quantified

This is the area where precedents are strongest, and I found three direct ones.

1. **Young 2018** (`young2018`, abstract): 72,501 single-cell transcriptomes of human renal tumours and fetal, paediatric and adult kidney; in adult RCC "a canonical cancer transcriptome that matched a little-known subtype of proximal convoluted tubular cell". It also defined cancer-associated normal cells and a VEGF signalling circuit. So the proximal-tubule origin or identity of ccRCC at single-cell level is established.
2. **Büttner 2015** (`buttner2015`, abstract), Eur Urol: "Survival Prediction of Clear Cell Renal Cell Carcinoma Based on Gene Expression Similarity to the Proximal Tubule of the Nephron". Genes differing between nephron regions were used to correlate TCGA expression of 479 ccRCC (and 212 papillary, 66 chromophobe) with nephron cell types. Cancer-specific survival was significantly associated with similarity to the proximal tubule; an S3-score was built, validated in an independent cohort, and improved on ccA/ccB, ClearCode34 and a stage/size/grade/necrosis score. Intratumour heterogeneity of the score appeared in 6 of 10 tumours. **This is a direct precedent for a bulk PT-similarity score that tracks survival in TCGA-KIRC.** The task text mentions "Büttner et al. if real": a Büttner et al. is real, but it is this PT-similarity paper (Eur Urol 2015), not a network or co-expression paper. I found no Büttner network/co-expression paper.
3. **Khalil 2026** (`khalil2026tms`, abstract), Urol Oncol: the "Tissue Memory Score", a continuous measure of retained proximal tubular identity (proximity to a kidney centroid in a principal-component space of 2,694 GTEx samples). In TCGA-KIRC (n = 540): HR 0.595 per SD, independent of stage, purity and mutational burden; higher in ccA than ccB (Cohen d 0.93); falls with ISUP grade; separates BAP1-mutant (lower) from PBRM1-mutant (higher); replicated in E-MTAB-1980 and CPTAC-3. Published 2026; peer-review status as given by journal. This is the closest precedent I found for "PT identity as a continuous axis, related to grade, survival and BAP1/PBRM1".
4. **Zhang 2021 PNAS** (`zhang2021pnas`, abstract): single-cell atlas and a random-forest model predicting putative cell of origin across more than 10 RCC subtypes; reports tumour epithelia promote immune infiltration in ccRCC and links endothelial cell types to non-response.
5. Single-nucleus and chromatin-accessibility atlases give related cell-of-origin analyses (Zhang 2024 Cancer Lett, `zhang2024snrcc`; Wang 2022, `wang2022scatac`, which cites PT cells as a papillary RCC cell of origin; abstract level only).
6. Older marker-level work links dedifferentiated proximal tubule markers (KIM-1/HAVCR1) to RCC (`han2005kim1`, `vila2004havcr1`; abstracts), showing the "loss/alteration of PT differentiation" idea predates transcriptomic scores.

Related quantification of differentiation: ccA/ccB, ClearCode34 and TCGA m1 to m4 are partly differentiation/metabolism axes (the TCGA text links m1 with ccA, and Khalil reports TMS separates ccA from ccB), so any "PT-like axis" is expected to correlate with them.

**Take-away.** That ccRCC resembles a proximal tubule, that the degree of PT similarity or identity varies, and that lower PT identity goes with higher grade and worse survival, are all established. I did not find a precedent for the specific downstream links (to FAO/myeloid, to H&E morphology, to hypoxia conditional on PT) but see sections 3 to 5.

## 3. FAO, metabolism and myeloid biology

- Metabolic: Hakimi, Wettersten and TCGA (section 1) establish a grade-dependent shift away from oxidative metabolism; Du 2017 gives a HIF-driven mechanism for FAO repression and lipid storage.
- Myeloid states in ccRCC (all abstracts): Braun 2021 (`braun2021cancercell`): 164,722 cells across stages; pro-inflammatory macrophages decrease and suppressive M2-like macrophages increase in advanced disease, co-occurring with terminally exhausted CD8 T cells, associated with worse prognosis in external cohorts. Krishna 2021 (`krishna2021`): multiregional scRNA/TCR, immune heterogeneity and tissue-resident T cells related to topology and therapy. Bi 2021 (`bi2021`): cancer and immune single-cell transcriptomes before/after ICB in metastatic RCC; macrophages shift toward pro-inflammatory states but upregulate immunosuppressive features after treatment. Obradovic 2021 (`obradovic2021`): VIPER protein-activity scRNA analysis identifies recurrence-associated macrophages. Li 2022 (`li2022cancercell`): 270,000+ cells, six conserved tumour-cell meta-programs, an EMT meta-program at the tumour-normal interface co-localised with IL1B macrophages. Zhang 2021 (above) also reports tumour epithelium promoting immune infiltration. Au 2021 (`au2021`): ADAPTeR, anti-PD-1 response determinants including TCR clonality. Raghubar 2023 (`raghubar2023`): spatial transcriptomics, high-grade ccRCC microenvironments with pro-tumour exhausted immune states and TREM2-expressing macrophages/monocytes in recurrent disease (6 patients). Vuong 2026 (`vuong2026`, abstract): hypoxia-responsive SPP1+ TAMs infrequently infiltrate baseline pseudohypoxic tumours, track treatment-induced hypoxia; pre-treatment hypoxia predicted worse outcomes across VEGFR-TKI/aPD-1 trials.
- IMmotion150's myeloid inflammatory signature (`mcdermott2018`) is an existing bulk myeloid score linked to outcome.
- I did **not** find, in the searches logged in file 06, a paper that directly tests "tumour-cell differentiation (PT identity) versus macrophage state via FAO as a tumour-intrinsic program". Several single-cell papers discuss tumour-cell programs and macrophages in the same tissue, but my retrieval was by abstract only and search was weak. Treat "no precedent" as unproven.

**Competing explanations the literature itself raises.**
- Tumour composition: bulk expression of immune and oxidative-phosphorylation genes is correlated with tumour purity (Rhee 2018, `rhee2018`, abstract: immune genes inversely and OXPHOS genes positively correlated with purity across 21 TCGA tumour types); Aran 2015 (`aran2015`, abstract) shows purity confounds correlating and clustering tumours; ESTIMATE (`yoshihara2013`, abstract) infers stromal/immune admixture.
- Benign kidney admixture: the purity papers above are generic; I did not retrieve a ccRCC-specific analysis of normal-nephron contamination in bulk TCGA-KIRC. Loss of normal-kidney programs (PT genes) in bulk can therefore reflect either tumour dedifferentiation or lower benign admixture; Khalil 2026 adjusts for purity, Büttner 2015 does not mention it in the abstract. This ambiguity is a literature-supported confounder rather than a settled point.
- Bulk confounding for co-expression: see section 6.

## 4. H&E to molecular phenotypes

General methods (abstracts):
- HE2RNA (`schmauch2020he2rna`): predicts RNA-Seq profiles systematically from WSIs without annotation, with virtual spatialisation validated by CD3/CD20 staining.
- ST-Net (`he2020stnet`): predicts local expression from H&E using breast spatial transcriptomics.
- tRNAsformer (`alsaafin2023`): MIL attention model predicting bulk RNA-seq from WSIs.
- SEQUOIA (`pizurica2024sequoia`): linearised transformer, 7584 tumours in 16 cancer types, validated on two independent cohorts of 1368 tumours; accurately predicted genes associated with inflammatory response, cell cycle and metabolism.
- Fu 2020 (`fu2020`): 17,355 slides in 28 cancers; "widespread associations between bulk gene expression levels and histopathology, which reflect tumor composition".
- Kather 2020 (`kather2020pancancer`) pan-cancer genetic alterations from histology; Diao 2021 (`diao2021`) human-interpretable features predicting molecular phenotypes.
- HIPT (`chen2022hipt`, **PREPRINT** arXiv:2206.02647): hierarchical ViT pretrained across 33 cancer types.
- Pathology foundation models: UNI (`chen2024uni`), CONCH (`lu2024conch`), Virchow (`vorontsov2024virchow`), Prov-GigaPath (`xu2024gigapath`), Phikon (`filiot2023phikon`, **PREPRINT**, medRxiv, iBOT ViT-B on over 40 million histology images from 16 cancer types) and Phikon-v2 (`filiot2024phikonv2`, **PREPRINT**, arXiv:2409.09173; see file 07). Benchmarking: Neidlinger 2026 (`neidlinger2026`, title only retrieved).

ccRCC-specific:
- Marostica 2021 (`marostica2021`, abstract): CNNs on TCGA, CPTAC and BWH slides for RCC diagnosis/subtyping, stage-I ccRCC survival and image features indicative of copy-number alterations.
- Cheng 2017 (`cheng2017`, abstract): morphology features plus eigengenes for ccRCC prognosis in TCGA (n = 410).
- Tabibu 2019 (`tabibu2019`, abstract): pan-RCC classification and survival from histology.
- Acosta 2022 (`acosta2022`, abstract): deep learning predicts BAP1, PBRM1 and SETD2 status and intratumoral heterogeneity; BAP1 AUC 0.87 to 0.89 on holdout.
- Chen 2021 (`chen2021emt`, Front Oncol; abstract): EMT subtype from H&E in TCGA ccRCC (n = 252).
- Zheng 2025 (`zheng2025`, abstract): ISUP nuclear grade prediction from WSI plus CT.
- **Hassanpour 2022, J Clin Oncol meeting abstract 4533** (`hassanpour2022asco`, **CONFERENCE ABSTRACT**, retrieved via Consensus): weakly supervised deep learning on 496 TCGA ccRCC FFPE slides to predict angiogenesis, myeloid and adenosine signature scores; on a test set of 202 slides Pearson r was 0.65 (95% CI 0.57 to 0.73) for angiogenesis, 0.10 for myeloid and 0.10 for AdenoSig. This is the nearest precedent for predicting IMmotion-style Angio/Myeloid scores from H&E in TCGA ccRCC. Note a non-foundation-model CNN was used.
- Hypoxia from H&E in another cancer: Manescu 2025 (`manescu2025`, abstract): HypOxNet, weakly supervised model trained on TCGA breast H&E with Buffa-signature hypoxia scores as weak labels.
- I did not find a ccRCC paper predicting a HIF or hypoxia program from H&E in my searches.

**What the current project can be compared on.** Predicting expression programs from H&E in TCGA (including KIRC) is well precedented, and the literature notes that predicted bulk expression partly reflects tumour composition. Foundation-model features in ccRCC (a 2026 Chinese-language pathology-foundation-model driver gene paper was seen as a title only, PMID 42103618) are now being used.

## 5. Hypoxia and HIF signalling

- VHL/HIF review level: Kaelin 2008 exists (PMID 18923434 matched by citation lookup, abstract not read; not used as support). Liao 2024 (`liao2024`, Consensus abstract): pVHL loss causes HIF accumulation, HIF2alpha a key driver; belzutifan approved for VHL-associated disease including advanced ccRCC.
- HIF-1 versus HIF-2: Raval 2005 (`raval2005`, Consensus abstract): in VHL-defective RCC cells HIF-1alpha retards and HIF-2alpha enhances xenograft growth, with mutually suppressive interactions. Gordan 2007 (`gordan2007`, abstract): HIF-2alpha enhances c-Myc activity. **Gordan 2008** (`gordan2008`, abstract): 160 primary tumours segregated into three groups by VHL genotype and HIF-alpha expression; pVHL-deficient tumours expressing HIF-1alpha and HIF-2alpha showed enhanced Akt/mTOR and ERK signalling, whereas HIF-2alpha-only tumours showed elevated c-Myc activity. This is human tumour evidence that variation in HIF isoform pattern among VHL-deficient tumours is molecularly and behaviourally meaningful.
- HIF1A as a tumour suppressor on 14q: Shen 2011 (`shen2011`, abstract): HIF1A has "the credentials of a kidney cancer suppressor gene"; HIF1alpha activity diminished in 14q-deleted tumours; 14q deletion portends poor prognosis. Monzon 2011 (`monzon2011`, abstract): 14q loss in 112 ccRCC associated with high stage, recurrence and survival; HIF1alpha mRNA/protein reduced with 14q loss, HIF2alpha not. Counter-evidence: Shenoy 2020 (`shenoy2020`, abstract): TCGA/TCPA analysis found no survival difference by HIF1A mRNA or HIF1alpha protein, proposed L2HGDH co-deletion (about 95 percent of 14q deletions involving HIF1A) as the survival-relevant gene, and noted HIF1A mRNA and protein were uncorrelated (R = 0.02). Direct consequence: **HIF1A mRNA is a poor readout of HIF-1 activity in ccRCC.**
- HIF-2 therapeutics: Chen 2016 (`chen2016hif2`, abstract) HIF-2 antagonist PT2399 in tumourgrafts; Jonasch 2021 (`jonasch2021`, abstract) belzutifan in VHL disease RCC.
- FAO link: Du 2017 (above), CPT1A is repressed by HIF1 and HIF2.
- Pseudohypoxia: Vuong 2026 (abstract) describes ccRCC as "pseudohypoxic, hyper-angiogenic" owing to biallelic VHL loss and uses SPP1+ TAMs as "a proxy of true hypoxia"; the abstract states pretreatment hypoxia predicted worse outcomes across VEGFR-TKI/aPD-1 trials. This is the strongest evidence I found that "hypoxia" in ccRCC has to be defined carefully (HIF/VHL-driven pseudohypoxia versus true oxygen deficiency).
- Hypoxia signatures: Winter 2007 (`winter2007`, abstract): 99-gene hypoxia metagene from head and neck cancer; Buffa 2010 (`buffa2010`, abstract): a common hypoxia metagene from head-and-neck and breast cancers built by co-expression with hypoxia-regulated seed genes; Ragnum 2015 (`ragnum2015`, abstract): pimonidazole-stained prostate cancer, associated transcriptional programme enriched for proliferation, DNA repair and hypoxia response and a 32-gene signature. All three were derived outside kidney. Their tissues are not VHL-null ccRCC; I found **no paper testing whether these signatures read true hypoxia versus constitutive HIF activity in VHL-null tumours**, though the logic (HIF target genes such as CA9, GLUT1 and VEGF seed these signatures, per Winter's abstract) implies they would be expected to track HIF output in VHL-null tumours. That is my inference, not a retrieved result.
- Direct hypoxia measurement in ccRCC: my pimonidazole query returned only FMISO/FAZA imaging in RCC xenograft or mouse models (Yu 2017 PMID 28781672; Murakami 2012 PMID 22965141; Chapman 2014 PMID 26116107, titles only). I did not retrieve a human ccRCC pimonidazole-versus-transcriptome study. Gap.
- Hypoxia signatures in ccRCC: many bioinformatic "hypoxia-related prognostic signature" papers (e.g. PMIDs 35222525, 38023248, 39538070, 34386428, titles only) exist; they are low-evidence, TCGA-only, and I did not read them beyond titles.
- **The conditional question (hypoxia signalling among tumours with similar PT differentiation) in relation to morphology or immune states**: I ran six targeted PubMed/Consensus queries (file 06) and found no paper that frames it that way. Nearest items: Gordan 2008 (HIF isoform subtypes among VHL-deficient tumours, not conditioned on differentiation), Vuong 2026 (hypoxia and SPP1+ TAMs, not conditioned on PT identity), Khalil 2026 (PT identity adjusted for stage/purity/TMB but not hypoxia), Du 2017 (HIF to FAO). So the conditional design appears unasked in what I could retrieve. This is weak evidence (see caveats).

## 6. Network rewiring, co-expression and single-cell pitfalls

- Differential co-expression/networking foundations: de la Fuente 2010 (`delafuente2010`, abstract/title retrieved), Tesson 2010 DiffCoEx (`tesson2010`, title retrieved), Chowdhury 2020 survey of best practices (`chowdhury2020`, abstract): reviews (differential) co-expression analysis, differential networking and connectivity and highlights RNA-seq-specific hurdles.
- Bulk confounding: Bruns 2025 (`bruns2025`, abstract): cell-type heterogeneity in bulk tissue can confound interpretation of co-expression, obscuring intra-cell-type co-expression changes. Su 2024 (`su2024`, title) estimates cell-type-specific co-expression networks from bulk data.
- Single-cell: Skinnider 2019 (`skinnider2019`, abstract): evaluated 17 measures of association; measures of proportionality performed best for reconstructing cellular networks; scRNA-seq has unique statistical properties. I did not retrieve a paper specifically quantifying depth/dropout artefacts in module coordination; I only know from Skinnider's framing that the choice of association measure matters.
- Tumour purity effects on correlation: Aran 2015 (abstract) demonstrates the confounding effect of purity on correlating and clustering tumours.
- ccRCC co-expression: WGCNA-style hub gene papers exist (PMIDs 34660292, 36053927, 31839812, titles only), low-evidence. I found **no ccRCC-specific paper on co-expression loss/gain between conditions or on single-cell module coordination**. As noted, Büttner (2015) concerns PT similarity.

## 7. Phikon-v2 (summary only; full analysis in file 07)

- Pretraining set PANCAN-XL: 58,359 WSIs from 132 public datasets plus 4 internal; includes TCGA (29,502 slides) and CPTAC (6,193) for malignant tissue and GTEx (13,302) for normal tissue; the paper's Extended Table 6 lists TCGA-KIRC (FFPE) 519, TCGA-KIRC (FF) 1654 and CPTAC-CCRCC 783 slides. The paper states there is overlap between TCGA downstream training cohorts and pretraining data and that leakage was avoided only for external validation cohorts (full text).
- The Phikon-v2 evaluation used DHMC as an external RCC test set, with TCGA-KIRC, KIRP, KICH as training.

## 8. Honest summary of what the literature already establishes (Stage 1)

1. ccRCC transcriptional states include ccA/ccB, TCGA m1 to m4, ClearCode34, IMmotion/Motzer clusters; these are partly angiogenesis/metabolism/immune axes.
2. PT identity/similarity as a continuous, survival-associated axis has been published at least twice for bulk TCGA-KIRC (Büttner 2015; Khalil 2026), and PT-like malignant cells at single-cell level (Young 2018).
3. Grade-dependent loss of oxidative metabolism and FAO suppression via HIF are established (Wettersten; Hakimi; Du).
4. Myeloid composition and polarisation change with stage and grade at single-cell level.
5. H&E to RNA programs is a mature field, including a ccRCC conference abstract for IMmotion-like Angio/Myeloid scores.
6. HIF-1 and HIF-2 have contrasting roles, 14q loss/HIF1A is contested, and "hypoxia" in ccRCC is conceptually ambiguous.
7. Bulk co-expression is vulnerable to cell-composition and purity confounding; single-cell association measures are method-dependent.

Unretrieved or unread (do not rely on): Kaelin 2008, Turajlic 2018, Gerlinger 2012 (existence confirmed by citation match only); a dedicated ccRCC FBP1/PCK1/HNF4A/HNF1A differentiation paper; CONCH/UNI/Virchow details beyond title/abstract; any quantitative depth/dropout co-expression paper.

## 9. Post-claim additions

(Written after Stage 3; see file 06 for the claim-by-claim comparison. Any new targeted search is logged in file 06.)

- Sections 1 to 8 were not changed after reading the project claims, except that two citation labels were corrected (Chen EMT paper is Front Oncol 2021 per PubMed; Acosta label wording).
- Post-claim observation: the project's own `buttner_headtohead_report.md` already treats Büttner 2015 as prior art and finds equivalence; Khalil 2026 (section 2) appears to be a further close precedent not addressed in the project artifacts I read.
- Post-claim searches (differential co-expression without differential expression, TOST plus differential correlation, single-cell module coordination in cancer, SPP1-CD44 in RCC, ccA/ccB angiogenesis/FAO, benign-kidney deconvolution) returned no relevant precedent; they are listed in file 06 and are weak evidence of absence only.
