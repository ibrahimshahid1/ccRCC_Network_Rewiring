# ccrcc_data

Real clear-cell renal cell carcinoma (ccRCC) data for the silent-shifter-of-
aggressiveness analysis. **The Cowork sandbox cannot reach the data servers
(GDC, CPTAC, UCSC Xena are all blocked — only pypi is reachable), so the
download must be run on a normal machine.**

## How to get the data

On your own computer (with internet):

```bash
pip install cptac pandas requests
cd ccrcc_data
python fetch_ccrcc_data.py
```

This writes:

```
ccrcc_data/
  tcga_kirc/      TCGA KIRC — ~600 ccRCC RNA-seq tumours + clinical (grade/stage)
  cptac_ccrcc/    CPTAC ccRCC — matched transcriptome / proteome / phosphoproteome
```

Then tell Claude the data is ready and it will proceed with the analysis.

## What each cohort is for

* **TCGA KIRC** — discovery. ~600 tumours is comfortably in the regime where
  the synthetic benchmark says the network methodology has real power. The
  indolent-vs-aggressive bins (low vs high tumour grade / stage) become the two
  conditions for silent-shifter detection.
* **CPTAC ccRCC** — cross-omic validation. The one cohort with RNA, protein,
  and phosphoprotein on the *same* tumours, at n ≈ 100–300 — enough to test,
  with power, whether discovered silent shifters translate to the protein /
  phospho layers (the v10 manuscript could only do this at n = 20).

## Manual download (if the script's URLs have drifted)

* TCGA KIRC — UCSC Xena: <https://xenabrowser.net/datapages/?cohort=GDC%20TCGA%20Kidney%20Clear%20Cell%20Carcinoma%20(KIRC)>
  Take a gene-expression dataset (STAR TPM or FPKM-UQ) and the clinical/phenotype
  dataset; drop both into `tcga_kirc/`.
* CPTAC ccRCC — the `cptac` package (`cptac.Ccrcc()`), or the Proteomic Data
  Commons portal.
