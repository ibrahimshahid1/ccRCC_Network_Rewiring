# ccRCC Data

Download scripts and local data directories for TCGA KIRC, CPTAC ccRCC, and
GSE159115. Large cohort files are ignored by Git.

## Bulk Data

```bash
python -m pip install cptac pandas requests
python ccrcc_data/fetch_ccrcc_data.py
```

This creates:

```text
ccrcc_data/tcga_kirc/     TCGA RNA, clinical, grade, mutation, and gene map
ccrcc_data/cptac_ccrcc/   CPTAC clinical, RNA, protein, and phosphoprotein CSVs
```

TCGA is used for bulk discovery, mutation contrasts, module scoring, and
survival analysis. CPTAC is used for independent protein and phosphoprotein
follow-up.

## Single-Cell Data

```bash
python ccrcc_data/fetch_scrna_ccrcc.py GSE159115
```

For GSE159115, extract the downloaded raw archive so the 10x HDF5 files are
available under:

```text
ccrcc_data/scrna/GSE159115/h5/
```

`ccrcc_analysis/prep_scrna.py` also expects the ccRCC and normal annotation
CSV files in the GSE159115 directory.

## Reproducibility Note

The URLs and CPTAC package sources are not version-pinned or checksum-verified.
Record source versions and hashes before using regenerated data for a release.
