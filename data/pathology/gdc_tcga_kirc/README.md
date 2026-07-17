# TCGA-KIRC Pathology Dataset

Source: open-access GDC TCGA-KIRC Slide Image files.

- all slide files in metadata: 2,173
- cases with one primary-tumor diagnostic DX slide: 513
- RNA-overlap DX cases: 510
- all RNA-overlap DX size: 434.1 GiB
- pilot48 size: 20.5 GiB
- smoke8 size: 1.4 GiB

Frozen labels are RNA-derived module scores. Image models should use only
the SVS slides as inputs and predict these labels under patient-level CV.

Files:
- `tcga_kirc_wsi_dx_labels.csv`: complete eligible slide-label table.
- `manifest_tcga_kirc_dx_all_rna_overlap.tsv`: GDC manifest for all eligible DX slides.
- `manifest_tcga_kirc_dx_pilot48.tsv`: stratified pilot manifest.
- `manifest_tcga_kirc_dx_smoke8.tsv`: tiny reader/model smoke test.

Download examples:

```bash
gdc-client download -m data/pathology/gdc_tcga_kirc/manifest_tcga_kirc_dx_smoke8.tsv -d data/pathology/gdc_tcga_kirc/slides_smoke8
gdc-client download -m data/pathology/gdc_tcga_kirc/manifest_tcga_kirc_dx_pilot48.tsv -d data/pathology/gdc_tcga_kirc/slides_pilot48
```
