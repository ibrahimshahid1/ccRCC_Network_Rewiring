# d02b_slide_records

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `.venv/bin/python -I ccrcc_analysis/remediation/d02b_slide_records.py results/remediation_2026-11-05/d02b_gdc_slides_raw/gdc_cases_response.json`
Seed: 20261105
Python: 3.12.14

Purpose: Exploratory (coordinator probe disclosed). Pathologist composition from frozen sections flanking the RNA tissue, matched by vial and RNA portion.

## Input SHA-256

- `results/remediation_2026-11-05/d02b_gdc_slides_raw/gdc_cases_response.json`: 8bed4ab61437a2e2f6c6f44c785e36bd07d23a0038ba44c09a9abe3ec5a4de9a
- `results/remediation_2026-11-05/d02a_nephron_index/tumor_table_TCGA.csv`: 15a9c9481a8e1163823ec5919fe1e32e4e6db8465b60dc721a60ea9244f39890
- `ccrcc_analysis/artifacts/samples.csv`: 71df92896995971efe900a8389060291f638b57691ecad5e1e60adbf6cfdaa90

## Notes

Source: POST https://api.gdc.cancer.gov/cases, body and SHA-256 in d02b_gdc_slides_raw/gdc_query_receipt.json. Frozen TOP and BOTTOM sections flank the RNA tissue; the image model uses a separate FFPE DX block.
