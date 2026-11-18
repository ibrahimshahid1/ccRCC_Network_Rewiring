# d02b_gdc_slides_raw

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `.venv/bin/python -I ccrcc_analysis/remediation/d02b_fetch_gdc.py results/remediation_2026-11-05/d02b_gdc_slides_raw`
Seed: none
Python: 3.12.14

Purpose: Public GDC metadata for TCGA-KIRC slide records. POST https://api.gdc.cancer.gov/cases, 1,757,217 bytes. No credential or email sent. Body and SHA-256 are in the receipt.

## Input SHA-256

- `results/remediation_2026-11-05/d02b_gdc_slides_raw/gdc_cases_response.json`: 8bed4ab61437a2e2f6c6f44c785e36bd07d23a0038ba44c09a9abe3ec5a4de9a
- `results/remediation_2026-11-05/d02b_gdc_slides_raw/gdc_query_receipt.json`: 01a23d4c5c30e657e1b43d51f792da592b365f39402c2c1f51372e72ffb7ab9b
