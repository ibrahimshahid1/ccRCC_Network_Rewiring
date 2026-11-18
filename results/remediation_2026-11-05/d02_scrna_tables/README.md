# d02_scrna_tables

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `.venv/bin/python ccrcc_analysis/remediation/d02_sc_tables.py`
Seed: none (deterministic)
Python: 3.12.14

Purpose: Donor by cell type mean CP10K and detection fraction; input to D02 gene selection, the single-cell PT analysis, and the NNLS reference.

## Input SHA-256

- `ccrcc_data/scrna/GSE159115/GSE159115_normal_anno.csv.gz`: 09f5d35478503c5c7b374cef8a2992d93974204308b7011120ba4176f3aff3c1
- `ccrcc_data/scrna/GSE159115/GSE159115_ccRCC_anno.csv.gz`: 98a60cc1be5631f34532af00c3392d7c6bf56f25a9b8819c908c84b960b4c765
- `ccrcc_data/scrna/GSE159115/GSE159115_RAW.tar`: 4908b0e046fc2a06315da88348ee16e439cbb5e2eed574d3796e07c4fe2bc0e8

## Notes

Cells annotated ua or unknown are excluded. chRCC sample SS_2016 is not used.
