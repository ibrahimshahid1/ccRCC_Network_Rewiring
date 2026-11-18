"""S3: public cBioPortal queries for CPTAC VHL and copy number and the TCGA published hypoxia scores, saved as JSON with a receipt.
The body sent holds gene ids and a sample list name only. A generic client name is used. Responses are written as bytes and parsed later as tables.
    .venv/bin/python -I ccrcc_analysis/remediation/s3_fetch_cbio.py
"""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = REPO / "data" / "external" / "cbioportal_hypoxia_2026-11-05"
API = "https://www.cbioportal.org/api"
FIELDS = ["file", "source_url", "request_body", "sha256", "bytes", "retrieved_utc", "http_status"]
# Entrez ids as published by NCBI Gene for the symbols named; the response carries the symbol, which the parser checks.
GENES = {"VHL": 7428, "PBRM1": 55193, "BAP1": 8314, "SETD2": 29072, "HIF1A": 3091, "EPAS1": 2034, "L2HGDH": 79944}


def call(name, url, body=None):
    if shutil.disk_usage(REPO).free < 3 * 1024 ** 3:
        raise SystemExit("Less than 3 GB free.")
    target = TARGET / name
    if target.exists():
        print(name, "already retrieved; not overwriting")
        return
    data = json.dumps(body).encode() if body is not None else None
    request = urllib.request.Request(url, data=data, headers={"User-Agent": "research-client/1.0", "Content-Type": "application/json", "Accept": "application/json"}, method="POST" if data else "GET")
    with urllib.request.urlopen(request, timeout=180) as response:
        raw = response.read()
        status = response.status
    target.write_bytes(raw)
    row = dict(file=name, source_url=url, request_body=json.dumps(body) if body else "", sha256=hashlib.sha256(raw).hexdigest(), bytes=len(raw), retrieved_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"), http_status=status)
    receipt = TARGET / "RECEIPT.csv"
    new = not receipt.exists()
    with open(receipt, "a", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        if new:
            writer.writeheader()
        writer.writerow(row)
    print(name, len(raw))


def main():
    TARGET.mkdir(parents=True, exist_ok=True)
    ids = list(GENES.values())
    call("cptac_samples.json", f"{API}/studies/rcc_cptac_gdc/samples?projection=SUMMARY&pageSize=2000")
    call("cptac_sample_lists.json", f"{API}/studies/rcc_cptac_gdc/sample-lists?projection=SUMMARY")
    call("cptac_clinical_sample.json", f"{API}/studies/rcc_cptac_gdc/clinical-data?clinicalDataType=SAMPLE&projection=SUMMARY&pageSize=20000")
    call("cptac_clinical_patient.json", f"{API}/studies/rcc_cptac_gdc/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY&pageSize=20000")
    call("cptac_mutations.json", f"{API}/molecular-profiles/rcc_cptac_gdc_mutations/mutations/fetch?projection=DETAILED&pageSize=20000", {"entrezGeneIds": ids, "sampleListId": "rcc_cptac_gdc_sequenced"})
    call("cptac_cna.json", f"{API}/molecular-profiles/rcc_cptac_gdc_cna/discrete-copy-number/fetch?discreteCopyNumberEventType=ALL&projection=DETAILED", {"entrezGeneIds": ids, "sampleListId": "rcc_cptac_gdc_cna"})
    for attribute in ("BUFFA_HYPOXIA_SCORE", "WINTER_HYPOXIA_SCORE", "RAGNUM_HYPOXIA_SCORE"):
        call(f"tcga_pancan_{attribute}.json", f"{API}/studies/kirc_tcga_pan_can_atlas_2018/clinical-data?attributeId={attribute}&clinicalDataType=SAMPLE&projection=SUMMARY&pageSize=2000")  # returned [] on 2026-11-05: the attribute is patient level
        call(f"tcga_pancan_{attribute}_patient.json", f"{API}/studies/kirc_tcga_pan_can_atlas_2018/clinical-data?attributeId={attribute}&clinicalDataType=PATIENT&projection=SUMMARY&pageSize=2000")
    # Third cohort: driver calls and copy number from the public cBioPortal copy of Sato et al.
    call("utokyo_molecular_profiles.json", f"{API}/studies/ccrcc_utokyo_2013/molecular-profiles")
    call("utokyo_sample_lists.json", f"{API}/studies/ccrcc_utokyo_2013/sample-lists?projection=SUMMARY")
    call("utokyo_mutations.json", f"{API}/molecular-profiles/ccrcc_utokyo_2013_mutations/mutations/fetch?projection=DETAILED&pageSize=20000", {"entrezGeneIds": ids, "sampleListId": "ccrcc_utokyo_2013_sequenced"})


if __name__ == "__main__":
    main()
