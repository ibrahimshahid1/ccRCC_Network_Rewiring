"""D02(b): one small metadata query to the public GDC API for TCGA-KIRC biospecimen slide fields.
No credential or email is sent. Writes raw JSON, the query and a SHA-256 receipt.
    .venv/bin/python ccrcc_analysis/remediation/d02b_fetch_gdc.py <new_empty_directory>
"""
import hashlib
import json
import sys
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

URL = "https://api.gdc.cancer.gov/cases"
SLIDE = "samples.portions.slides."
FIELDS = ["submitter_id", "samples.submitter_id", "samples.sample_type", "samples.tissue_type",
          "samples.portions.submitter_id", "samples.portions.portion_number",
          SLIDE + "submitter_id", SLIDE + "section_location", SLIDE + "percent_normal_cells",
          SLIDE + "percent_tumor_cells", SLIDE + "percent_tumor_nuclei", SLIDE + "percent_necrosis",
          SLIDE + "percent_stromal_cells", SLIDE + "percent_lymphocyte_infiltration",
          SLIDE + "percent_monocyte_infiltration", SLIDE + "percent_neutrophil_infiltration",
          SLIDE + "number_proliferating_cells",
          "samples.portions.analytes.analyte_type", "samples.portions.analytes.aliquots.submitter_id"]
BODY = {"filters": {"op": "in", "content": {"field": "project.project_id", "value": ["TCGA-KIRC"]}},
        "fields": ",".join(FIELDS), "format": "JSON", "size": "2000"}


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=False)
    request = urllib.request.Request(URL, data=json.dumps(BODY).encode(), method="POST",
                                     headers={"Content-Type": "application/json", "User-Agent": "research-client"})
    with urllib.request.urlopen(request, timeout=120) as response:
        payload = response.read()
    if len(payload) > 200_000_000:
        raise SystemExit("Response above the download limit")
    (out / "gdc_cases_response.json").write_bytes(payload)
    receipt = dict(url=URL, method="POST", body=BODY, retrieved_utc=datetime.now(timezone.utc).isoformat(), bytes=len(payload),
                   sha256=hashlib.sha256(payload).hexdigest())
    (out / "gdc_query_receipt.json").write_text(json.dumps(receipt, indent=2))
    print(json.dumps({k: receipt[k] for k in ("url", "bytes", "sha256", "retrieved_utc")}, indent=1))


if __name__ == "__main__":
    main()
