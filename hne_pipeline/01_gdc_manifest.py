"""Stage 01 — build the slide manifest from GDC and join it to the frozen labels.

Runs on your machine (uses the public GDC POST API; no auth needed for open TCGA slide images).
Writes:
  results/hne_pt_morphology/gdc_slide_manifest.csv     patient, file_id, file_name (diagnostic SVS)
  results/hne_pt_morphology/gdc_download_manifest.txt   file_ids for `gdc-client download -m ...`
"""
from __future__ import annotations
import sys, json
from pathlib import Path
import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import config as C  # noqa: E402

GDC = "https://api.gdc.cancer.gov/files"
FILTERS = {"op": "and", "content": [
    {"op": "in", "content": {"field": "cases.project.project_id", "value": ["TCGA-KIRC"]}},
    {"op": "in", "content": {"field": "data_type", "value": ["Slide Image"]}},
    {"op": "in", "content": {"field": "experimental_strategy", "value": ["Diagnostic Slide"]}},
    {"op": "in", "content": {"field": "data_format", "value": ["SVS"]}},
]}


def main():
    params = {"filters": json.dumps(FILTERS),
              "fields": "file_id,file_name,cases.submitter_id",
              "format": "JSON", "size": "10000"}
    r = requests.post(GDC, json={"filters": FILTERS,
                                 "fields": params["fields"], "format": "JSON", "size": 10000},
                      timeout=120)
    r.raise_for_status()
    hits = r.json()["data"]["hits"]
    rows = [{"patient": h["cases"][0]["submitter_id"],
             "file_id": h["file_id"], "file_name": h["file_name"]}
            for h in hits if h.get("cases")]
    man = pd.DataFrame(rows)
    # diagnostic slides carry '-DX' in the file name; keep those explicitly
    man = man[man["file_name"].str.contains("-DX", case=False, na=False)].drop_duplicates("file_id")

    lab = pd.read_csv(C.LABELS_CSV, index_col=0)
    man = man[man["patient"].isin(lab.index)]              # only labelled patients
    man.to_csv(C.MANIFEST_CSV, index=False)
    C.GDC_DOWNLOAD_MANIFEST.write_text("\n".join(man["file_id"]) + "\n")
    print(f"[gdc] {len(man)} diagnostic slides for {man['patient'].nunique()} labelled patients "
          f"(of {lab.shape[0]} with labels)")
    print(f"[out] {C.MANIFEST_CSV}")
    print(f"[out] {C.GDC_DOWNLOAD_MANIFEST}  ->  gdc-client download -m this -d {C.SLIDES_DIR}")


if __name__ == "__main__":
    main()
