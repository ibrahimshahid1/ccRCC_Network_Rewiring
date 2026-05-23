"""
fetch_ccrcc_data.py  --  download the real ccRCC data for the silent-shifter analysis
=====================================================================================

RUN THIS ON YOUR OWN MACHINE, not in the Cowork sandbox. The sandbox can only
reach pypi; GDC, CPTAC, and UCSC Xena are all unreachable from it. On a normal
machine with internet this script downloads everything and writes it next to
itself, where the methodology can pick it up.

    pip install cptac pandas requests
    python fetch_ccrcc_data.py

It fetches two cohorts:

* TCGA KIRC  -- discovery cohort, ~600 clear-cell RCC RNA-seq tumours, via the
  UCSC Xena GDC hub. Used to discover silent shifters of aggressiveness.
* CPTAC ccRCC -- cross-omic validation cohort, ~100-300 tumours with matched
  transcriptome / proteome / phosphoproteome, via the `cptac` package. Used to
  test whether the silent shifters translate to protein / phospho changes.

Output layout (all written under this directory):

    ccrcc_data/
      tcga_kirc/
        TCGA-KIRC.star_tpm.tsv.gz      gene x sample expression
        TCGA-KIRC.clinical.tsv.gz      clinical (tumour grade, stage, ...)
      cptac_ccrcc/
        transcriptomics.csv
        proteomics.csv
        phosphoproteomics.csv
        clinical.csv

If a URL has changed, the Xena page to check is:
  https://xenabrowser.net/datapages/?cohort=GDC%20TCGA%20Kidney%20Clear%20Cell%20Carcinoma%20(KIRC)
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

# ---------------------------------------------------------------------------
# 1. TCGA KIRC via the UCSC Xena GDC hub
# ---------------------------------------------------------------------------
XENA_BASE = "https://gdc-hub.s3.us-east-1.amazonaws.com/download/"
TCGA_FILES = [
    "TCGA-KIRC.star_tpm.tsv.gz",     # STAR gene-level TPM, gene x sample
    "TCGA-KIRC.clinical.tsv.gz",     # clinical: neoplasm grade, AJCC stage, etc.
]


def fetch_tcga_kirc() -> None:
    import requests

    out = HERE / "tcga_kirc"
    out.mkdir(parents=True, exist_ok=True)
    for fname in TCGA_FILES:
        dest = out / fname
        if dest.exists():
            print(f"[tcga] already have {fname}")
            continue
        url = XENA_BASE + fname
        print(f"[tcga] downloading {url}")
        with requests.get(url, stream=True, timeout=120) as r:
            r.raise_for_status()
            with dest.open("wb") as fh:
                for chunk in r.iter_content(chunk_size=1 << 20):
                    fh.write(chunk)
        print(f"[tcga] wrote {dest}  ({dest.stat().st_size/1e6:.1f} MB)")


# ---------------------------------------------------------------------------
# 2. CPTAC ccRCC via the cptac package
# ---------------------------------------------------------------------------

def fetch_cptac_ccrcc() -> None:
    import cptac

    out = HERE / "cptac_ccrcc"
    out.mkdir(parents=True, exist_ok=True)

    # The cptac API has changed across versions; try the current then the older.
    try:
        cc = cptac.Ccrcc()
        def get(kind):
            return getattr(cc, f"get_{kind}")()
    except AttributeError:
        cc = cptac.Cancer("ccrcc")
        sources = cc.list_data_sources()
        print(f"[cptac] data sources:\n{sources}")
        def get(kind):
            # pick the first source that offers this data type
            src = sources.loc[sources["Data type"] == kind, "Source"].iloc[0]
            return cc.get_dataframe(kind, src)

    for kind in ("transcriptomics", "proteomics",
                 "phosphoproteomics", "clinical"):
        try:
            df = get(kind)
            dest = out / f"{kind}.csv"
            df.to_csv(dest)
            print(f"[cptac] wrote {dest}  shape={df.shape}")
        except Exception as exc:  # noqa: BLE001
            print(f"[cptac] WARNING could not fetch {kind}: {exc}")


if __name__ == "__main__":
    print("Fetching ccRCC data -- run this on a machine with internet.\n")
    try:
        fetch_tcga_kirc()
    except Exception as exc:  # noqa: BLE001
        print(f"[tcga] FAILED: {exc}\n  -> check the Xena URL in the docstring.")
    try:
        fetch_cptac_ccrcc()
    except Exception as exc:  # noqa: BLE001
        print(f"[cptac] FAILED: {exc}\n  -> pip install cptac, then retry.")
    print("\nDone. Commit the ccrcc_data/ folder (or keep it local) and tell "
          "Claude it is ready.")
    sys.exit(0)
