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
    "TCGA-KIRC.star_tpm.tsv.gz",                  # STAR gene-level TPM
    "TCGA-KIRC.clinical.tsv.gz",                  # GDC clinical (has AJCC stage)
    "gencode.v36.annotation.gtf.gene.probemap",   # Ensembl ID -> gene symbol map
    "TCGA-KIRC.somaticmutation_wxs.tsv.gz",       # somatic mutations (VHL/PBRM1/BAP1/SETD2)
]
# The GDC clinical file does NOT carry KIRC histologic grade ("Not Reported").
# Grade lives in the legacy UCSC Xena TCGA hub clinical matrix.
GRADE_URL = ("https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/"
             "TCGA.KIRC.sampleMap%2FKIRC_clinicalMatrix")
GRADE_DEST = "KIRC_clinicalMatrix"


def fetch_tcga_kirc() -> None:
    import requests

    out = HERE / "tcga_kirc"
    out.mkdir(parents=True, exist_ok=True)

    def _download(url: str, dest) -> bool:
        if dest.exists():
            print(f"[tcga] already have {dest.name}")
            return True
        print(f"[tcga] downloading {url}")
        try:
            with requests.get(url, stream=True, timeout=120) as r:
                r.raise_for_status()
                with dest.open("wb") as fh:
                    for chunk in r.iter_content(chunk_size=1 << 20):
                        fh.write(chunk)
        except Exception as exc:  # noqa: BLE001
            print(f"[tcga] WARNING failed: {exc}")
            return False
        print(f"[tcga] wrote {dest}  ({dest.stat().st_size/1e6:.1f} MB)")
        return True

    for fname in TCGA_FILES:
        _download(XENA_BASE + fname, out / fname)

    # Histologic grade (legacy hub). If the URL has drifted, download manually:
    #   https://xenabrowser.net/datapages/?dataset=TCGA.KIRC.sampleMap/KIRC_clinicalMatrix
    if not _download(GRADE_URL, out / GRADE_DEST):
        print("[tcga] grade matrix failed -- get KIRC_clinicalMatrix manually "
              "from the Xena datapage above and drop it in tcga_kirc/.")


# ---------------------------------------------------------------------------
# 2. CPTAC ccRCC via the cptac package
# ---------------------------------------------------------------------------

def fetch_cptac_ccrcc() -> None:
    """Download CPTAC ccRCC. The current cptac API requires a *source* argument
    on every getter, so we try the known sources for each data type."""
    import cptac

    out = HERE / "cptac_ccrcc"
    out.mkdir(parents=True, exist_ok=True)
    print(f"[cptac] cptac version {getattr(cptac, '__version__', '?')}")

    cc = cptac.Ccrcc()
    try:
        srcs = cc.list_data_sources()
        print(f"[cptac] data sources for ccRCC:\n{srcs}\n")
    except Exception as exc:  # noqa: BLE001
        print(f"[cptac] (could not list sources: {exc})")

    # data type -> sources to try, in order of preference
    wanted = {
        "transcriptomics":   ["washu", "bcm", "broad"],
        "proteomics":        ["umich", "bcm"],
        "phosphoproteomics": ["umich", "bcm"],
        "clinical":          ["mssm", "harmonized"],
    }
    for kind, src_candidates in wanted.items():
        getter = getattr(cc, f"get_{kind}", None)
        if getter is None:
            print(f"[cptac] WARNING no getter for {kind}")
            continue
        for src in src_candidates:
            try:
                df = getter(src)                       # source is required
                dest = out / f"{kind}.csv"
                df.to_csv(dest)
                print(f"[cptac] wrote {dest}  source='{src}'  shape={df.shape}")
                break
            except Exception as exc:  # noqa: BLE001
                last = exc
        else:
            print(f"[cptac] WARNING {kind}: none of {src_candidates} worked "
                  f"(last error: {last})")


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
