from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

# TCGA KIRC files from UCSC Xena.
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


def fetch_cptac_ccrcc() -> None:
    """Download CPTAC tables by trying known sources for each data type."""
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
        print(f"[tcga] FAILED: {exc}\n  -> check the Xena download URLs.")
    try:
        fetch_cptac_ccrcc()
    except Exception as exc:  # noqa: BLE001
        print(f"[cptac] FAILED: {exc}\n  -> pip install cptac, then retry.")
    print("\nDone. The downloaded data are ready for preprocessing.")
    sys.exit(0)
