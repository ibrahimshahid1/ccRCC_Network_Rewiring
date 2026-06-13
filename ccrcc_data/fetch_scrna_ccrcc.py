from __future__ import annotations

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def geo_suppl_url(gse: str) -> str:
    """GEO supplementary-file directory URL for a GSE accession."""
    num = int(re.sub(r"\D", "", gse))
    bucket = f"GSE{num // 1000}nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{bucket}/{gse}/suppl/"


def fetch(gse: str) -> None:
    import requests

    out = HERE / "scrna" / gse
    out.mkdir(parents=True, exist_ok=True)
    base = geo_suppl_url(gse)
    print(f"[scrna] {gse} supplementary directory: {base}")

    try:
        index = requests.get(base, timeout=60).text
    except Exception as exc:  # noqa: BLE001
        sys.exit(f"[scrna] could not reach GEO: {exc}")

    # parse file links from the directory listing
    files = sorted(set(re.findall(r'href="([^"?/][^"]*)"', index)))
    # keep only actual files in this directory (drop absolute URLs / footer links)
    files = [f for f in files if "://" not in f and not f.startswith("/")
             and f != "filelist.txt"]
    if not files:
        sys.exit("[scrna] no files found -- check the GEO accession.")
    print(f"[scrna] {len(files)} file(s): {', '.join(files)}")

    for fname in files:
        dest = out / fname
        if dest.exists():
            print(f"[scrna] already have {fname}")
            continue
        print(f"[scrna] downloading {fname} ...")
        with requests.get(base + fname, stream=True, timeout=600) as r:
            r.raise_for_status()
            with dest.open("wb") as fh:
                for chunk in r.iter_content(chunk_size=1 << 20):
                    fh.write(chunk)
        print(f"[scrna] wrote {dest}  ({dest.stat().st_size/1e6:.1f} MB)")

    print(f"\n[scrna] done -> {out}")


if __name__ == "__main__":
    gse = sys.argv[1] if len(sys.argv) > 1 else "GSE159115"
    fetch(gse)
