"""Download one public table into a new versioned directory under data/external/, with a receipt.

Rules enforced here: the file is capped at 200 MB, a generic client name is sent, nothing else about the
user is sent, an existing file is never overwritten, and at least 3 GB must stay free on the volume.
The content is treated as data: this script writes bytes and a hash and does not parse or execute anything.

    .venv/bin/python -I ccrcc_analysis/remediation/fetch_public_table.py <directory name> <url> [output name]
"""
from __future__ import annotations

import csv
import hashlib
import shutil
import sys
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ROOT = REPO / "data" / "external"
LIMIT = 200 * 1024 * 1024
MIN_FREE = 3 * 1024 ** 3
FIELDS = ["file", "source_url", "sha256", "bytes", "retrieved_utc", "http_status", "content_type"]


def fetch(directory: str, url: str, name: str | None = None) -> dict:
    if shutil.disk_usage(REPO).free < MIN_FREE:
        raise SystemExit("Less than 3 GB free; stopping before the download.")
    target_dir = ROOT / directory
    target_dir.mkdir(parents=True, exist_ok=True)
    name = name or url.rsplit("/", 1)[-1].split("?")[0]
    if "/" in name or name.startswith("."):
        raise SystemExit(f"Refusing output name {name!r}")
    target = target_dir / name
    if target.exists():
        raise SystemExit(f"{target} exists; not overwriting.")
    request = urllib.request.Request(url, headers={"User-Agent": "research-client/1.0"})
    digest = hashlib.sha256()
    total = 0
    partial = target.with_name(target.name + ".part")
    with urllib.request.urlopen(request, timeout=120) as response, open(partial, "wb") as out:
        status = response.status
        content_type = response.headers.get("Content-Type", "")
        declared = response.headers.get("Content-Length")
        if declared and int(declared) > LIMIT:
            partial.unlink(missing_ok=True)
            raise SystemExit(f"Declared size {declared} exceeds the 200 MB limit.")
        while True:
            chunk = response.read(1 << 20)
            if not chunk:
                break
            total += len(chunk)
            if total > LIMIT:
                out.close()
                partial.unlink(missing_ok=True)
                raise SystemExit("Download exceeded the 200 MB limit; removed.")
            digest.update(chunk)
            out.write(chunk)
    partial.rename(target)
    row = dict(file=name, source_url=url, sha256=digest.hexdigest(), bytes=total, retrieved_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"), http_status=status, content_type=content_type)
    receipt = target_dir / "RECEIPT.csv"
    new = not receipt.exists()
    with open(receipt, "a", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        if new:
            writer.writeheader()
        writer.writerow(row)
    return row


if __name__ == "__main__":
    print(fetch(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None))
