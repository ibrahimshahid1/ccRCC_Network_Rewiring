"""S5-B, TCGA part: one retrieval attempt for a published case-level ccRCC list, logged whether it works or not.

The content is data: this script writes bytes and a hash, and neither parses nor executes anything. It sends a generic client name and nothing
about the user. Files are capped at 200 MB, are never overwritten, and go into a new dated directory. Spec: SPEC_2026-11-06_S5.md, section S5-B.
    .venv/bin/python -I ccrcc_analysis/remediation/s5b_tcga_fetch.py <route> <output name> <url>
"""
from __future__ import annotations

import csv
import hashlib
import shutil
import sys
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = REPO / "data" / "external" / "tcga_ccrcc_list_2026-11-06"
LOG_DIR = REPO / "results" / "remediation_2026-11-06" / "s5_population_controls" / "s5b_tcga"
LIMIT = 200 * 1024 * 1024
MIN_FREE = 3 * 1024 ** 3
RECEIPT = ["file", "route", "source_url", "sha256", "bytes", "retrieved_utc", "http_status", "content_type"]
LOG = ["utc", "route", "url", "outcome", "http_status", "bytes", "content_type", "sha256", "file"]


def append(path, fields, row):
    new = not path.exists()
    with open(path, "a", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        if new:
            writer.writeheader()
        writer.writerow(row)


def attempt(route, name, url):
    if shutil.disk_usage(REPO).free < MIN_FREE:
        raise SystemExit("Less than 3 GB free; stopping before the download.")
    if "/" in name or name.startswith("."):
        raise SystemExit(f"Refusing output name {name!r}")
    TARGET.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    target = TARGET / name
    if target.exists():
        raise SystemExit(f"{target} exists; not overwriting.")
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    request = urllib.request.Request(url, headers={"User-Agent": "research-client/1.0", "Accept": "*/*"})
    digest = hashlib.sha256()
    total = 0
    partial = target.with_name(target.name + ".part")
    try:
        with urllib.request.urlopen(request, timeout=120) as response, open(partial, "wb") as out:
            status, content_type = response.status, response.headers.get("Content-Type", "")
            declared = response.headers.get("Content-Length")
            if declared and int(declared) > LIMIT:
                raise ValueError(f"declared size {declared} exceeds 200 MB")
            while True:
                chunk = response.read(1 << 20)
                if not chunk:
                    break
                total += len(chunk)
                if total > LIMIT:
                    raise ValueError("download exceeded 200 MB")
                digest.update(chunk)
                out.write(chunk)
    except urllib.error.HTTPError as error:
        partial.unlink(missing_ok=True)
        row = dict(utc=now, route=route, url=url, outcome="HTTP error", http_status=error.code, bytes=0, content_type=error.headers.get("Content-Type", ""), sha256="", file="")
        append(LOG_DIR / "retrieval_log.csv", LOG, row)
        return row
    except Exception as error:  # the blocker is the result, so it is recorded exactly
        partial.unlink(missing_ok=True)
        row = dict(utc=now, route=route, url=url, outcome=f"{type(error).__name__}: {error}", http_status="", bytes=total, content_type="", sha256="", file="")
        append(LOG_DIR / "retrieval_log.csv", LOG, row)
        return row
    partial.rename(target)
    sha = digest.hexdigest()
    append(TARGET / "RECEIPT.csv", RECEIPT, dict(file=name, route=route, source_url=url, sha256=sha, bytes=total, retrieved_utc=now, http_status=status, content_type=content_type))
    row = dict(utc=now, route=route, url=url, outcome="retrieved", http_status=status, bytes=total, content_type=content_type, sha256=sha, file=name)
    append(LOG_DIR / "retrieval_log.csv", LOG, row)
    return row


if __name__ == "__main__":
    print(attempt(sys.argv[1], sys.argv[2], sys.argv[3]))
