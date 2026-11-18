"""Shared helpers for the 2026-11-05 statistical remediation (opus_f).

Every analysis directory gets a README recording command, seed, input SHA-256,
git HEAD and date. Every reportable number goes through upsert_claims so that
research_review/claims_registry.csv can be checked against later documents.
"""
from __future__ import annotations

import csv
import hashlib
import os
import subprocess
import sys
from datetime import date
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
OUT_ROOT = REPO / "results" / "remediation_2026-11-05"
REGISTRY = REPO / "research_review" / "claims_registry.csv"
XPS = REPO / "results" / "hne_pt_morphology" / "runs" / "xps_2026-11-04_v1"
ART = REPO / "ccrcc_analysis" / "artifacts"
SCRNA = REPO / "ccrcc_data" / "scrna" / "GSE159115"
TCGA = REPO / "ccrcc_data" / "tcga_kirc"
CPTAC = REPO / "ccrcc_data" / "cptac_ccrcc"
FIELDS = ["claim_id", "description", "value", "ci_low", "ci_high", "n", "events",
          "unit_of_analysis", "method", "status", "output_path", "script"]
STATUSES = {"confirmed", "exploratory", "descriptive", "superseded", "invalid"}

for path in (REPO / "ccrcc_analysis", REPO / "hne_pipeline", REPO / "methodology_benchmark",
             Path(__file__).resolve().parent):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))


def sha256(path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def outdir(topic: str) -> Path:
    path = OUT_ROOT / topic
    path.mkdir(parents=True, exist_ok=True)
    return path


def git_head() -> str:
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"],
                                       text=True).strip()
    except Exception as exc:  # pragma: no cover
        return f"unavailable ({exc})"


def write_readme(directory, command, seed, inputs, notes="", purpose="", code=None) -> Path:
    """Small provenance README required for every remediation output directory.
    `code` lists the source files to hash; by default the running script, so that outputs can be tied to the code that wrote them."""
    directory = Path(directory)
    lines = [f"# {directory.name}", "",
             f"Date: {date.today().isoformat()}",
             f"Git HEAD: {git_head()} plus uncommitted working tree",
             f"Command: `{command}`",
             f"Seed: {seed}",
             f"Python: {sys.version.split()[0]}"]
    if purpose:
        lines += ["", f"Purpose: {purpose}"]
    lines += ["", "## Input SHA-256", ""]
    for item in inputs:
        item = Path(item)
        shown = item.relative_to(REPO) if item.is_absolute() and REPO in item.parents else item
        lines.append(f"- `{shown}`: {sha256(item) if item.is_file() else 'directory or unavailable'}")
    sources = [Path(item) for item in code] if code is not None else ([Path(sys.argv[0])] if sys.argv and sys.argv[0] else [])
    sources = [item.resolve() for item in sources if item.is_file()]
    if sources:
        lines += ["", "## Code SHA-256", ""]
        for item in sources:
            shown = item.relative_to(REPO) if REPO in item.parents else item
            lines.append(f"- `{shown}`: {sha256(item)}")
    if notes:
        lines += ["", "## Notes", "", notes]
    path = directory / "README.md"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _rel(path) -> str:
    path = Path(path)
    try:
        return str(path.relative_to(REPO))
    except ValueError:
        return str(path)


def upsert_claims(rows) -> None:
    """Insert or replace rows by claim_id. The file stays sorted for clean diffs."""
    existing = {}
    if REGISTRY.exists():
        with open(REGISTRY, newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                existing[row["claim_id"]] = row
    for row in rows:
        if row["status"] not in STATUSES:
            raise ValueError(f"Bad status for {row['claim_id']}: {row['status']}")
        clean = {key: row.get(key, "") for key in FIELDS}
        for key in ("output_path", "script"):
            clean[key] = _rel(clean[key]) if clean[key] else ""
        for key in ("value", "ci_low", "ci_high"):
            if isinstance(clean[key], float):
                clean[key] = f"{clean[key]:.10g}"
        existing[clean["claim_id"]] = clean
    REGISTRY.parent.mkdir(parents=True, exist_ok=True)
    tmp = REGISTRY.with_suffix(".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        for key in sorted(existing):
            writer.writerow(existing[key])
    os.replace(tmp, REGISTRY)
