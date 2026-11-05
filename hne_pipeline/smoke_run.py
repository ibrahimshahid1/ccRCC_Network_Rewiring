"""Five-patient smoke test in explicit isolated paths; propagate every failure."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import pandas as pd
import config as C
from contracts import file_sha256


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--require-cuda", action="store_true")
    args = parser.parse_args()
    output = args.output.resolve()
    protected = [C.REPO, C.STUDY, C.EMB_DIR.resolve(), C.TILES_DIR.resolve()]
    if any(output == path or output in path.parents or path in output.parents for path in protected[1:]) or output in C.REPO.parents or output == C.REPO:
        raise ValueError("Choose an isolated smoke path outside production results and imported data")
    output.mkdir(parents=True, exist_ok=True)
    original_hash = file_sha256(C.MANIFEST_CSV)
    manifest = pd.read_csv(C.MANIFEST_CSV).drop_duplicates("patient").head(5)
    if len(manifest) != 5:
        raise ValueError("Need exactly five distinct patients")
    gdc = pd.read_csv(C.FROZEN_MANIFEST, sep="\t")
    gdc = gdc[gdc.id.isin(manifest.file_id)]
    if len(gdc) != 5:
        raise ValueError("Frozen analysis/download manifest mismatch")
    for name, frame, sep in [("manifest.csv", manifest, ","), ("gdc.tsv", gdc, "\t")]:
        path = output / name
        content = frame.to_csv(index=False, sep=sep)
        if path.exists() and path.read_text() != content:
            raise ValueError("Existing smoke run has a different cohort")
        if not path.exists():
            path.write_text(content)
    env = dict(os.environ, CCRCC_DATA_DIR=str(output / "data"),
               CCRCC_EMB_DIR=str(output / "data/embeddings"),
               CCRCC_TILES_DIR=str(output / "data/tiles"),
               CCRCC_MANIFEST_CSV=str(output / "manifest.csv"),
               CCRCC_GDC_MANIFEST=str(output / "gdc.tsv"))
    command = [sys.executable, str(C.REPO / "hne_pipeline/embed_and_delete.py"), str(output / "spool")]
    if args.require_cuda:
        command.append("--require-cuda")
    try:
        subprocess.run(command, check=True, env=env)
        subprocess.run([sys.executable, str(C.REPO / "hne_pipeline/audit_embeddings.py"),
                        "--output", str(output / "audit")], check=True, env=env)
    finally:
        if file_sha256(C.MANIFEST_CSV) != original_hash:
            raise RuntimeError("Production manifest changed during smoke test")
    (output / "smoke_status.json").write_text(json.dumps(dict(status="passed", n_patients=5,
        production_manifest_sha256=original_hash, cuda_required=args.require_cuda), indent=2) + "\n")


if __name__ == "__main__":
    main()
