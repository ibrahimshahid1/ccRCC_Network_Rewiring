#!/usr/bin/env python3
"""Main runner for the canonical ccRCC network-rewiring analysis pipeline.

Each invocation creates results/run_<YYYY-MM-DD_HHMMSS>/ containing:
  - metadata.json : parameters passed to this runner, methodology knobs, env,
                    git commit, input-file fingerprints, and per-step status.
  - logs/<step>.log : full stdout/stderr of every step.
  - artifacts/      : a copy of every output file produced by the run.

Usage:
  python run_all.py                      # full pipeline (assumes prepped data)
  python run_all.py --with-prep          # also regenerate panel.npz/samples.csv from raw TPM
  python run_all.py --steps buttner,module_axes,survival_full
  python run_all.py --note "rerun after EQUIV_SESOI change"
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import shutil
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ANALYSIS = ROOT / "ccrcc_analysis"
ART = ANALYSIS / "artifacts"
BENCH = ROOT / "methodology_benchmark"
PY = sys.executable

# step name -> (argv, [output files under artifacts/ to archive])
STEPS = [
    ("prep",                 [PY, str(ANALYSIS / "prep_ccrcc.py")],
        ["samples.csv", "panel.npz"]),
    ("contrast_grade",       [PY, str(ANALYSIS / "analyze_contrast.py"), "grade"],
        ["results_grade.csv"]),
    ("contrast_stage",       [PY, str(ANALYSIS / "analyze_contrast.py"), "stage"],
        ["results_stage.csv"]),
    ("contrast_concordant",  [PY, str(ANALYSIS / "analyze_contrast.py"), "concordant"],
        ["results_concordant.csv"]),
    ("contrast_tumor_normal", [PY, str(ANALYSIS / "analyze_contrast.py"), "tumor_normal"],
        ["results_tumor_normal.csv"]),
    ("aggregate",            [PY, str(ANALYSIS / "aggregate_aggressiveness.py")],
        ["silent_shifters_aggressiveness.csv"]),
    # Legacy network-score analysis, superseded by survival_full. Kept only because survival_table.csv feeds survival_full.
    ("survival_legacy",      [PY, str(ANALYSIS / "survival_analysis.py")],
        ["survival_table.csv", "survival_report.txt", "km_overall_survival.png"]),
    ("patient_level",        [PY, str(ANALYSIS / "scrna_patient_level.py")],
        ["scrna_patient_level_report.md", "scrna_patient_level_coherence.csv",
         "scrna_patient_level_genes.csv"]),
    ("panel_split",          [PY, str(ANALYSIS / "scrna_panel_split.py")],
        ["scrna_panel_split_report.md"]),
    ("module_axes",          [PY, str(ANALYSIS / "module_axes.py")],
        ["module_axes_report.md", "module_axes.csv"]),
    ("survival_full",        [PY, str(ANALYSIS / "survival_full.py")],
        ["survival_full_report.md", "survival_full_table.csv"]),
    ("cptac_external",       [PY, str(ANALYSIS / "cptac_external.py")],
        ["cptac_external_report.md", "cptac_external_table.csv"]),
    ("buttner",              [PY, str(ANALYSIS / "buttner_headtohead.py")],
        ["buttner_headtohead_report.md", "buttner_headtohead_table.csv", "buttner_score.csv"]),
    ("therapeutic_axes",     [PY, str(ANALYSIS / "therapeutic_axes.py")],
        ["therapeutic_axes_report.md", "therapeutic_axes.csv"]),
    ("pt_state_classifier",  [PY, str(ANALYSIS / "pt_state_classifier.py")],
        ["pt_state_report.md", "pt_state_table.csv"]),
    ("published_alignment",  [PY, str(ANALYSIS / "published_signature_alignment.py")],
        ["published_alignment_report.md"]),
    ("ligand_receptor",      [PY, str(ANALYSIS / "ligand_receptor_pt_myeloid.py")],
        ["ligand_receptor_pt_myeloid_report.md",
         "ligand_receptor_pt_myeloid_pairs.csv",
         "ligand_receptor_pt_myeloid_patient_scores.csv"]),
    ("benchmark",            [PY, str(BENCH / "benchmark.py")], []),
]
DEFAULT_SKIP = {"prep"}    # needs the raw 171MB TPM; opt in with --with-prep

INPUTS = {
    "tcga_tpm": ROOT / "ccrcc_data/tcga_kirc/TCGA-KIRC.star_tpm.tsv.gz",
    "tcga_clinical": ROOT / "ccrcc_data/tcga_kirc/TCGA-KIRC.clinical.tsv.gz",
    "cptac_rna": ROOT / "ccrcc_data/cptac_ccrcc/transcriptomics.csv",
    "cptac_protein": ROOT / "ccrcc_data/cptac_ccrcc/proteomics.csv",
    "cptac_clinical": ROOT / "ccrcc_data/cptac_ccrcc/clinical.csv",
    "scrna_panel": ART / "scrna_panel.npz",
    "samples": ART / "samples.csv",
}


def file_meta(p: Path) -> dict:
    if not p.exists():
        return {"exists": False}
    st = p.stat()
    info = {"exists": True, "bytes": st.st_size,
            "mtime": datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds")}
    info["sha256"] = (hashlib.sha256(p.read_bytes()).hexdigest()
                      if st.st_size < 5_000_000 else "skipped(>5MB)")
    return info


def methodology_knobs() -> dict:
    try:
        sys.path.insert(0, str(BENCH))
        import methodology
        return methodology.get_knobs()
    except Exception as e:
        return {"error": str(e)}


def git_commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT,
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return None


def main():
    ap = argparse.ArgumentParser(description="Run the canonical ccRCC analysis pipeline.")
    ap.add_argument("--steps", default="all",
                    help="comma-separated step names, or 'all' (default)")
    ap.add_argument("--with-prep", action="store_true",
                    help="include prep_ccrcc.py (regenerates panel from raw TPM)")
    ap.add_argument("--seed", type=int, default=0,
                    help="recorded in metadata (scripts use their own default seed)")
    ap.add_argument("--note", default="", help="free-text note stored in metadata")
    args = ap.parse_args()

    if args.steps == "all":
        sel = [s for s in STEPS if args.with_prep or s[0] not in DEFAULT_SKIP]
    else:
        want = set(args.steps.split(","))
        sel = [s for s in STEPS if s[0] in want]
    if not sel:
        ap.error(f"no matching steps in {args.steps!r}")

    ts = datetime.now().strftime("%Y-%m-%d_%H%M%S")
    run_dir = ROOT / "results" / f"run_{ts}"
    (run_dir / "artifacts").mkdir(parents=True, exist_ok=True)
    (run_dir / "logs").mkdir(parents=True, exist_ok=True)

    meta = {
        "run_id": f"run_{ts}",
        "initiated_at": datetime.now().isoformat(timespec="seconds"),
        "parameters": vars(args),
        "selected_steps": [s[0] for s in sel],
        "git_commit": git_commit(),
        "environment": {"python": sys.version.split()[0], "platform": platform.platform()},
        "methodology_knobs": methodology_knobs(),
        "inputs": {k: file_meta(p) for k, p in INPUTS.items()},
        "steps": [],
    }
    meta_path = run_dir / "metadata.json"
    meta_path.write_text(json.dumps(meta, indent=2))
    print(f"[run_all] results -> {run_dir}")
    print(f"[run_all] steps: {', '.join(s[0] for s in sel)}")

    for name, argv, outputs in sel:
        print(f"[run_all] === {name} ===")
        t0 = time.time()
        with open(run_dir / "logs" / f"{name}.log", "w") as lf:
            r = subprocess.run(argv, cwd=ROOT, stdout=lf, stderr=subprocess.STDOUT)
        dur = round(time.time() - t0, 1)
        copied = []
        for o in outputs:
            src = ART / o
            if src.exists():
                shutil.copy2(src, run_dir / "artifacts" / o)
                copied.append(o)
        status = "ok" if r.returncode == 0 else f"fail({r.returncode})"
        meta["steps"].append({"name": name, "status": status, "seconds": dur,
                              "outputs": copied, "log": f"logs/{name}.log"})
        meta_path.write_text(json.dumps(meta, indent=2))
        print(f"[run_all] {name}: {status} ({dur}s), archived {len(copied)} output(s)")

    meta["finished_at"] = datetime.now().isoformat(timespec="seconds")
    meta_path.write_text(json.dumps(meta, indent=2))
    ok = sum(s["status"] == "ok" for s in meta["steps"])
    print(f"[run_all] done: {ok}/{len(meta['steps'])} steps ok")
    print(f"[run_all] manifest: {meta_path}")


if __name__ == "__main__":
    main()
