"""S4 R1: replay of s3b_immune.py with its output redirected, to tie the Part C outputs to the script as it stands (defect D9).
Spec: results/remediation_2026-11-05/s4_adjudication/SPEC_2026-11-05_S4.md. Nothing in hypoxia/c_immune is touched.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s4b_replay_immune.py > results/remediation_2026-11-05/s4_adjudication/c_immune_replay.log 2>&1
"""
from __future__ import annotations

import contextlib
import io
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, outdir, sha256  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import s3b_immune as S  # noqa: E402

OUT = outdir("s4_adjudication")
SPEC_SHA256 = "2a4d614257f6d5b93713efad8e5375a9460fa7d643e1e5a566f975bab9c3fd53"
TOLERANCE = 1e-9
ORIGINAL = OUT_ROOT / "hypoxia" / "c_immune"
REPLAY = OUT / "c_immune_replay"
TABLES = ["immune_partial.csv", "immune_sensitivity.csv", "immune_coherent_reference.csv"]


def compare_tables(original_dir, replay_dir, tables=TABLES, tolerance=TOLERANCE):
    """One row per table and numeric column: rows compared, largest absolute difference, whether missing values agree."""
    rows = []
    for name in tables:
        a, b = pd.read_csv(original_dir / name), pd.read_csv(replay_dir / name)
        if list(a.columns) != list(b.columns) or len(a) != len(b):
            rows.append(dict(table=name, column="(shape or columns)", rows=len(b), max_abs_diff=np.inf, missing_agree=False, within_tolerance=False))
            continue
        for column in a.columns:
            if pd.api.types.is_numeric_dtype(a[column]) and pd.api.types.is_numeric_dtype(b[column]):
                x, y = a[column].to_numpy(float), b[column].to_numpy(float)
                agree = bool(np.array_equal(np.isnan(x), np.isnan(y)))
                finite = np.isfinite(x) & np.isfinite(y)
                difference = float(np.max(np.abs(x[finite] - y[finite]))) if finite.any() else 0.0
                rows.append(dict(table=name, column=column, rows=int(finite.sum()), max_abs_diff=difference, missing_agree=agree, within_tolerance=bool(agree and difference <= tolerance)))
            else:
                same = bool((a[column].astype(str) == b[column].astype(str)).all())
                rows.append(dict(table=name, column=column, rows=len(a), max_abs_diff=0.0 if same else np.inf, missing_agree=same, within_tolerance=same))
    return pd.DataFrame(rows)


def main():
    if sha256(OUT / "SPEC_2026-11-05_S4.md") != SPEC_SHA256:
        raise SystemExit("Specification changed; write an amendment instead.")
    REPLAY.mkdir(parents=True, exist_ok=True)
    S.OUT = REPLAY
    S.main()
    table = compare_tables(ORIGINAL, REPLAY)
    table.to_csv(OUT / "c_immune_replay_comparison.csv", index=False)
    decision_a = json.loads((ORIGINAL / "immune_decision.json").read_text())
    decision_b = json.loads((REPLAY / "immune_decision.json").read_text())
    same_labels = decision_a["labels"] == decision_b["labels"] and decision_a["secondary_labels"] == decision_b["secondary_labels"] and decision_a["limb"] == decision_b["limb"]
    summary = dict(script_sha256=sha256(Path(S.__file__)), common_sha256=sha256(Path(S.C.__file__)), columns_compared=len(table), columns_within_tolerance=int(table.within_tolerance.sum()), largest_abs_diff=float(table.max_abs_diff.replace(np.inf, np.nan).max()), any_nonfinite_mismatch=bool(np.isinf(table.max_abs_diff).any()), labels_identical=bool(same_labels),
                   tied=bool(table.within_tolerance.all() and same_labels), tolerance=TOLERANCE)
    (OUT / "c_immune_replay_summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1))
    print(table[~table.within_tolerance].to_string())


if __name__ == "__main__":
    main()
