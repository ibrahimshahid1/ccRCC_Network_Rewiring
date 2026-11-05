#!/usr/bin/env bash
# Isolated local/GPU smoke test. Does not start a VM, create resources, or upload anything.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
if [ "$#" -ne 1 ]; then
  echo "Usage: $0 <new-or-resumable-smoke-run-directory>" >&2
  exit 2
fi
PYTHON="${PYTHON:-python}"
"$PYTHON" hne_pipeline/smoke_run.py "$1" --require-cuda
