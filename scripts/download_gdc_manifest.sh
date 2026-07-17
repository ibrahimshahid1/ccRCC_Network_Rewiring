#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
  echo "usage: $0 MANIFEST.tsv OUT_DIR" >&2
  exit 2
fi

manifest="$1"
out_dir="$2"

mkdir -p "$out_dir"

tail -n +2 "$manifest" | while IFS=$'\t' read -r file_id file_name md5 size state; do
  out="$out_dir/$file_name"
  if [[ -f "$out" ]]; then
    have=$(wc -c < "$out" | tr -d ' ')
    if [[ "$have" == "$size" ]]; then
      echo "[skip] $file_name already complete ($have bytes)"
      continue
    fi
    echo "[resume] $file_name ($have / $size bytes)"
  else
    echo "[download] $file_name ($size bytes)"
  fi

  curl -L --fail --retry 5 --continue-at - \
    --output "$out" \
    "https://api.gdc.cancer.gov/data/$file_id"

  have=$(wc -c < "$out" | tr -d ' ')
  if [[ "$have" != "$size" ]]; then
    echo "[warn] incomplete: $file_name ($have / $size bytes)" >&2
  fi

  if command -v md5sum >/dev/null 2>&1; then
    got=$(md5sum "$out" | awk '{print $1}')
  else
    got=$(md5 -q "$out")
  fi
  if [[ "$got" != "$md5" ]]; then
    echo "[warn] md5 mismatch for $file_name: got $got expected $md5" >&2
  else
    echo "[ok] $file_name"
  fi
done
