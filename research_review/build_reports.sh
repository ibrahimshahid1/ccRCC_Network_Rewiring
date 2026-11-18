#!/usr/bin/env bash
# Compile research_review reports to PDF. Usage: build_reports.sh [stem ...]
# With no arguments, builds every NN_*.tex plus the named top-level reports.
# Exit status is nonzero if a report fails or has unresolved citations or references.
set -u
cd "$(dirname "$0")"

if [ "$#" -gt 0 ]; then
  stems=("$@")
else
  stems=()
  for f in [0-9][0-9]_*.tex manuscript_draft.tex supplementary_methods.tex project_status.tex scientific_assessment.tex research_roadmap.tex; do
    [ -f "$f" ] && stems+=("${f%.tex}")
  done
fi

status=0
for stem in "${stems[@]}"; do
  out=".build/$stem"
  mkdir -p "$out"
  if ! latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error \
       -outdir="$out" "$stem.tex" > "$out/latexmk.stdout" 2>&1; then
    echo "FAIL  $stem (see research_review/$out/$stem.log)"
    grep -E '^[^ ]+:[0-9]+:|^! ' "$out/$stem.log" 2>/dev/null | head -8
    status=1
    continue
  fi
  cp "$out/$stem.pdf" "$stem.pdf"
  problems=$(grep -cE 'Citation .* undefined|Reference .* undefined|There were undefined' "$out/$stem.log" 2>/dev/null)
  missing=$(grep -cE "Package biblatex Warning: The following entry could not be found|WARN - I didn't find a database entry" "$out/$stem.log" "$out/$stem.blg" 2>/dev/null | awk -F: '{s+=$2} END {print s+0}')
  overfull=$(grep -c '^Overfull \\hbox' "$out/$stem.log" 2>/dev/null)
  pages=$(pdfinfo "$stem.pdf" 2>/dev/null | awk '/^Pages/ {print $2}')
  echo "OK    $stem  pages=${pages:-?}  undefined=${problems}  missing_bib=${missing}  overfull=${overfull}"
  if [ "${problems:-0}" -gt 0 ] || [ "${missing:-0}" -gt 0 ]; then status=1; fi
done
exit $status
