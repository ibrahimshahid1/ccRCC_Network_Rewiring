#!/bin/bash
# Build a journalstyle document. Usage: research_review/build_journal.sh STEM (no extension).
# Compiles from research_review/ with pdflatex, biber, pdflatex twice, keeps auxiliary files
# in .build_journal/STEM, copies the PDF to research_review/STEM.pdf and prints a status line.
set -u
DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$DIR" || exit 2
STEM="$1"
OUT="$DIR/.build_journal/$STEM"
mkdir -p "$OUT"
run() { pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$OUT" "$STEM.tex" > "$OUT/pdflatex.out" 2>&1; }
run; RC=$?
if [ $RC -ne 0 ]; then echo "FAIL first pdflatex"; grep -n -A4 '^!' "$OUT/$STEM.log" | head -30; exit 1; fi
biber --input-directory="$OUT" --output-directory="$OUT" "$STEM" > "$OUT/biber.out" 2>&1
run; run; RC=$?
if [ $RC -ne 0 ]; then echo "FAIL final pdflatex"; grep -n -A4 '^!' "$OUT/$STEM.log" | head -30; exit 1; fi
cp "$OUT/$STEM.pdf" "$DIR/$STEM.pdf"
LOG="$OUT/$STEM.log"
UND=$(grep -c -E "(Citation|Reference) .* undefined" "$LOG")
MISSBIB=$(grep -c -E "WARN - I didn't find a database entry" "$OUT/biber.out")
OVER=$(grep -c "^Overfull .hbox" "$LOG")
BADFIG=$(grep -c -E "File .* not found" "$LOG")
PAGES=$(pdfinfo "$DIR/$STEM.pdf" 2>/dev/null | awk '/^Pages/{print $2}')
if [ "$UND" = "0" ] && [ "$MISSBIB" = "0" ]; then S=OK; else S=CHECK; fi
echo "$S $STEM pages=$PAGES undefined=$UND missing_bib=$MISSBIB overfull=$OVER not_found_lines=$BADFIG"
