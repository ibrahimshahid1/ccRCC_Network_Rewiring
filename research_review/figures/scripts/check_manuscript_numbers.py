"""List decimal numbers in manuscript_draft.tex not found in claims_registry.csv or manuscript_claims.csv.
    .venv/bin/python research_review/figures/scripts/check_manuscript_numbers.py
"""
import re
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[3]
import sys
text = (Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "research_review" / "manuscript_draft.tex").read_text()
# The supplement has no abstract, so fall back to the start of the document body.
start = text.find("\\begin{abstract}")
text = text[start if start >= 0 else text.index("\\begin{document}"):]
text = re.sub(r"(?m)^%.*$", "", text)
text = re.sub(r"\\code\{[^}]*\}", " ", text)
text = re.sub(r"\\(includegraphics(\[[^\]]*\])?|label|cref|Cref|autocite|caption\*)\{[^}]*\}", " ", text)
text = re.sub(r"p\{\d+\.?\d*cm\}|L\{\d+\.?\d*cm\}|\\setlength\{[^}]*\}\{[^}]*\}|\[width=[^\]]*\]|minimum height=[^,]*|text width=[^,]*|inner sep=[^,\]]*|line width=[^,\]]*|length=[^\]]*|below=[^ ]*|right=[^ ]*", " ", text)
values = []
for path in (ROOT / "research_review" / "claims_registry.csv", ROOT / "results" / "manuscript_2026-11-05" / "manuscript_claims.csv"):
    table = pd.read_csv(path)
    values += [pd.to_numeric(table[c], errors="coerce") for c in ("value", "ci_low", "ci_high")]
values = pd.concat(values).dropna().unique()
missing = {}
for match in re.finditer(r"(?<![\w.])([+-]?)(\d+\.\d+)", text):
    token = match.group(2)
    decimals = len(token.split(".")[1])
    x = abs(float(token))
    if not any(abs(round(abs(v), decimals) - x) < 1e-9 or abs(round(abs(v) * 100, decimals) - x) < 1e-9 for v in values):
        missing.setdefault(token, text[max(0, match.start() - 60):match.end() + 25].replace("\n", " "))
print(len(missing), "numbers not found")
for token, context in missing.items():
    print(token, "|", context)
