"""Stricter audit for report 10: list decimal numbers in the report that match no stage 2 claim, with context, so they can be read by eye.
    .venv/bin/python -I ccrcc_analysis/remediation/s2_number_audit.py research_review/10_completed_analyses.tex
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REGISTRY  # noqa: E402
import pandas as pd  # noqa: E402

text = Path(sys.argv[1]).read_text()
text = text[text.index("\\begin{abstract}"):]
text = re.sub(r"(?m)^%.*$", "", text)
text = re.sub(r"\\code\{[^}]*\}", " ", text)
text = re.sub(r"\\(includegraphics(\[[^\]]*\])?|label|cref|Cref|autocite|parencite|addbibresource|caption\*)\{[^}]*\}", " ", text)
text = re.sub(r"\\setlength\{[^}]*\}\{[^}]*\}", " ", text)
text = re.sub(r"p\{\d+\.?\d*cm\}|L\{\d+\.?\d*cm\}", " ", text)
registry = pd.read_csv(REGISTRY)
stage2 = registry[registry.claim_id.str.startswith("S2")]
values = pd.concat([pd.to_numeric(stage2[c], errors="coerce") for c in ("value", "ci_low", "ci_high")]).dropna().unique()
seen = {}
for match in re.finditer(r"(?<![\w.])([+-]?)(\d+\.\d+)", text):
    token = match.group(2)
    decimals = len(token.split(".")[1])
    x = abs(float(token))
    if not any(abs(round(abs(v), decimals) - x) < 1e-9 or abs(round(abs(v) * 100, decimals) - x) < 1e-9 for v in values):
        seen.setdefault(token, text[max(0, match.start() - 70):match.end() + 30].replace("\n", " "))
print(len(seen), "numbers match no stage 2 claim")
for token, context in seen.items():
    print(token, "|", context)
