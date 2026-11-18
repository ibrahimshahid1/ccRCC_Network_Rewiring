"""Compare decimal numbers in a LaTeX report with claims_registry.csv. Lists numbers not found in the registry.
    .venv/bin/python ccrcc_analysis/remediation/check_report_numbers.py research_review/09_statistical_remediation.tex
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
values = pd.concat([pd.to_numeric(registry[c], errors="coerce") for c in ("value", "ci_low", "ci_high")]).dropna().unique()
unmatched = {}
for match in re.finditer(r"(?<![\w.])([+-]?)(\d+\.\d+)", text):
    token = match.group(2)
    decimals = len(token.split(".")[1])
    x = abs(float(token))
    found = any(abs(round(abs(v), decimals) - x) < 1e-9 or abs(round(abs(v) * 100, decimals) - x) < 1e-9 for v in values)
    if not found:
        context = text[max(0, match.start() - 50):match.end() + 25].replace("\n", " ")
        unmatched.setdefault(token, context)
print(f"{len(unmatched)} numbers not found in the registry")
for token, context in unmatched.items():
    print(token, "|", context)
