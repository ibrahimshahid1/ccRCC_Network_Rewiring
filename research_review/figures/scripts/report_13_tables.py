"""Build the tables of report 13 from the manifest output files and assemble the report from its template.
    .venv/bin/python -I research_review/figures/scripts/report_13_tables.py
"""
import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
R = ROOT / "results" / "remediation_2026-11-05"
M = R / "s4_manifest"
TEMPLATE = Path(__file__).with_name("report_13_template.tex")
TARGET = ROOT / "research_review" / "13_reproducibility_manifest.tex"


def tex(text):
    text = str(text)
    for a, b in (("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("_", r"\_"), ("#", r"\#"), ("$", r"\$")):
        text = text.replace(a, b)
    return text


def code(text):
    """Inline path or command; the report-number check ignores \\code content."""
    text = str(text).replace("%", "").replace("{", "(").replace("}", ")").replace("#", "")
    return r"\code{" + text + "}"


def gb(value):
    return f"{value / 1e9:.3f}"


def environment_table():
    info = json.loads((M / "environment.json").read_text())
    rows = [("Python", info["python"]), ("Platform", info["platform"]), ("Machine", info["machine"]), ("R (cross-check of the third cohort)", "4.6.1"), ("pdfTeX, biber, latexmk", "TeX Live 2026, biber 2.22, latexmk 4.87")] + [(name, version) for name, version in info["packages"].items()]
    lines = [r"\begin{table}[tbp]", r"\centering\footnotesize", r"\caption{\textbf{Environment.} One local machine, \code{.venv/bin/python}. Not installed: scanpy, anndata, gseapy, seaborn, metafor, timm, transformers. The full freeze is \code{s4_manifest/environment_freeze.txt}. Source: \code{s4_manifest/environment.json}.}\label{tab:env}", r"\begin{tabularx}{\linewidth}{L{6.2cm} Y}", r"\toprule", r"Component & Version \\", r"\midrule"]
    lines += [f"{tex(a)} & {code(b)} \\\\" for a, b in rows]
    lines += [r"\bottomrule", r"\end{tabularx}", r"\end{table}"]
    return "\n".join(lines)


def input_table():
    table = pd.read_csv(M / "input_inventory.csv")
    lines = [r"\begingroup\footnotesize\setlength{\tabcolsep}{3pt}", r"\begin{longtable}{>{\raggedright\arraybackslash}p{3.9cm}>{\raggedright\arraybackslash}p{3.2cm}>{\raggedright\arraybackslash}p{2.5cm}r>{\raggedleft\arraybackslash}p{0.9cm}>{\raggedright\arraybackslash}p{2.3cm}}",
             r"\caption{\textbf{Input datasets.} Digest: SHA-256 over the sorted lines of relative path and file SHA-256, first 12 characters here; the full value is in \code{s4_manifest/input_inventory.csv}. Size is apparent size; the slide copies are hard-linked between two cache directories, so \code{du} reports about half. Receipted downloads are in \cref{tab:downloads}.}\label{tab:inputs}\\",
             r"\toprule", r"Dataset & Version & Source & Files & GB & Digest \\", r"\midrule\endfirsthead", r"\toprule", r"Dataset & Version & Source & Files & GB & Digest \\", r"\midrule\endhead"]
    for row in table.itertuples():
        lines.append(f"{tex(row.dataset)} ({code(row.path)}) & {tex(row.version)} & {tex(row.source)} & {int(row.files)} & {gb(row.bytes)} & {code(str(row.digest)[:12])} \\\\")
    lines += [r"\bottomrule", r"\end{longtable}", r"\endgroup"]
    return "\n".join(lines)


def download_table():
    table = pd.read_csv(M / "download_receipts.csv")
    table["host"] = table.source_url.str.extract(r"https?://([^/]+)/")
    summary = table.groupby("directory", sort=True).agg(files=("file", "size"), bytes=("bytes", lambda s: pd.to_numeric(s, errors="coerce").sum()), host=("host", "first"), retrieved=("retrieved_utc", lambda s: str(s.iloc[0])[:10]), verified=("hash_verified", "sum")).reset_index()
    lines = [r"\begingroup\footnotesize\setlength{\tabcolsep}{3pt}", r"\begin{longtable}{>{\raggedright\arraybackslash}p{5.0cm}>{\raggedright\arraybackslash}p{4.0cm}rrl}",
             r"\caption{\textbf{Downloads made in this work.} Each directory under \code{data/external/} holds \code{RECEIPT.csv} with the URL, SHA-256, byte count, HTTP status and UTC time of each file; retrievals on the evening of 5 November local time carry a UTC date of 6 November. Verified: files whose SHA-256 matches its receipt when recomputed for this report. Source: \code{s4_manifest/download_receipts.csv}.}\label{tab:downloads}\\",
             r"\toprule", r"Directory & Host & Files & Bytes & Verified \\", r"\midrule\endfirsthead", r"\toprule", r"Directory & Host & Files & Bytes & Verified \\", r"\midrule\endhead"]
    for row in summary.itertuples():
        lines.append(f"{code(row.directory)} & {code(row.host)} & {row.files} & {int(row.bytes)} & {int(row.verified)} of {row.files} \\\\")
    lines += [r"\bottomrule", r"\end{longtable}", r"\endgroup"]
    return "\n".join(lines)


def run_table():
    table = pd.read_csv(M / "run_order.csv")
    lines = [r"\begingroup\scriptsize\setlength{\tabcolsep}{3pt}", r"\begin{longtable}{r l >{\raggedright\arraybackslash}p{7.1cm}>{\raggedright\arraybackslash}p{2.9cm}>{\raggedright\arraybackslash}p{1.8cm}}",
             r"\caption{\textbf{Run order with command, seed and output directory.} Commands run from the repository root with \code{.venv/bin/python}. Output paths are under \code{results/remediation_2026-11-05/}, except \code{data/external} and the registry \code{research_review/claims_registry.csv}. Seed is as recorded in the output README; several steps also derive per-task seeds from it, as the scripts show. Steps sharing an output directory share its README, whose input hashes are in \cref{tab:hashes}. Source: \code{s4_manifest/run_order.csv}.}\label{tab:run}\\",
             r"\toprule", r"\# & Stage & Command & Output & Seed \\", r"\midrule\endfirsthead", r"\toprule", r"\# & Stage & Command & Output & Seed \\", r"\midrule\endhead"]
    for row in table.itertuples():
        seed = "" if pd.isna(row.seed) else str(row.seed)
        seed = seed if len(seed) <= 26 else "per task, see script"
        stage = row.stage.replace("Stage ", "") if row.stage.startswith("Stage") else "check"
        lines.append(f"{row.order} & {stage} & {code(row.command)} & {code(row.output)} & {tex(seed)} \\\\")
    lines += [r"\bottomrule", r"\end{longtable}", r"\endgroup"]
    return "\n".join(lines)


def hash_table():
    table = pd.read_csv(M / "analysis_inputs.csv")
    lines = [r"\begingroup\scriptsize\setlength{\tabcolsep}{3pt}", r"\begin{longtable}{>{\raggedright\arraybackslash}p{3.3cm}>{\raggedright\arraybackslash}p{8.7cm}l}",
             r"\caption{\textbf{Input hashes per output directory, as recorded by each README at run time.} First 16 characters of SHA-256; full values in \code{s4_manifest/analysis_inputs.csv}. Directory entries are listed in \cref{tab:inputs}.}\label{tab:hashes}\\",
             r"\toprule", r"Output directory & Input & SHA-256 \\", r"\midrule\endfirsthead", r"\toprule", r"Output directory & Input & SHA-256 \\", r"\midrule\endhead"]
    for row in table.itertuples():
        value = row.sha256[:16] if len(row.sha256) == 64 else "directory"
        lines.append(f"{code(row.directory)} & {code(row.input)} & {code(value)} \\\\")
    lines += [r"\bottomrule", r"\end{longtable}", r"\endgroup"]
    return "\n".join(lines)


def changed_table():
    table = pd.read_csv(M / "code_hashes.csv")
    table = table[table.state.isin(["changed in stage 4", "new in stage 4"])].sort_values(["state", "path"])
    lines = [r"\begin{table}[tbp]", r"\centering\scriptsize", r"\caption{\textbf{Source files changed or added in stage 4.} First 16 characters of SHA-256 after the change. Hashes of all source files before and after stage 4: \code{s4_adjudication/code_snapshot_before_stage4.csv}, \code{s4_manifest/code_hashes.csv}.}\label{tab:changed}", r"\begin{tabularx}{\linewidth}{Y l l}", r"\toprule", r"File & State & SHA-256 \\", r"\midrule"]
    for row in table.itertuples():
        lines.append(f"{code(row.path)} & {row.state.replace(' in stage 4', '')} & {code(row.sha256[:16])} \\\\")
    lines += [r"\bottomrule", r"\end{tabularx}", r"\end{table}"]
    return "\n".join(lines)


def assemble():
    text = TEMPLATE.read_text(encoding="utf-8")
    for key, function in dict(ENV=environment_table, INPUTS=input_table, DOWNLOADS=download_table, RUN=run_table, HASHES=hash_table, CHANGED=changed_table).items():
        text = text.replace(f"%%TABLE:{key}%%", function())
    numbers = pd.read_csv(M / "manifest_numbers.csv").set_index("key")
    for key in numbers.index:
        marker = f"%%N:{key}%%"
        if marker in text:
            value = numbers.loc[key, "value"]
            text = text.replace(marker, f"{value:.3f}" if numbers.loc[key, "unit"] in ("GB", "MB") else f"{int(value)}")
    summary_path = R / "s4_manifest" / "pytest_summary.txt"
    text = text.replace("%%PYTEST%%", summary_path.read_text().strip() if summary_path.exists() else "not run")
    # The code macro is path-like and drops spaces, so a command becomes one code token per word.
    text = re.sub(r"\\code\{([^}]*\s[^}]*)\}", lambda m: " ".join(r"\code{" + word + "}" for word in m.group(1).split()), text)
    left = re.findall(r"%%[A-Z]+:?\w*%%", text)
    if left:
        raise SystemExit(f"Unfilled markers: {left}")
    TARGET.write_text(text, encoding="utf-8")
    print("wrote", TARGET)


if __name__ == "__main__":
    assemble()
