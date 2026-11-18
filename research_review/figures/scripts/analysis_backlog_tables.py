"""Tables and the decision grid for report 15 from research_review/analysis_backlog.toml.

Writes research_review/figures/report_15/{backlog_tables.tex, tasks_table.tex, replay_table.tex,
fig_decisions.pdf, fig_decisions.png}. The replay table reads the analysis_suite reports listed in REPLAYS.
"""
import json
import sys
import tomllib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rr_style as S  # noqa: E402

RR = HERE.parents[1]
REPO = RR.parent
OUT = RR / "figures" / "report_15"
DATA = tomllib.loads((RR / "analysis_backlog.toml").read_text(encoding="utf-8"))
REPLAYS = REPO / "results" / "suite_runs"
STATUS_TEXT = {"ready": "Ready", "waiting": "Waiting", "blocked": "Blocked"}
STATUS_COLOR = {"ready": S.GOOD, "waiting": S.WARN, "blocked": S.BAD}


def tex(text: str) -> str:
    out = str(text)
    for a, b in (("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("_", r"\_"), ("#", r"\#"),
                 ("$", r"\$"), ("~", r"\textasciitilde{}"), ("^", r"\textasciicircum{}")):
        out = out.replace(a, b)
    out = out.replace(" to ", " to ").replace("--", "--")
    return out


def analyses_table() -> str:
    rows = []
    for a in DATA["analyses"]:
        waits = ", ".join(a["waits_on"]) if a["waits_on"] else "Spec."
        rows.append(f"{tex(a['rank'])} & {tex(a['id'])} & {tex(a['title'])} & {tex(a['tier'])} & "
                    f"{STATUS_TEXT[a['status']]} & {tex(a['claim'])} & {tex(a['needs'])} & {tex(waits)} \\\\")
    head = (r"Rank & ID & Analysis & Tier & Status & Claim it can change & What it needs & Waits on \\")
    return "\n".join([
        r"{\scriptsize\setlength{\tabcolsep}{2.6pt}",
        r"\begin{longtable}{@{}r l L{2.95cm} L{1.3cm} L{1.0cm} L{3.75cm} L{3.95cm} L{0.95cm}@{}}",
        r"\caption{\textbf{Analyses still to do, by rank.} Rank is information gain from the roadmap, independent "
        r"of burden. Status: Ready can start now; Waiting needs a decision in \cref{tab:decisions}, a download or a "
        r"person; Blocked needs hardware or access that is not available. Spec.: a dated specification written "
        r"before the run. Source: \code{research_review/analysis_backlog.toml}.}\label{tab:backlog}\\",
        r"\toprule", head, r"\midrule\endfirsthead", r"\toprule", head, r"\midrule\endhead",
        r"\bottomrule\endlastfoot", *rows, r"\end{longtable}}"])


def decisions_table() -> str:
    rows = [f"{tex(d['id'])} & {tex(d['decision'])} & {tex(d['releases'])} \\\\" for d in DATA["decisions"]]
    return "\n".join([
        r"{\footnotesize",
        r"\begin{longtable}{@{}l L{10.2cm} L{4.2cm}@{}}",
        r"\caption{\textbf{Decisions only the author can make.} Listed in the order recommended. No step of "
        r"\code{analysis_suite} acts on any of them. Source: \code{research_review/analysis_backlog.toml}.}"
        r"\label{tab:decisions}\\",
        r"\toprule ID & Decision & Releases \\ \midrule\endfirsthead",
        r"\toprule ID & Decision & Releases \\ \midrule\endhead",
        r"\bottomrule\endlastfoot", *rows, r"\end{longtable}}"])


def tasks_table() -> str:
    rows = [f"{tex(t['task'])} & {tex(t['status'])} \\\\" for t in DATA["tasks"]]
    done = [f"{tex(d['id'])} & {tex(d['result'])} \\\\" for d in DATA["done"]]
    return "\n".join([
        r"\begin{table}[tbp]\centering\footnotesize",
        r"\caption{\textbf{Other work before submission, and items completed at stage 5.} Source: "
        r"\code{research_review/analysis_backlog.toml}; stage 5 results from report 14.}\label{tab:tasks}",
        r"\begin{tabularx}{\linewidth}{Y l}", r"\toprule Task & Status \\ \midrule", *rows, r"\bottomrule",
        r"\end{tabularx}\par\medskip",
        r"\begin{tabularx}{\linewidth}{l Y}", r"\toprule Done & Result \\ \midrule", *done, r"\bottomrule",
        r"\end{tabularx}", r"\end{table}"])


def replay_table() -> str:
    rows, latest = [], {}
    for path in sorted(REPLAYS.glob("*/report.json")):
        r = json.loads(path.read_text())
        if r.get("comparison") and r["status"] == "completed":
            key = (r["version"]["commit"], r["suite"]["id"], tuple(s["label"] for s in r["steps"]))
            latest[key] = r  # run ids sort by time, so the last one wins
    for r in sorted(latest.values(), key=lambda r: r["run_id"]):
        comp = r["comparison"]
        c = comp["counts"]
        steps = ", ".join(s["step"] for s in r["steps"]) if len(r["steps"]) <= 3 else f"{len(r['steps'])} steps"
        if r["suite"]["id"] == "pipeline":
            steps = r["steps"][0]["label"] if r["steps"] else ""
        seconds = sum(s["seconds"] for s in r["steps"])
        verdict = comp["verdict"]
        if r["suite"]["id"] == "tests":
            verdict = "all tests passed" if all(s["returncode"] == 0 for s in r["steps"]) else "tests failed"
            steps = "pytest, remediation and image pipeline"
        vid = r["version"]["id"]
        version = r["version"]["commit"][:7] + ("" if vid in ("head", r["version"]["commit"][:7]) else f" ({vid})")
        rows.append(f"{tex(version)} & {tex(r['suite']['id'])} & "
                    f"{tex(steps)} & {c.get('identical', 0)} & {c.get('metadata', 0)} & {c.get('tolerance', 0)} & "
                    f"{c.get('differs', 0) + c.get('missing', 0)} & {tex(verdict)} & {seconds:.0f} \\\\")
    return "\n".join([
        r"\begin{table}[tbp]\centering\scriptsize\setlength{\tabcolsep}{3pt}",
        r"\caption{\textbf{Sandbox replays run on 18 November 2026.} Each row is one run of "
        r"\code{python -m analysis_suite run}: a shared clone checked out at the version, with ignored inputs cloned "
        r"from the working tree, compared file by file with the outputs committed at that version. Identical: "
        r"rewritten with the same bytes. Metadata: only dates, commit lines, timings, memory or paths differ. "
        r"Tolerance: every number within rtol $10^{-9}$, atol $10^{-12}$. Differs: a value, line or shape "
        r"changed, or a file was deleted. Seconds: total step time. Source: "
        r"\code{results/suite_runs/*/report.json}.}\label{tab:replays}",
        r"\begin{tabularx}{\linewidth}{L{2.7cm} l Y r r r r L{2.2cm} r}",
        r"\toprule Version & Suite & Steps & Identical & Metadata & Tolerance & Differs & Verdict & Seconds \\",
        r"\midrule", *rows, r"\bottomrule", r"\end{tabularx}", r"\end{table}"])


def figure() -> None:
    S.apply()
    analyses = DATA["analyses"]
    columns = ["U1", "U2", "U3", "U4", "U5", "U6", "U7", "U8", "Spec.", "Lists"]
    fig, ax = plt.subplots(figsize=(6.6, 5.3))
    n = len(analyses)
    for i, a in enumerate(analyses):
        y = n - 1 - i
        waits = a["waits_on"] or ["Spec."]
        waits = ["Lists" if w == "lists" else w for w in waits]
        for j, col in enumerate(columns):
            if col in waits:
                ax.scatter(j, y, s=46, color=S.ACCENT, zorder=3, linewidths=0)
            else:
                ax.scatter(j, y, s=6, color=S.RULE, zorder=2, linewidths=0)
        ax.text(len(columns) - 0.2, y, STATUS_TEXT[a["status"]], va="center", ha="left", fontsize=7,
                color=STATUS_COLOR[a["status"]], fontweight="bold")
    ax.set_yticks(range(n))
    ax.set_yticklabels([f"{a['rank']}  {a['id']}  {a['short']}" for a in reversed(analyses)], fontsize=6.8)
    ax.set_xticks(range(len(columns)))
    ax.set_xticklabels(columns, fontsize=7.2)
    ax.xaxis.tick_top()
    counts = [sum(1 for a in analyses if col in (["Lists" if w == "lists" else w for w in a["waits_on"]]
                                                   or ["Spec."])) for col in columns]
    for j, c in enumerate(counts):
        ax.text(j, -1.05, str(c), ha="center", va="center", fontsize=7, color=S.MUTED)
    ax.text(-0.6, -1.05, "analyses waiting", ha="right", va="center", fontsize=6.6, color=S.MUTED)
    ax.set_xlim(-0.6, len(columns) + 0.9)
    ax.set_ylim(-1.6, n - 0.4)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0)
    ax.grid(False)
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "fig_decisions.pdf")
    fig.savefig(OUT / "fig_decisions.png", dpi=200)
    plt.close(fig)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "backlog_tables.tex").write_text("\n\n".join([analyses_table(), decisions_table()]) + "\n")
    (OUT / "tasks_table.tex").write_text(tasks_table() + "\n")
    (OUT / "replay_table.tex").write_text(replay_table() + "\n")
    figure()
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
