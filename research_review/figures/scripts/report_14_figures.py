"""Figures for report 14 (population controls). Everything is read from results/remediation_2026-11-06/s5_population_controls/.
Colors are the validated reference slots (blue, orange, aqua); identity is also carried by marker shape and a legend.
    .venv/bin/python -I research_review/figures/scripts/report_14_figures.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
R = ROOT / "results" / "remediation_2026-11-06" / "s5_population_controls"
FIG = ROOT / "research_review" / "figures" / "report_14"
FIG.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, RULE, GRID, BAND = "#1F2933", "#52606D", "#CBD2D9", "#E4E7EB", "#E8EBEF"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"], "font.size": 7.5, "axes.titlesize": 8, "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.labelsize": 7.5, "axes.edgecolor": RULE, "axes.linewidth": 0.6, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": INK, "xtick.major.width": 0.5, "ytick.major.width": 0, "xtick.major.size": 2.5, "ytick.major.size": 0, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "pdf.fonttype": 42, "savefig.bbox": "tight", "legend.frameon": False, "legend.fontsize": 7})
REBUILT, ALL_TUMOR = "gene z-scores rebuilt in the subset", "all-tumor gene z-scores"
STYLE = {REBUILT: (BLUE, "o", "Gene z-scores rebuilt in the subset"), ALL_TUMOR: (ORANGE, "s", "All-tumor gene z-scores"), "reference": (INK, "D", "All tumors, reference")}
TICKS = [0.25, 0.35, 0.5, 0.7, 1.0, 1.4, 2.0]


def mark(ax, y, x, lo, hi, color, marker, label=None):
    ax.plot([lo, hi], [y, y], color=color, lw=1.0, solid_capstyle="round", zorder=3)
    ax.scatter([x], [y], color=color, marker=marker, s=24, zorder=4, edgecolors="white", linewidths=0.5, label=label)


def hr_axis(ax, lo, hi, label="Hazard ratio per SD (log scale)"):
    ax.set_xscale("log")
    ax.set_xlim(lo, hi)
    ticks = [t for t in TICKS if lo <= t <= hi]
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.xaxis.grid(True, color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    ax.axvline(1, color=MUTED, lw=0.7, zorder=2)
    ax.set_xlabel(label)


def figure_population():
    cptac = pd.read_csv(R / "s5b_cptac" / "cptac_results.csv")
    cptac = cptac[cptac.result == "PT HR, four covariates"]
    tcga = pd.read_csv(R / "s5b_tcga" / "tcga_results.csv")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(wspace=0.62, width_ratios=[1.15, 1]))
    ax = axes[0]
    ref = cptac[cptac.set == "A all tumors"].iloc[0]
    ax.axvspan(ref.lo, ref.hi, color=BAND, zorder=1, lw=0)
    rows = [("All tumors", "A all tumors"), ("Flagged excluded", "B flagged excluded"), ("Labeled clear-cell", "R labeled clear-cell"), ("Clear-cell, flagged excluded", "RF labeled clear-cell, flagged excluded")]
    labels, ys = [], []
    y = 0
    seen = set()
    for name, key in rows:
        part = cptac[cptac.set == key]
        labels.append(f"{name}\n{int(part.n.iloc[0])} patients, {int(part.events.iloc[0])} deaths")
        if key == "A all tumors":
            ys.append(y)
            mark(ax, y, ref.estimate, ref.lo, ref.hi, *STYLE["reference"][:2], label=STYLE["reference"][2])
            y += 1
            continue
        ys.append(y + 0.14)
        for offset, standardization in ((0.0, REBUILT), (0.28, ALL_TUMOR)):
            row = part[part.standardization == standardization].iloc[0]
            color, marker, label = STYLE[standardization]
            mark(ax, y + offset, row.estimate, row.lo, row.hi, color, marker, label=label if standardization not in seen else None)
            seen.add(standardization)
        y += 1
    ax.set_yticks(ys)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    hr_axis(ax, 0.3, 1.2)
    ax.set_title("a  CPTAC, four covariates")
    ax.legend(loc="upper center", bbox_to_anchor=(0.2, -0.2), ncol=3, handletextpad=0.2, columnspacing=1.0)
    ax = axes[1]
    forms = [("With purity", "adjusted, with purity (483-patient form)"), ("No purity", "no purity (518-patient form)")]
    labels, ys = [], []
    y = 0
    for name, key in forms:
        part = tcga[tcga.form == key]
        ref = part[part.set == "all tumors"].iloc[0]
        labels.append(f"{name}, all tumors\n{int(ref.n)} patients, {int(ref.events)} deaths")
        ys.append(y)
        ax.fill_betweenx([y - 0.4, y + 1.75], ref.lo, ref.hi, color=BAND, zorder=1, lw=0)
        mark(ax, y, ref.estimate, ref.lo, ref.hi, *STYLE["reference"][:2])
        listed = part[part.set != "all tumors"]
        labels.append(f"{name}, ccRCC list\n{int(listed.n.iloc[0])} patients, {int(listed.events.iloc[0])} deaths")
        ys.append(y + 1.14)
        for offset, standardization in ((1.0, REBUILT), (1.28, ALL_TUMOR)):
            row = listed[listed.standardization == standardization].iloc[0]
            color, marker, _ = STYLE[standardization]
            mark(ax, y + offset, row.estimate, row.lo, row.hi, color, marker)
        y += 2.5
    ax.set_yticks(ys)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    hr_axis(ax, 0.5, 1.05)
    ax.set_xticks([0.5, 0.6, 0.7, 0.8, 1.0])
    ax.set_xticklabels(["0.5", "0.6", "0.7", "0.8", "1"])
    ax.set_title("b  TCGA, published ccRCC list")
    fig.savefig(FIG / "population_estimates.pdf")
    plt.close(fig)


def figure_reference_comparator():
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.75), gridspec_kw=dict(wspace=0.5, width_ratios=[1.1, 1, 1]))
    ax = axes[0]
    table = pd.read_csv(R / "s5a_reference" / "calibration_fao_myeloid.csv")
    cohorts = ["TCGA", "CPTAC", "E-MTAB-1980"]
    markers = dict(zip(cohorts, ("o", "s", "^")))
    colors = dict(zip(cohorts, (BLUE, ORANGE, AQUA)))
    ys, labels = [], []
    y = 0
    for score, name in (("fatty_acid_oxidation", "FAO"), ("myeloid_inflammation", "Myeloid")):
        for cohort in cohorts:
            row = table[(table.cohort == cohort) & (table.score == score)].iloc[0]
            ax.plot([row.RE_q025, row.RE_q975], [y, y], color=RULE, lw=4.5, solid_capstyle="butt", zorder=2)
            ax.plot([row.RE_median, row.RE_median], [y - 0.24, y + 0.24], color=MUTED, lw=0.9, zorder=3)
            ax.scatter([row.r], [y], color=colors[cohort], marker=markers[cohort], s=26, zorder=4, edgecolors="white", linewidths=0.5)
            ys.append(y)
            labels.append(f"{name}, {cohort}")
            y += 1
        y += 0.6
    ax.set_yticks(ys)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlim(-0.7, 0.9)
    ax.axvline(0, color=MUTED, lw=0.7, zorder=1)
    ax.xaxis.grid(True, color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    ax.set_xlabel("Pearson r with PT")
    ax.set_title("a  Expression-matched sets")
    marginal = pd.read_csv(R / "s5c_comparator" / "marginal_models.csv")
    joint = pd.read_csv(R / "s5c_comparator" / "joint_models.csv")
    scores = [("PT 10 genes", "PT", BLUE, "o"), ("Distal comparator, unfiltered", "Comparator, 137 genes", ORANGE, "s"), ("Distal comparator, filtered", "Comparator, filtered", AQUA, "^")]
    ax = axes[1]
    for i, cohort in enumerate(cohorts):
        for j, (key, label, color, marker) in enumerate(scores):
            row = marginal[(marginal.cohort == cohort) & (marginal.score == key)].iloc[0]
            mark(ax, i + (j - 1) * 0.22, row.HR, row.lo, row.hi, color, marker, label=label if i == 0 else None)
    ax.set_yticks(range(3))
    ax.set_yticklabels(cohorts)
    ax.invert_yaxis()
    hr_axis(ax, 0.25, 1.4)
    ax.set_title("b  Marginal, no purity")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, handletextpad=0.2, columnspacing=0.8)
    ax = axes[2]
    for i, cohort in enumerate(cohorts):
        row = joint[(joint.cohort == cohort) & (joint.comparator == "filtered")].iloc[0]
        mark(ax, i - 0.14, row.pt_hr, row.pt_lo, row.pt_hi, BLUE, "o")
        mark(ax, i + 0.14, row.comparator_hr, row.comparator_lo, row.comparator_hi, AQUA, "^")
    ax.set_yticks(range(3))
    ax.set_yticklabels(cohorts)
    ax.invert_yaxis()
    hr_axis(ax, 0.25, 1.4)
    ax.set_title("c  Joint, filtered list")
    fig.savefig(FIG / "reference_and_comparator.pdf")
    plt.close(fig)


if __name__ == "__main__":
    figure_population()
    figure_reference_comparator()
    print(sorted(p.name for p in FIG.iterdir()))
