"""Shared style for report 10 figures. Same validated categorical slots as report 09; grey is reserved for reference distributions."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "results" / "remediation_2026-11-05"
FIG = ROOT / "research_review" / "figures" / "report_10"
FIG.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, RULE, GRID, BAND = "#1F2933", "#52606D", "#CBD2D9", "#E4E7EB", "#D5DAE0"
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"], "font.size": 7.5, "axes.titlesize": 8, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.labelsize": 7.5, "axes.edgecolor": RULE, "axes.linewidth": 0.6, "axes.labelcolor": INK, "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "figure.dpi": 150, "savefig.bbox": "tight", "lines.linewidth": 1.0, "grid.color": GRID, "grid.linewidth": 0.5, "legend.frameon": False, "legend.fontsize": 6.8})


def panel(ax, letter, title=""):
    ax.set_title(f"{letter}  {title}" if title else letter)


def save(fig, name):
    fig.savefig(FIG / f"{name}.pdf")
    plt.close(fig)


def interval(ax, y, x, lo, hi, color, marker="o", size=16, lw=1.0, zorder=3, label=None):
    ax.plot([lo, hi], [y, y], color=color, lw=lw, solid_capstyle="round", zorder=zorder)
    ax.scatter([x], [y], color=color, marker=marker, s=size, zorder=zorder + 1, edgecolors="white", linewidths=0.4, label=label)
