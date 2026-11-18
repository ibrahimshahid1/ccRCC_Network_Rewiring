"""Shared style for report 09 figures. Palette: first three validated categorical slots plus neutrals."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "results" / "remediation_2026-11-05"
FIG = ROOT / "research_review" / "figures" / "report_09"
FIG.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, RULE, GRID = "#1F2933", "#52606D", "#CBD2D9", "#E4E7EB"
TCGA_COLOR, CPTAC_COLOR = BLUE, ORANGE
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"], "font.size": 8, "axes.titlesize": 8.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.labelsize": 8, "axes.edgecolor": RULE, "axes.linewidth": 0.6, "axes.labelcolor": INK, "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "legend.fontsize": 7,
    "pdf.fonttype": 42, "svg.fonttype": "none", "figure.dpi": 150, "savefig.bbox": "tight", "lines.linewidth": 1.2, "grid.color": GRID, "grid.linewidth": 0.5})


def panel(ax, letter, title=""):
    ax.set_title(f"{letter}  {title}" if title else letter)


def save(fig, name):
    fig.savefig(FIG / f"{name}.pdf")
    plt.close(fig)
