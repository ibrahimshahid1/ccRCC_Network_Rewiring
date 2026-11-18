"""Figures for report 12 (hypoxia analysis plan): one schematic and one calculation from power_curve.csv.
    .venv/bin/python -I research_review/figures/scripts/report_12_figures.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from report_10_common import *  # noqa: F403,E402

ROOT = Path(__file__).resolve().parents[3]
R = ROOT / "results" / "remediation_2026-11-05" / "hypoxia"
FIG = ROOT / "research_review" / "figures" / "report_12"
FIG.mkdir(parents=True, exist_ok=True)


def save(fig, name):
    fig.savefig(FIG / f"{name}.pdf")
    plt.close(fig)


def flow():
    fig, ax = plt.subplots(figsize=(7.3, 3.05))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 44)
    ax.axis("off")

    def box(x, y, w, h, title, body, edge=RULE, fill="#F7F8F9"):
        ax.add_patch(plt.Rectangle((x, y), w, h, facecolor=fill, edgecolor=edge, lw=0.8))
        ax.text(x + 0.8, y + h - 1.2, title, fontsize=6.9, fontweight="bold", va="top", color=INK)
        ax.text(x + 0.8, y + h - 4.6, body, fontsize=5.9, va="top", color=INK, linespacing=1.28)

    ax.text(0.5, 43.4, "Local or public data, days", fontsize=6.6, color=MUTED, va="top")
    ax.text(36, 43.4, "Large download or data request, weeks to months", fontsize=6.6, color=MUTED, va="top")
    ax.text(76, 43.4, "New tissue or imaging, a year or more", fontsize=6.2, color=MUTED, va="top")
    box(0.5, 28, 32, 12.5, "M1. Pathology review of flagged tumors", "30 TCGA and 8 CPTAC tumors lacking CA9 and\nNDUFA4L2. Decides whether they stay in the\nanalysis set for every later module.", edge=BLUE)
    box(0.5, 14.5, 32, 12, "M2. Normalization and handling", "Repeat Parts A to D on the Xena RSEM table.\nCPTAC clamp field against the scores.", edge=BLUE)
    box(0.5, 1, 32, 12, "M3. Treated RNA cohort", "IMmotion150 on cBioPortal, 263 samples.\nHallmark with the myeloid module given PT.", edge=BLUE)
    box(36, 22, 36.5, 18.5, "M4. Cell source", "Single-cell cohorts beyond the 7 local patients.\nMalignant-cell hypoxia score against the macrophage\nand endothelial states of the same patient.\nReplaces the bulk reading of the immune limb.", edge=ORANGE)
    box(36, 1, 36.5, 19.5, "M5. Independent images and HIF isoforms", "H&E with RNA outside the encoder pretraining set;\nfrozen ridge model; angiogenesis first, then Hallmark.\nHIF-1 alpha and HIF-2 alpha immunostaining on the\nsame tumors, with HIF-2 inhibitor response genes.", edge=ORANGE)
    box(76, 1, 23.5, 39.5, "M6. Direct oxygen measure", "Pimonidazole before nephrectomy,\nor FMISO PET before surgery.\nMulti-region RNA or spatial RNA\nwith recorded ischemia time.\n\nThe only module that can test\nlow tissue oxygen.\n\nAt least 55 patients for a\nregion-level r of 0.40 with\ncovariates; more with\nmultiple regions per tumor,\nby a design effect\nestimated in a pilot.", edge=AQUA)
    for (x0, y0, x1, y1) in ((32.5, 34, 36, 33), (32.5, 21, 36, 28), (32.5, 7, 36, 10), (72.5, 31, 76, 28), (72.5, 11, 76, 14)):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.7))
    save(fig, "fig_flow")


def power():
    curve = pd.read_csv(R / "power_curve.csv")
    fig, ax = plt.subplots(figsize=(5.2, 2.7))
    styles = {0.15: (MUTED, "-"), 0.20: (BLUE, "-"), 0.30: (ORANGE, "-"), 0.40: (AQUA, "-")}
    for r, (color, line) in styles.items():
        part = curve[curve.r == r]
        ax.plot(part.n, part.power, color=color, lw=1.4, ls=line, zorder=3)
        spot = {0.40: 0.40, 0.30: 0.52, 0.20: 0.64, 0.15: 0.76}[r]
        at = part[part.power >= spot].iloc[0]
        ax.text(at.n + 14, at.power - 0.015, f"r = {r:.2f}", fontsize=6.6, va="top")
    ax.axhline(0.8, color=RULE, lw=0.7, zorder=1)
    for n, name in ((101, "E-MTAB-1980"), (110, "CPTAC"), (483, "TCGA")):
        ax.axvline(n, color=GRID, lw=0.8, zorder=1)
    ax.text(116, 0.03, "CPTAC, n = 110", fontsize=6.2, rotation=90, va="bottom", color=INK)
    ax.text(487, 0.04, "TCGA complete cases, n = 483", fontsize=6.2, rotation=90, va="bottom", color=INK)
    ax.set_xlabel("Patients, or independent regions")
    ax.set_ylabel("Power, two-sided alpha 0.05")
    ax.set_xlim(0, 1000)
    ax.set_ylim(0, 1.02)
    ax.grid(axis="y", zorder=0)
    save(fig, "fig_power")


if __name__ == "__main__":
    flow()
    power()
    print("done")
