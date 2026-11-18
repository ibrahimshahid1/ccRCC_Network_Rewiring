"""Schematic for the research roadmap: priorities and dependencies. No data are plotted.

Run from the repository root:
    .venv/bin/python -I research_review/figures/scripts/research_roadmap_figures.py

Colour marks what an item is waiting for. The three slots are the first three of the
dataviz reference palette, validated all-pairs with validate_palette.js (light surface).
Aqua is below 3:1 on the surface, so every box also carries a printed "Waits on" line
and the legend names each colour: colour is never the only carrier.
"""
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

ROOT = Path(__file__).resolve().parents[3]
FIG = ROOT / "research_review" / "figures" / "research_roadmap"
FIG.mkdir(parents=True, exist_ok=True)

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, SECOND, MUTED, HAIR, SURFACE, BAND = "#0b0b0b", "#52514e", "#898781", "#c3c2b7", "#fcfcfb", "#f3f2ee"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 6.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "text.color": INK,
})

# id: (rank, title lines, waits-on text, colour)
NODES = {
    "I2": ("3", ["Encoder check: re-embed about", "20 slides at revision 2ae989a9"], "Waits on U1, U7", BLUE),
    "I1": ("2", ["Pathology review: 38 flagged", "tumors, with TCGA-CW-5591"], "Waits on U3, U7", ORANGE),
    "I4": ("6", ["Slide composition at scale", "(CTM on embedded tiles)"], "Waits on U2 or U7", BLUE),
    "I3": ("5", ["TPM composition retest on an", "RSEM table; plate; clamp"], "Waits on U7", BLUE),
    "I5": ("gate", ["Commit, release, reproduce", "the printed numbers"], "Waits on U4", BLUE),
    "I6": ("15", ["CPTAC purity tables", "(browser retrieval)"], "Waits on U7", BLUE),
    "I11": ("2a", ["Admixture rule elements on", "the published TCGA list"], "Waits on a spec", BLUE),
    "I10": ("16", ["Filtered comparator on the", "103 CPTAC tumors"], "Waits on a spec", BLUE),
    "N1": ("1", ["Encoder documented as independent:", "TCGA and CPTAC slides, RNA target"], "Waits on U5, U7", ORANGE),
    "N3": ("9", ["UTSW microarrays: frozen image PT", "with survival and grade, no RNA"], "Waits on U1, U7", BLUE),
    "N4": ("10", ["Frozen sections beside the RNA:", "benign tubules against PT score"], "Waits on U3, U7", ORANGE),
    "N2": ("4", ["CPTAC-3, 113 further patients:", "PT against distal comparator"], "Waits on U7", BLUE),
    "N6": ("12", ["Exact-slide annotation and", "the primary H2 analysis"], "Waits on U3", ORANGE),
    "N7": ("13", ["IMmotion150 public RNA table:", "myeloid term, PFS by arm"], "Waits on U7", BLUE),
    "N8": ("8", ["Published renal-identity scores:", "exact head-to-head comparison"], "Waits on gene lists", BLUE),
    "N5": ("11", ["Cell source: public single-cell", "and spatial cohorts"], "Waits on U7", BLUE),
    "L1": ("1", ["External slides with RNA, outside", "pretraining: UTSeq, IMmotion150"], "Waits on U6", ORANGE),
    "L5": ("18", ["HIF-1 and HIF-2 staining", "on the same tumors"], "Waits on U6, U8", AQUA),
    "L3": ("14", ["Treated cohorts: PT by arm", "(JAVELIN, CheckMate, IMmotion151)"], "Waits on U6, U7", ORANGE),
    "L2": ("7", ["Prospective tissue oxygen: the", "only test of low oxygen"], "Waits on U8", AQUA),
    "L6": ("19", ["Functional experiments:", "FAO flux, controlled oxygen"], "Waits on U8", AQUA),
    "L4": ("17", ["In situ cell source: multiplex", "RNA and protein on tissue"], "Waits on U8", AQUA),
}

COLS = {
    "A": (0.0, ["I2", "I1", "I11", "I10", "I4", "I3", "I5", "I6"]),
    "B": (35.0, ["N1", "N3", "N4", "N2", "N6", "N7", "N8", "N5"]),
    "C": (70.0, ["L1", "L5", "L3", "L2", "L6", "L4"]),
}
W, H, ROW = 30.0, 7.1, 8.75
TOP = 73.2

# row index in the 8-row grid. I7, I8 and I9 ran at stage 5 and left the chart; I10 and I11 took their place.
ROWS = {
    "I2": 0, "I1": 1, "I11": 2, "I10": 3, "I4": 4, "I3": 5, "I5": 6, "I6": 7,
    "N1": 0, "N3": 1, "N4": 2, "N2": 3, "N6": 4, "N7": 5, "N8": 6, "N5": 7,
    "L1": 0, "L5": 1, "L3": 2.4, "L2": 4.4, "L6": 5.4, "L4": 7,
}
EDGES = [
    ("I2", "N1"), ("N1", "L1"), ("I2", "N3"), ("I1", "N4"), ("I1", "N2"), ("I1", "N6"),
    ("I4", "N6"), ("I3", "N7"), ("I3", "N8"), ("N7", "L3"), ("N5", "L2"), ("N5", "L4"),
    ("L1", "L5"), ("L2", "L6"),
]


def main():
    fig, ax = plt.subplots(figsize=(6.5, 6.3))
    ax.set_xlim(-0.4, 100.4)
    ax.set_ylim(0, 105)
    ax.axis("off")
    fig.subplots_adjust(0, 0, 1, 1)

    # label stating what this is
    ax.text(0, 104.8, "Schematic, not data. Rank is a judgment of scientific information gain, not a computed score.",
            fontsize=6.8, fontweight="bold", va="top")

    # user decisions band
    ax.add_patch(Rectangle((0, 86.2), 100, 15.8, facecolor=BAND, edgecolor="none"))
    ax.text(1, 101.4, "Decisions only the user can make, referred to in each box as U1 to U8", fontsize=6.6, fontweight="bold", va="top")
    left = [
        "U1  Permit the encoder weights download (about 1.2 GB)",
        "U2  Check and back up the external drive, or approve downloaded slide copies",
        "U3  Engage a renal pathologist",
        "U4  Commit and release the code; decide on the 26 owner-only files",
    ]
    right = [
        "U5  Institutional account for a gated encoder (UNI or Prov-GigaPath)",
        "U6  Data requests to UT Southwestern, Roche and Pfizer",
        "U7  Approve public-data downloads and storage",
        "U8  Clinical collaboration and ethics approval",
    ]
    for i, t in enumerate(left):
        ax.text(1, 98.6 - i * 2.85, t, fontsize=6.1, va="top", color=INK)
    for i, t in enumerate(right):
        ax.text(53.5, 98.6 - i * 2.85, t, fontsize=6.1, va="top", color=INK)

    # column headers
    heads = {
        "A": ("Immediate", "Corrections and missing analyses with existing resources"),
        "B": ("Near-term", "Hypothesis tests, robustness, comparisons"),
        "C": ("Long-term", "Independent cohorts, orthogonal assays, experiments"),
    }
    for key, (x, _) in COLS.items():
        ax.text(x, 85.2, heads[key][0], fontsize=7.4, fontweight="bold", va="top")
        ax.text(x, 82.5, heads[key][1], fontsize=5.5, color=SECOND, va="top")

    centers = {}
    for key, (x, ids) in COLS.items():
        for nid in ids:
            y = TOP - ROWS[nid] * ROW
            centers[nid] = (x, y)
            rank, lines, wait, colour = NODES[nid]
            top_pri = rank == "1"
            ax.add_patch(FancyBboxPatch((x, y), W, H, boxstyle="round,pad=0,rounding_size=0.5",
                                        facecolor=SURFACE, edgecolor=INK if top_pri else HAIR,
                                        linewidth=1.3 if top_pri else 0.6, zorder=2))
            ax.add_patch(Rectangle((x + 0.15, y + 0.15), 1.1, H - 0.3, facecolor=colour, edgecolor="none", zorder=3))
            label = f"{nid}  rank {rank}" if rank != "gate" else f"{nid}  required, not ranked"
            ax.text(x + 2.0, y + H - 0.6, label, fontsize=6.0, fontweight="bold", va="top", zorder=4)
            ax.text(x + 2.0, y + H - 2.5, "\n".join(lines), fontsize=5.95, va="top", linespacing=1.12, zorder=4)
            ax.text(x + W - 0.8, y + H - 0.65, wait, fontsize=5.3, color=SECOND, va="top", ha="right", zorder=4)

    # dependency arrows: straight lines through the gutters, under the boxes
    for a, b in EDGES:
        xa, ya = centers[a]
        xb, yb = centers[b]
        if xa == xb:  # same column, adjacent rows: short vertical arrow
            start, end = (xa + W / 2, ya), (xb + W / 2, yb + H)
        else:
            start, end = (xa + W, ya + H / 2), (xb, yb + H / 2)
        ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=6, linewidth=0.7,
                                     color=SECOND, zorder=1, shrinkA=0, shrinkB=0.3))

    # legend, all three colours named, plus the arrow and the heavy outline
    ly = 4.0
    items = [
        (BLUE, "Local or public data, permission or spec first"),
        (ORANGE, "Needs a person or a data holder"),
        (AQUA, "Needs new tissue, imaging or experiments"),
    ]
    x = 0.0
    for colour, text in items:
        ax.add_patch(Rectangle((x, ly - 0.2), 1.3, 2.0, facecolor=colour, edgecolor="none"))
        ax.text(x + 2.0, ly + 0.8, text, fontsize=5.7, va="center", color=INK)
        x += 2.0 + len(text) * 0.86 + 2.2
    ax.add_patch(FancyArrowPatch((0.2, 1.2), (5.0, 1.2), arrowstyle="-|>", mutation_scale=6, linewidth=0.7, color=SECOND))
    ax.text(6.0, 1.2, "Result of the first item changes how the second is run or read", fontsize=5.7, va="center")
    ax.add_patch(FancyBboxPatch((56.0, 0.3), 3.2, 1.8, boxstyle="round,pad=0,rounding_size=0.3", facecolor=SURFACE, edgecolor=INK, linewidth=1.3))
    ax.text(60.2, 1.2, "Rank 1, the top scientific priority, has two routes", fontsize=5.7, va="center")

    fig.savefig(FIG / "fig_priorities.pdf")
    png = os.environ.get("ROADMAP_FIG_PNG")
    if png:  # optional preview outside the repository
        fig.savefig(png, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
