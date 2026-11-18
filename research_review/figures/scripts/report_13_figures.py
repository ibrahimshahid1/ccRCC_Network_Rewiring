"""Figures for report 13: dependency graph and run order (schematic), and the effect of flooring the Hartung-Knapp multiplier (from output files).
    .venv/bin/python research_review/figures/scripts/report_13_figures.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "results" / "remediation_2026-11-05"
FIG = ROOT / "research_review" / "figures" / "report_13"
FIG.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, RULE, GRID, BAND = "#1F2933", "#52606D", "#CBD2D9", "#E4E7EB", "#EEF1F4"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"], "font.size": 7.5, "axes.titlesize": 8, "axes.titleweight": "bold", "axes.labelsize": 7.5, "axes.edgecolor": RULE, "axes.linewidth": 0.6, "axes.labelcolor": INK, "text.color": INK, "xtick.color": MUTED, "ytick.color": INK, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5, "ytick.major.size": 0, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "figure.dpi": 150, "savefig.bbox": "tight", "grid.color": GRID, "grid.linewidth": 0.5, "legend.frameon": False, "legend.fontsize": 6.8})


def box(ax, x, y, w, h, text, face="white", edge=RULE, size=6.4, weight="normal", color=INK):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=0.006", linewidth=0.7, edgecolor=edge, facecolor=face))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=size, fontweight=weight, color=color, linespacing=1.12)


def arrow(ax, a, b, color=MUTED, lw=0.6, style="-|>", rad=0.0):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=style, mutation_scale=5.5, linewidth=lw, color=color, shrinkA=0, shrinkB=0, connectionstyle=f"arc3,rad={rad}"))


def fig_dependency():
    order = pd.read_csv(OUT / "s4_manifest" / "run_order.csv")
    steps = order.stage.value_counts().to_dict()
    fig, ax = plt.subplots(figsize=(7.3, 5.05))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    columns = [(0.0, "Inputs, hashed"), (0.215, "Derived tables"), (0.44, "Analyses by stage"), (0.725, "Records"), (0.875, "Deliverables")]
    for x, title in columns:
        ax.text(x, 0.985, title, fontsize=7.2, fontweight="bold", color=INK, va="top")
    inputs = [("TCGA-KIRC RNA, clinical,\nWXS calls", 0.885), ("CPTAC-3 RNA, protein,\nclinical", 0.81), ("E-MTAB-1980, cBioPortal,\nSato 2013, public tables", 0.735), ("GSE159115 single cell", 0.66), ("510 embedding bags\n(encoder unverified)", 0.585), ("Saved MIL predictions,\nfolds, executed source", 0.51), ("GDC slide fields, raw SVS\ncopies, CTM checkpoint", 0.435)]
    for text, y in inputs:
        face = "#FCE9E1" if "unverified" in text else "white"
        edge = ORANGE if "unverified" in text else RULE
        box(ax, 0.0, y, 0.175, 0.062, text, face=face, edge=edge, size=5.5)
    derived = [("log2(TPM+1) caches,\nbulk_io, cptac_io", 0.86), ("PT score, modules,\ntumor tables with flag", 0.74), ("Non-PT nephron index\nand benign estimates", 0.62), ("Mean embeddings,\nfast ridge folds", 0.50)]
    for text, y in derived:
        box(ax, 0.215, y, 0.175, 0.07, text, size=5.9)
    stage_boxes = [("Stage 1: defects D01 to D30\nCPTAC scale, admixture verdict,\nH2, nulls, MIL refits", 0.80, BLUE), ("Stage 2: third cohort, sites,\naxes, flag and swap, extras,\nslide texture", 0.655, BLUE), ("Stage 3: hypoxia, specification\nand rule, Parts A to H,\ntwo amendments", 0.51, BLUE), ("Independent check,\nread only", 0.395, MUTED), ("Stage 4: floored intervals, replay,\ngate calibration, qualifiers,\nmanifest", 0.255, ORANGE)]
    heights = [0.115, 0.115, 0.115, 0.08, 0.115]
    for (text, y, color), h in zip(stage_boxes, heights):
        box(ax, 0.44, y, 0.235, h, text, face="white", edge=color, size=6.0)
    box(ax, 0.725, 0.70, 0.105, 0.115, "Claims\nregistry\nCSV", edge=INK, size=6.3, weight="bold")
    box(ax, 0.725, 0.50, 0.105, 0.115, "SHA-256\nmanifest\nCSV files", edge=INK, size=6.3)
    reports = [("Reports 09, 10", 0.80), ("Reports 11, 12", 0.67), ("Report 13", 0.54), ("Manuscripts\n(not edited here)", 0.395)]
    for text, y in reports:
        box(ax, 0.875, y, 0.125, 0.085, text, face=BAND if "not edited" in text else "white", size=6.1)
    for _, y in inputs:
        arrow(ax, (0.175, y + 0.031), (0.215, min(max(0.53, y + 0.02), 0.895)), lw=0.45)
    for _, y in derived:
        arrow(ax, (0.39, y + 0.035), (0.44, min(max(0.57, y + 0.05), 0.85)), lw=0.5)
    ys = [(y, h) for (_, y, _), h in zip(stage_boxes, heights)]
    for a, b in zip(ys[:2], ys[1:3]):
        arrow(ax, (0.5575, a[0]), (0.5575, b[0] + b[1]), color=BLUE, lw=0.8)
    arrow(ax, (0.5575, ys[2][0]), (0.5575, ys[3][0] + ys[3][1]), color=MUTED, lw=0.8)
    arrow(ax, (0.5575, ys[3][0]), (0.5575, ys[4][0] + ys[4][1]), color=MUTED, lw=0.8)
    for y, h in ys[:3] + [ys[4]]:
        arrow(ax, (0.675, y + h / 2), (0.725, 0.755), lw=0.5)
    arrow(ax, (0.675, ys[4][0] + ys[4][1] * 0.3), (0.725, 0.56), lw=0.5, color=ORANGE)
    for _, y in reports[:3]:
        arrow(ax, (0.83, 0.755), (0.875, y + 0.042), lw=0.55)
    arrow(ax, (0.83, 0.56), (0.875, 0.58), lw=0.55)
    arrow(ax, (0.875 + 0.0625, 0.54), (0.875 + 0.0625, 0.48), lw=0.6, style="-|>")
    ax.text(0.875 + 0.0625, 0.375, "impacts listed only", ha="center", va="top", fontsize=5.6, color=MUTED)
    # Run order strip.
    ax.text(0.0, 0.195, "Run order", fontsize=7.2, fontweight="bold", color=INK, va="top")
    strip = [("Historical pipeline:\ntiles, embeddings (XPS),\nMIL, ridge", 0.0, MUTED), (f"Stage 1\n{steps.get('Stage 1', 0)} steps", 0.205, BLUE), (f"Stage 2\n{steps.get('Stage 2', 0)} steps", 0.34, BLUE), (f"Stage 3\n{steps.get('Stage 3', 0)} steps", 0.475, BLUE), ("Independent\ncheck", 0.61, MUTED), (f"Stage 4\n{steps.get('Stage 4', 0)} steps", 0.745, ORANGE), ("Rebuild reports", 0.88, INK)]
    for i, (text, x, color) in enumerate(strip):
        width = 0.17 if i == 0 else 0.12 if i < 6 else 0.12
        box(ax, x, 0.07, width, 0.095, text, edge=color, size=6.0)
        if i < len(strip) - 1:
            arrow(ax, (x + width, 0.1175), (strip[i + 1][1], 0.1175), color=color, lw=0.8)
    ax.text(0.0, 0.035, "Schematic of how outputs depend on one another, not data. Step counts come from s4_manifest/run_order.csv. Orange outline marks stage 4 and the one input whose provenance could not be verified.", fontsize=5.8, color=MUTED, va="top")
    fig.savefig(FIG / "fig_dependency.pdf")
    plt.close(fig)


def fig_floor():
    meta = pd.read_csv(OUT / "s4_adjudication" / "meta_recomputed.csv")
    pooled = pd.read_csv(OUT / "s4_adjudication" / "pooled_recomputed.csv")
    meta = meta[(meta.method == "REML") & (meta.hk_multiplier < 1)]
    fig, axes = plt.subplots(1, 2, figsize=(7.3, 2.45), gridspec_kw=dict(wspace=0.62, width_ratios=[1, 1.0]))
    names = {"mil rho, sites with at least 20 patients": "MIL, 7 sites (primary)", "mil rho, bootstrap variance": "MIL, bootstrap variance", "mil rho, sites with at least 10 patients": "MIL, 9 sites", "mil rho, sites with at least 30 patients": "MIL, 6 sites", "ridge rho, sites with at least 30 patients": "Ridge, 6 sites", "MIL leave-one-site-out": "MIL, leave one site out"}
    ax = axes[0]
    rows = meta[meta.part == "image rho"]
    for i, row in enumerate(rows.itertuples()):
        y = -i
        ax.plot([row.lo_hk, row.hi_hk], [y + 0.14, y + 0.14], color=ORANGE, lw=1.1, solid_capstyle="butt", label="Unfloored, superseded" if i == 0 else None)
        ax.plot([row.lo_hk_trunc, row.hi_hk_trunc], [y - 0.14, y - 0.14], color=BLUE, lw=1.6, solid_capstyle="butt", label="Floored at 1" if i == 0 else None)
        ax.plot([row.estimate], [y], marker="o", ms=3, color=INK, zorder=3)
    ax.set_yticks([-i for i in range(len(rows))], [names.get(a, a) for a in rows.analysis], fontsize=6.5)
    ax.set_xlabel("Within-site Spearman, 95% interval")
    ax.grid(axis="x")
    ax.set_ylim(-len(rows) + 0.4, 0.6)
    ax.set_title("a  Image recovery, tissue source sites", loc="left")
    ax.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.2), ncol=2, handlelength=1.4, columnspacing=1.0)
    ax = axes[1]
    entries = []
    hr = meta[meta.part == "PT HR"]
    for row in hr.itertuples():
        entries.append(("PT alone in each site, k 5", row.estimate, row.lo_hk, row.hi_hk, row.lo_hk_trunc, row.hi_hk_trunc))
    for score, label in (("PT 10 genes", "PT score, three cohorts"), ("Distal comparator", "Distal score, three cohorts")):
        row = pooled[(pooled.score == score) & (pooled.method == "REML")].iloc[0]
        entries.append((label, row.HR, row.lo_hk, row.hi_hk, row.lo_hk_trunc, row.hi_hk_trunc))
    for i, (label, estimate, lo, hi, lo2, hi2) in enumerate(entries):
        y = -i
        ax.plot([lo, hi], [y + 0.14, y + 0.14], color=ORANGE, lw=1.1, solid_capstyle="butt")
        ax.plot([lo2, hi2], [y - 0.14, y - 0.14], color=BLUE, lw=1.6, solid_capstyle="butt")
        ax.plot([estimate], [y], marker="o", ms=3, color=INK, zorder=3)
    ax.axvline(1, color=MUTED, lw=0.7)
    ax.set_xscale("log")
    ax.set_xticks([0.5, 0.6, 0.7, 0.8, 1], ["0.5", "0.6", "0.7", "0.8", "1"])
    ax.minorticks_off()
    ax.set_yticks([-i for i in range(len(entries))], [e[0] for e in entries], fontsize=6.5)
    ax.set_ylim(-len(entries) + 0.4, 0.6)
    ax.set_xlabel("Pooled HR per SD, 95% interval")
    ax.grid(axis="x")
    ax.set_title("b  Pooled hazard ratios", loc="left")
    fig.savefig(FIG / "fig_floor.pdf")
    plt.close(fig)


if __name__ == "__main__":
    fig_dependency()
    fig_floor()
    print("wrote", FIG)
