"""Figure for project_status: estimates as first reported against estimates after correction.

Reads output tables only; computes nothing beyond selecting rows.
    .venv/bin/python -I research_review/figures/scripts/project_status_figures.py
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[3]
R = ROOT / "results" / "remediation_2026-11-05"
OUT = ROOT / "research_review" / "figures" / "project_status"
OUT.mkdir(parents=True, exist_ok=True)

NEW, OLD, INK, MUTED, GRID = "#2a78d6", "#eb6834", "#1f2933", "#52606d", "#e4e7eb"
plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"], "font.size": 7.5,
    "axes.titlesize": 8.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.labelsize": 7.5, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": MUTED, "axes.linewidth": 0.6, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": INK, "text.color": INK,
    "xtick.major.width": 0.6, "ytick.major.width": 0, "ytick.major.size": 0,
})

# ---- tables -------------------------------------------------------------------------------------
cptac = pd.read_csv(R / "d07_cptac" / "cptac_survival_estimates.csv")
cptac = cptac[cptac.method == "Cox unpenalized"].set_index("score")
pooled = pd.read_csv(R / "s4_adjudication" / "pooled_recomputed.csv")
pooled = pooled[pooled.method == "REML"].set_index("analysis")
loo = pd.read_csv(R / "s4_adjudication" / "loo_recomputed.csv")
loo = loo[(loo.method == "REML") & (loo.left_out == "CZ")].set_index("analysis")
meta = pd.read_csv(R / "s4_adjudication" / "meta_recomputed.csv")
meta = meta[meta.method == "REML"].set_index("analysis")
axes_t = pd.read_csv(R / "d07_cptac" / "axis_correlations_linear_vs_log.csv").set_index("axis")
genes = pd.read_csv(R / "d01_scrna_reference" / "d01_estimator_comparison.csv")
sens = pd.read_csv(R / "s2d_flag_swap" / "sensitivity_results.csv")
ridge_ref = sens[(sens.result == "H1 ridge ensemble, restricted") & (sens.set == "A all tumors")].iloc[0]
import json

ridge = json.loads((R / "d09_d11_ridge" / "ridge_summary.json").read_text())["site_bootstrap_refit"]


def row(table, key, est="estimate"):
    t = table.loc[key]
    return t[est], t.lo_hk, t.hi_hk, t.lo_hk_trunc, t.hi_hk_trunc


lin = cptac.loc["PT no-FBP1, linear FPKM (repository)"]
log = cptac.loc["PT no-FBP1, log2(TPM+1), TCGA definition"]
hr_rows = [("CPTAC PT score\n(RNA scale corrected)", (lin.HR, lin.lo, lin.hi), (log.HR, log.lo, log.hi))]
for label, table, key in [
    ("Three cohorts, PT score\n(exploratory)", pooled, "PT 10 genes"),
    ("Three cohorts, distal comparator\n(exploratory)", pooled, "Distal comparator"),
    ("Sites without CZ, primary model\n(post hoc)", loo, "PT HR with fixed clinical linear predictor"),
    ("Sites without CZ, covariates free\n(post hoc)", loo, "PT HR, all covariates free"),
]:
    e, a, b, c, d = row(table, key)
    hr_rows.append((label, (e, a, b), (e, c, d)))

e, a, b, c, d = row(meta, "mil rho, sites with at least 20 patients")
rho_rows = [
    ("MIL, within-site mean,\n7 sites", (e, a, b), (e, c, d)),
    ("Ridge, pooled recovery:\nfixed predictions, then refit\nwithin site bootstraps", (ridge_ref.estimate, ridge_ref.lo, ridge_ref.hi),
     (ridge["rho_median"], ridge["q025"], ridge["q975"])),
]

axis_rows = [
    ("immotion_angio", "IMmotion150 angiogenesis"), ("endothelial_angio", "Endothelial"),
    ("vegf_ligand_hypoxia", "VEGF ligand, hypoxia"), ("hif_target", "HIF targets"), ("glycolysis", "Glycolysis"),
    ("fatty_acid_oxidation", "FAO"), ("immune", "Immune"), ("stromal", "Stromal"),
    ("emt", "EMT"), ("myeloid_inflammation", "Myeloid inflammation"),
]

# ---- drawing ------------------------------------------------------------------------------------
fig, ax = plt.subplots(2, 2, figsize=(7.1, 5.9), gridspec_kw={"height_ratios": [1.15, 1], "width_ratios": [1.1, 1]})


def interval(a, y, vals, color, hollow, lw):
    est, lo, hi = vals
    a.plot([lo, hi], [y, y], color=color, lw=lw, solid_capstyle="round", zorder=2)
    a.plot(est, y, "o", ms=5.2, mfc="white" if hollow else color, mec=color, mew=1.2, zorder=3)


def forest(a, rows, gap=0.2):
    n = len(rows)
    for i, (label, old, new) in enumerate(rows):
        y = n - 1 - i
        interval(a, y + gap, old, OLD, True, 1.2)
        interval(a, y - gap, new, NEW, False, 1.8)
    a.set_yticks(range(n))
    a.set_yticklabels([r[0] for r in rows][::-1], fontsize=7)
    a.set_ylim(-0.6, n - 0.4)
    a.grid(axis="x", color=GRID, lw=0.6)
    a.set_axisbelow(True)
    a.spines["left"].set_visible(False)


a = ax[0, 0]
forest(a, hr_rows)
a.set_xscale("log")
a.set_xticks([0.4, 0.5, 0.6, 0.8, 1.0])
a.set_xticklabels(["0.4", "0.5", "0.6", "0.8", "1"])
a.minorticks_off()
a.set_xlim(0.32, 1.12)
a.axvline(1, color=INK, lw=0.7, zorder=1)
a.set_xlabel("Hazard ratio per SD, 95% interval")
a.set_title("a  Hazard ratios")

a = ax[0, 1]
forest(a, rho_rows, gap=0.14)
a.set_xlim(0.2, 0.7)
a.set_xlabel("Spearman rho with RNA PT score, interval")
a.set_title("b  Image recovery, TCGA")
a.set_ylim(-0.5, 1.5)

a = ax[1, 0]
ys = list(range(len(axis_rows)))[::-1]
for y, (key, label) in zip(ys, axis_rows):
    o, n = axes_t.loc[key, "r_linear_repo"], axes_t.loc[key, "r_log2"]
    a.plot([o, n], [y, y], color="#9aa5b1", lw=1.1, zorder=1)
    a.plot(o, y, "o", ms=5.2, mfc="white", mec=OLD, mew=1.2, zorder=3)
    a.plot(n, y, "o", ms=5.2, color=NEW, mec=NEW, zorder=3)
a.axvline(0, color=INK, lw=0.7, zorder=0)
a.set_yticks(ys)
a.set_yticklabels([x[1] for x in axis_rows], fontsize=7)
a.set_xlim(-0.72, 0.9)
a.grid(axis="x", color=GRID, lw=0.6)
a.set_axisbelow(True)
a.spines["left"].set_visible(False)
a.set_xlabel("Pearson r with PT score, CPTAC, 110 tumors")
a.set_title("c  CPTAC correlations by RNA scale")

a = ax[1, 1]
names = ["Self-inclusive reference,\nas first reported", "Normal donors leave\nthemselves out", "All units exclude\nown donor",
         "Matched reference\nand unit size", "Matched, thinned\nto 750 UMI"]
counts = genes.rewired_q10.tolist()
ys = list(range(5))[::-1]
a.barh(ys, counts, height=0.5, color=[OLD] + [NEW] * 4, zorder=2)
for y, c in zip(ys, counts):
    a.text(c + 12, y, f"{int(c)}", va="center", fontsize=7, color=INK)
a.set_yticks(ys)
a.set_yticklabels(names, fontsize=7)
a.set_xlim(0, 800)
a.text(790, 2.0, "No calibrated count exists.\nAll five read 0 after removing\nthe unit-level shift.", fontsize=6.6, color=MUTED, ha="right", va="center")
a.grid(axis="x", color=GRID, lw=0.6)
a.set_axisbelow(True)
a.spines["left"].set_visible(False)
a.set_xlabel("Genes at BH q at most 0.10, of 800")
a.set_title("d  Per-gene rewiring, GSE159115")

handles = [
    Line2D([0], [0], color=OLD, lw=1.2, marker="o", ms=5.2, mfc="white", mec=OLD, mew=1.2, label="As first reported"),
    Line2D([0], [0], color=NEW, lw=1.8, marker="o", ms=5.2, mfc=NEW, mec=NEW, label="After correction"),
]
fig.legend(handles=handles, loc="upper right", ncol=2, frameon=False, fontsize=7.5, bbox_to_anchor=(0.995, 1.005))
fig.tight_layout(rect=(0, 0, 1, 0.975), h_pad=1.4, w_pad=1.2)
fig.savefig(OUT / "old_vs_new.pdf")
fig.savefig(OUT / "old_vs_new.png", dpi=170)
print("wrote", OUT / "old_vs_new.pdf")
