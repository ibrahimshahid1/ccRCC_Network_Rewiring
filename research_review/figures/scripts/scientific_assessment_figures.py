"""Figures for scientific_assessment. Reads output tables only; computes nothing beyond selecting rows.
    .venv/bin/python -I research_review/figures/scripts/scientific_assessment_figures.py
"""
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[3]
R = ROOT / "results" / "remediation_2026-11-05"
OUT = ROOT / "research_review" / "figures" / "scientific_assessment"
OUT.mkdir(parents=True, exist_ok=True)

C1, C2, C3, INK, MUTED, GRID, BAND = "#2a78d6", "#eb6834", "#1baf7a", "#1f2933", "#52606d", "#e4e7eb", "#d9dee4"
plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"], "font.size": 7.5,
    "axes.titlesize": 8.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.labelsize": 7.5, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": MUTED, "axes.linewidth": 0.6, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": INK, "text.color": INK,
    "xtick.major.width": 0.6, "ytick.major.width": 0, "ytick.major.size": 0,
})


def clean(a):
    a.grid(axis="x", color=GRID, lw=0.6)
    a.set_axisbelow(True)
    a.spines["left"].set_visible(False)


# ---------------------------------------------------------------- Figure 1: axis, precedent, random reference
surv = pd.read_csv(R / "s2a_third_cohort" / "survival_estimates.csv")
surv = surv[surv.method == "Cox unpenalized"].set_index(["cohort", "score"])
pool = pd.read_csv(R / "s4_adjudication" / "pooled_recomputed.csv")
pool = pool[pool.method == "REML"].set_index("analysis")
kh = pd.read_csv(R / "s2a_third_cohort" / "khalil_abstract_values.csv").set_index("quantity").value

fig = plt.figure(figsize=(7.1, 3.3))
gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1], left=0.168, right=0.985, top=0.925, bottom=0.235, wspace=0.42)
a = fig.add_subplot(gs[0])
rows = ["TCGA", "CPTAC", "E-MTAB-1980"]
sub = {"TCGA": "518 patients, 171 deaths", "CPTAC": "104 patients, 21 deaths", "E-MTAB-1980": "99 patients, 23 deaths"}
tms = {"TCGA": kh["TMS HR per SD in TCGA-KIRC adjusted for stage purity and mutational burden"],
       "CPTAC": kh["TMS HR per SD in CPTAC-3"], "E-MTAB-1980": kh["TMS HR per SD in E-MTAB-1980 stage-adjusted"]}
for i, c in enumerate(rows):
    y = 3 - i
    p, d = surv.loc[(c, "PT 10 genes")], surv.loc[(c, "Distal comparator")]
    a.plot([p.lo, p.hi], [y + 0.2, y + 0.2], color=C1, lw=1.8, solid_capstyle="round")
    a.plot(p.HR, y + 0.2, "o", ms=5.2, color=C1, zorder=3)
    a.plot([d.lo, d.hi], [y - 0.02, y - 0.02], color=C2, lw=1.8, solid_capstyle="round")
    a.plot(d.HR, y - 0.02, "s", ms=4.8, color=C2, zorder=3)
    a.plot(tms[c], y - 0.25, "D", ms=4.6, color=C3, zorder=3)
pp, pd_ = pool.loc["PT 10 genes"], pool.loc["Distal comparator"]
a.plot([pp.pi_lo, min(pp.pi_hi, 1.7)], [0.2, 0.2], color="#9aa5b1", lw=0.9, zorder=1)
a.plot([pp.lo_hk_trunc, pp.hi_hk_trunc], [0.2, 0.2], color=C1, lw=1.8, solid_capstyle="round", zorder=2)
a.plot(pp.estimate, 0.2, "o", ms=5.2, color=C1, zorder=3)
a.plot([pd_.lo_hk_trunc, pd_.hi_hk_trunc], [-0.02, -0.02], color=C2, lw=1.8, solid_capstyle="round")
a.plot(pd_.estimate, -0.02, "s", ms=4.8, color=C2, zorder=3)
a.axvline(1, color=INK, lw=0.7, zorder=0)
a.set_xscale("log")
a.set_xticks([0.3, 0.5, 0.7, 1.0, 1.5])
a.set_xticklabels(["0.3", "0.5", "0.7", "1", "1.5"])
a.minorticks_off()
a.set_xlim(0.27, 1.7)
a.set_ylim(-0.55, 3.55)
a.set_yticks([3, 2, 1, 0])
a.set_yticklabels([f"{c}\n{sub[c]}" for c in rows] + ["Pooled, exploratory\nREML, k=3"], fontsize=6.8)
clean(a)
a.set_xlabel("Hazard ratio per SD, 95% interval")
a.set_title("a  Survival, same model form")

ax_i = pd.read_csv(R / "s2c_module_axes" / "axes_intervals.csv")
ax_i = ax_i[ax_i.version == "U"].set_index(["cohort", "axis"])
s5a = pd.read_csv(R.parent / "remediation_2026-11-06" / "s5_population_controls" / "s5a_reference" / "calibration_fao_myeloid.csv").set_index(["cohort", "score"])
expr = pd.read_csv(R / "hypoxia" / "a_axes" / "calibration_pt_with_scores.csv").set_index(["cohort", "score"])
items = [("fatty_acid_oxidation", "FAO", "s5"), ("hif_target", "HIF targets", "expr"), ("immotion_angio", "IMmotion150\nangiogenesis", "expr"),
         ("glycolysis", "Glycolysis", "expr"), ("myeloid_inflammation", "Myeloid\ninflammation", "s5")]
for k, (cohort, n) in enumerate([("TCGA", 533), ("CPTAC", 110)]):
    a = fig.add_subplot(gs[k + 1])
    ys = list(range(len(items)))[::-1]
    for y, (key, _, base) in zip(ys, items):
        if base == "s5":
            lo, hi = s5a.loc[(cohort, key), "RE_q025"], s5a.loc[(cohort, key), "RE_q975"]
        else:
            lo, hi = expr.loc[(cohort, key), "RE_q025"], expr.loc[(cohort, key), "RE_q975"]
        a.barh(y, hi - lo, left=lo, height=0.56, color=BAND, zorder=1)
        t = ax_i.loc[(cohort, key)]
        a.plot([t.lo, t.hi], [y, y], color=C1, lw=1.8, solid_capstyle="round", zorder=2)
        a.plot(t.r, y, "o", ms=5.2, color=C1, zorder=3)
    a.axvline(0, color=INK, lw=0.7, zorder=0)
    a.set_yticks(ys)
    a.set_yticklabels([i[1] for i in items] if k == 0 else [], fontsize=6.8)
    a.set_xlim(-0.65, 0.95)
    clean(a)
    a.set_xlabel(f"Pearson r with PT, n = {n}")
    a.set_title(f"{'bc'[k]}  {cohort}")
fig.legend(handles=[
    Line2D([0], [0], color=C1, lw=1.8, marker="o", ms=5, label="PT score, 95% interval"),
    Line2D([0], [0], color=C2, lw=1.8, marker="s", ms=4.6, label="Distal comparator"),
    Line2D([0], [0], color=C3, lw=0, marker="D", ms=4.6, label="Tissue Memory Score, from abstract"),
    Patch(color=BAND, label="Random gene sets, central 95%"),
], loc="lower center", ncol=4, frameon=False, fontsize=6.8, bbox_to_anchor=(0.5, 0.0), handlelength=1.6, columnspacing=1.4)
fig.savefig(OUT / "axis_precedent_random.pdf")
fig.savefig(OUT / "axis_precedent_random.png", dpi=170)
plt.close(fig)

# ---------------------------------------------------------------- Figure 2: image recovery and what lies beyond it
sens = pd.read_csv(R / "s2d_flag_swap" / "sensitivity_results.csv")
gets = lambda r, s: sens[(sens.result == r) & (sens.set == s)].iloc[0]
A, B = "A all tumors", "B flagged excluded"
mil_a, mil_b = gets("H1 MIL ensemble, restricted", A), gets("H1 MIL ensemble, restricted", B)
rid_a, rid_b = gets("H1 ridge ensemble, restricted", A), gets("H1 ridge, complete refit in the set", B)
mil = json.loads((R / "d09_d11_mil_refits" / "mil_summary.json").read_text())
rid = json.loads((R / "d09_d11_ridge" / "ridge_summary.json").read_text())
nul = pd.read_csv(R / "d09_d11_ridge" / "empirical_null_summary.csv")
nul = nul[(nul.permutation == "all") & (nul.statistic == "ensemble of 5 repeats")].iloc[0]
rnd = json.loads((R / "d14_pt_definitions" / "random_set_summary.json").read_text())
meta = pd.read_csv(R / "s4_adjudication" / "meta_recomputed.csv")
meta = meta[meta.method == "REML"].set_index("analysis")
wm = meta.loc["mil rho, sites with at least 20 patients"]
wr = meta.loc["ridge rho, sites with at least 20 patients"]

rows = [
    ("MIL, fixed predictions", mil_a.estimate, mil_a.lo, mil_a.hi, C1),
    ("MIL, new seeds, ensemble range", mil["ensemble_rho_mean"], mil["ensemble_rho_min"], mil["ensemble_rho_max"], C1),
    ("MIL, without 28 flagged tumors", mil_b.estimate, mil_b.lo, mil_b.hi, C1),
    ("MIL, mean within site (7 sites)", wm.estimate, wm.lo_hk_trunc, wm.hi_hk_trunc, C1),
    ("Ridge, fixed predictions", rid_a.estimate, rid_a.lo, rid_a.hi, C2),
    ("Ridge, 400 site partitions", rid["random_partition"]["rho_mean"], rid["random_partition"]["q025"], rid["random_partition"]["q975"], C2),
    ("Ridge, 800 site bootstraps, refit", rid["site_bootstrap_refit"]["rho_median"], rid["site_bootstrap_refit"]["q025"], rid["site_bootstrap_refit"]["q975"], C2),
    ("Ridge, refit without flagged tumors", rid_b.estimate, rid_b.lo, rid_b.hi, C2),
    ("Ridge, mean within site (7 sites)", wr.estimate, wr.lo_hk_trunc, wr.hi_hk_trunc, C2),
    ("Random 10-gene scores, ridge", rnd["random_rho_median"], rnd["random_rho_q025"], rnd["random_rho_q975"], "#7b8794"),
]
fig = plt.figure(figsize=(7.1, 3.35))
gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 0.9, 0.95], left=0.215, right=0.99, top=0.925, bottom=0.215, wspace=0.92)
a = fig.add_subplot(gs[0])
ys = list(range(len(rows)))[::-1]
for y, (_, e, lo, hi, c) in zip(ys, rows):
    a.plot([lo, hi], [y, y], color=c, lw=1.8, solid_capstyle="round", zorder=2)
    a.plot(e, y, "o", ms=5, color=c, zorder=3)
a.axvspan(nul.q025, nul.q975, color=BAND, zorder=0, lw=0)
a.axvline(0, color=INK, lw=0.7, zorder=1)
a.set_yticks(ys)
a.set_yticklabels([r[0] for r in rows], fontsize=6.6)
a.set_xlim(-0.2, 0.7)
clean(a)
a.set_xlabel("Spearman with RNA PT score, TCGA")
a.set_title("a  What the interval depends on")
a.set_ylim(-0.6, len(rows) - 0.4)

mo = pd.read_csv(R / "hypoxia" / "d_morphology" / "morphology_scores.csv").set_index("score")
nf = pd.read_csv(R / "hypoxia" / "f_flag_labels" / "morphology_noflag.csv").set_index("score")
labs = [("immotion_angio", "IMmotion150 angio."), ("hallmark_hypoxia", "Hallmark Hypoxia"), ("vegf_ligand_hypoxia", "VEGF ligand, hypoxia"),
        ("hif_target", "HIF targets"), ("ragnum32", "Ragnum"), ("winter_up", "Winter"), ("buffa_metagene", "Buffa")]
a = fig.add_subplot(gs[1])
ys = list(range(len(labs)))[::-1]
for y, (k, _) in zip(ys, labs):
    t = mo.loc[k]
    a.barh(y, t.RP_q975_T2, left=0, height=0.56, color=BAND, zorder=1)
    a.plot([t.T2_lo, t.T2_hi], [y, y], color=C1, lw=1.8, solid_capstyle="round", zorder=2)
    a.plot(t.T2, y, "o", ms=5, color=C1, zorder=3)
    a.plot(nf.loc[k, "T2"], y, "D", ms=4.2, mfc="white", mec=INK, mew=0.9, zorder=4)
a.set_yticks(ys)
a.set_yticklabels([x[1] for x in labs], fontsize=6.6)
a.set_xlim(0, 0.62)
clean(a)
a.set_xlabel("T2, partial Spearman beyond PT")
a.set_title("b  Beyond the PT score")

hal = pd.read_csv(R / "hypoxia" / "p_post_hoc" / "p2_hallmark_images.csv").sort_values("T2", ascending=False).reset_index(drop=True)
a = fig.add_subplot(gs[2])
y = hal.index.values
a.plot(hal.T2, y, "o", ms=3, color="#9aa5b1", zorder=2)
for name, c, txt in [("Hypoxia", C1, "Hypoxia, rank 11"), ("Angiogenesis", C2, "Angiogenesis, rank 1")]:
    t = hal[hal.hallmark_set == name].iloc[0]
    a.plot(t.T2, t.name, "o", ms=5.5, color=c, zorder=3)
    a.text(t.T2 + 0.025, t.name, txt, fontsize=6.4, va="center", ha="left")
a.invert_yaxis()
a.set_yticks([])
a.set_xlim(0, 1.3)
a.set_xticks([0, 0.2, 0.4])
a.grid(axis="x", color=GRID, lw=0.6)
a.set_axisbelow(True)
a.spines["left"].set_visible(False)
a.set_xlabel("T2, each set, post hoc")
a.set_title("c  50 Hallmark sets")
fig.legend(handles=[
    Line2D([0], [0], color=C1, lw=1.8, marker="o", ms=5, label="MIL (a); T2, 510 patients (b)"),
    Line2D([0], [0], color=C2, lw=1.8, marker="o", ms=5, label="Ridge (a)"),
    Line2D([0], [0], color=INK, lw=0, marker="D", ms=4.2, mfc="white", mew=0.9, label="T2 refit, 482 patients (b)"),
    Patch(color=BAND, label="Ridge null, central 95% (a); matched random scores, to 97.5th percentile (b)"),
], loc="lower center", ncol=2, frameon=False, fontsize=6.6, bbox_to_anchor=(0.5, -0.005), handlelength=1.6, columnspacing=1.4, labelspacing=0.3)
fig.savefig(OUT / "image_recovery_beyond.pdf")
fig.savefig(OUT / "image_recovery_beyond.png", dpi=170)
print("wrote figures to", OUT)
