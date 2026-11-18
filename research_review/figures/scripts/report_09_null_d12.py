"""Figures: empirical null with real performance, leave-one-site-out, intervals; D12 coupling."""
import json
import numpy as np
import pandas as pd
from report_09_common import *

R = OUT / "d09_d11_ridge"
M = OUT / "d09_d11_mil_refits"
summary = json.loads((R / "ridge_summary.json").read_text())
mil = json.loads((M / "mil_summary.json").read_text())
null_all = np.load(R / "null_all.npz")["ensemble"]
null_site = np.load(R / "null_within_site.npz")["ensemble"]
perms = pd.read_csv(M / "mil_permutation_rho.csv")
seeds = pd.read_csv(M / "seed_replicates.csv")
per_repeat = pd.read_csv(M / "seed_per_repeat_rho.csv")
loso = pd.read_csv(R / "leave_one_site_out.csv")
loso_mil = pd.read_csv(M / "leave_one_site_out_mil.csv").set_index("site")
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.75), gridspec_kw=dict(width_ratios=[1.35, 1, 1.15]))
ax = axes[0]
bins = np.linspace(-0.3, 0.55, 86)
ax.hist(null_all, bins=bins, color=BLUE, alpha=0.55, label="Shuffled across all patients", density=True, lw=0)
ax.hist(null_site, bins=bins, color=AQUA, alpha=0.55, label="Shuffled within site", density=True, lw=0)
top = ax.get_ylim()[1]
ax.vlines(perms.rho, 0, top * 0.09, color=ORANGE, lw=0.9, label="MIL shuffled, 10 seeds")
ax.axvline(-0.111, color=MUTED, lw=0.8, ls=(0, (3, 2)))
ax.text(-0.118, top * 0.97, "saved single\nMIL null", ha="right", va="top", fontsize=6, color=MUTED)
ax.axvline(summary["ensemble_rho"], color=INK, lw=1.0)
ax.text(summary["ensemble_rho"] - 0.008, top * 0.97, f"ridge\n{summary['ensemble_rho']:.3f}", ha="right", va="top", fontsize=6.3)
ax.axvline(0.4789, color=ORANGE, lw=1.0)
ax.text(0.4789 + 0.008, top * 0.97, "MIL\n0.479", ha="left", va="top", fontsize=6.3)
ax.set_xlim(-0.3, 0.58)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("Spearman, OOF prediction with label")
ax.legend(loc="upper left", bbox_to_anchor=(0.29, 0.72), fontsize=5.8, handlelength=1.2)
panel(ax, "a", "Empirical null, whole ridge pipeline")
ax = axes[1]
order = loso.sort_values("n", ascending=False)
y = np.arange(len(order))[::-1]
ax.plot([order.ci_lo, order.ci_hi], [y, y], color=BLUE, lw=0.9)
ax.scatter(order.spearman, y, color=BLUE, s=13, zorder=3, label="Ridge, bootstrap 95% CI")
ax.scatter(loso_mil.loc[order.site, "rho_mean_prediction"], y - 0.22, color=ORANGE, marker="s", s=12, zorder=3, label="MIL, 3 seeds")
ax.set_yticks(y, [f"{s} (n={n})" for s, n in zip(order.site, order.n)], fontsize=6.4)
ax.axvline(0, color=MUTED, lw=0.7)
ax.set_xlabel("Spearman in the held-out site")
ax.legend(loc="upper center", bbox_to_anchor=(0.35, -0.2), fontsize=5.6, frameon=False, ncol=1)
ax.grid(axis="x")
panel(ax, "b", "Leave one site out")
ax = axes[2]
rows = [("MIL, saved site bootstrap\n(fixed predictions)", 0.4789, 0.4103, 0.5390, ORANGE),
        (f"MIL, {mil['replicates']} seed replicates\n(ensemble range)", mil["ensemble_rho_mean"], mil["ensemble_rho_min"], mil["ensemble_rho_max"], ORANGE),
        ("MIL, single repeats\n(range)", mil["single_repeat_rho_mean"], mil["single_repeat_rho_min"], mil["single_repeat_rho_max"], ORANGE),
        ("Ridge, random site splits\n(400 refits)", summary["random_partition"]["rho_mean"], summary["random_partition"]["q025"], summary["random_partition"]["q975"], BLUE),
        ("Ridge, site bootstrap with refit\n(800 refits)", summary["site_bootstrap_refit"]["rho_median"], summary["site_bootstrap_refit"]["q025"], summary["site_bootstrap_refit"]["q975"], BLUE)]
y = np.arange(len(rows))[::-1]
for yi, (label, point, lo, hi, color) in zip(y, rows):
    ax.plot([lo, hi], [yi, yi], color=color, lw=1.0)
    ax.scatter([point], [yi], color=color, s=14, zorder=3)
ax.set_yticks(y, [r[0] for r in rows], fontsize=6.1)
ax.set_xlim(0.2, 0.6)
ax.set_xlabel("Spearman")
ax.grid(axis="x")
panel(ax, "c", "Interval by what is refit")
fig.tight_layout()
save(fig, "d09_d11_null")

# D12.
C = OUT / "d12_coupling"
random_sets = pd.read_csv(C / "random_gene_set_controls.csv")
pairs = pd.read_csv(C / "coupling_pairs.csv")
s = json.loads((C / "d12_summary.json").read_text())
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.7), gridspec_kw=dict(width_ratios=[1.1, 1]))
ax = axes[0]
ax.scatter(random_sets.rna_r_with_pt, random_sets.image_r_with_pt, s=4, color=MUTED, alpha=0.3, lw=0, label=f"Random 10-gene sets (n={s['n_sets']})", zorder=1)
grid = np.array([-0.4, 1.0])
ax.plot(grid, s["calibration_intercept"] + s["calibration_slope"] * grid, color=MUTED, lw=0.8, label=f"Control fit, slope {s['calibration_slope']:.2f}, intercept {s['calibration_intercept']:.2f}")
ax.plot([-0.4, 1], [-0.4, 1], color=RULE, lw=0.7, ls=(0, (3, 2)))
names = {"pt~fao": "FAO", "pt~myeloid": "myeloid", "pt~emt": "EMT", "pt~hif": "HIF", "pt~vegf": "VEGF", "pt~fao_shuffled": "shuffled FAO"}
for _, row in pairs.iterrows():
    ax.scatter(row.rna_r, row.ridge_independent_r, s=22, color=BLUE, zorder=3, edgecolors="white", linewidths=0.4)
    ax.annotate(names[row.pair], (row.rna_r, row.ridge_independent_r), xytext=(4, -8), textcoords="offset points", fontsize=6.3)
ax.set_xlabel("RNA r with PT score")
ax.set_ylabel("Image r, independent ridge predictors")
ax.legend(loc="upper left", fontsize=6)
ax.grid(True)
panel(ax, "a", "Independent ridge predictors and controls")
ax = axes[1]
heads = pd.read_csv(C / "mil_independent_heads.csv").set_index("head")
labels = [(h, n) for h, n in (("fao", "FAO"), ("myeloid", "Myeloid"), ("emt", "EMT"), ("faoshuffled", "Shuffled FAO")) if h in heads.index]
y = np.arange(len(labels))[::-1]
key = {"fao": "pt~fao", "myeloid": "pt~myeloid", "emt": "pt~emt", "faoshuffled": "pt~fao_shuffled"}
p = pairs.set_index("pair")
for yi, (head, _) in zip(y, labels):
    rna = heads.loc[head, "rna_r_with_pt"]
    ind = heads.loc[head, "independent_mil_r_with_pt"]
    ridge = p.loc[key[head], "ridge_independent_r"]
    shared = p.loc[key[head]].get("mil_shared_trunk_r")
    ax.scatter(rna, yi + 0.2, color=MUTED, s=16, marker="o", zorder=3, label="RNA" if yi == y[0] else None)
    ax.scatter(ridge, yi + 0.07, color=BLUE, s=16, marker="s", zorder=3, label="Ridge, independent" if yi == y[0] else None)
    ax.scatter(ind, yi - 0.07, color=ORANGE, s=16, marker="^", zorder=3, label="MIL, independent heads" if yi == y[0] else None)
    if pd.notna(shared):
        ax.scatter(shared, yi - 0.2, color=AQUA, s=16, marker="D", zorder=3, label="MIL, shared trunk (saved)" if yi == y[0] else None)
ax.axvline(0, color=MUTED, lw=0.7)
ax.set_yticks(y, [l[1] for l in labels])
ax.set_xlabel("r with the PT score or PT head")
ax.legend(loc="lower right", fontsize=5.8)
ax.grid(axis="x")
panel(ax, "b", "PT coupling by model")
fig.tight_layout()
save(fig, "d12_coupling")
