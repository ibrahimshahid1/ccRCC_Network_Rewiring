"""Figures: nested H2, competing explanations, CPTAC scale and penalized Cox."""
import numpy as np
import pandas as pd
from report_09_common import *

D = OUT / "d04_h2_nested"
models = pd.read_csv(D / "nested_cox_models.csv").set_index("model")
delta = pd.read_csv(D / "delta_c_contrasts.csv")
compete = pd.read_csv(D / "competing_explanations_recovery.csv")
fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.0), gridspec_kw=dict(width_ratios=[1, 1.2, 1.1]))
ax = axes[0]
rows = [("RNA PT alone", "M1 +RNA PT", "rna_pt", BLUE, "o"), ("Image PT alone", "M2 +image PT", "img_pt", ORANGE, "s"), ("RNA PT, both in", "M3 +RNA PT +image PT", "rna_pt", BLUE, "o"), ("Image PT, both in", "M3 +RNA PT +image PT", "img_pt", ORANGE, "s"),
        ("Image grade alone", "M4 +image grade", "img_grade", AQUA, "^"), ("Image PT, with\nimage grade+purity", "M7 +image grade +image purity +image PT", "img_pt", ORANGE, "s"), ("RNA PT, full model", "M9 +RNA PT +image grade +image purity +image PT", "rna_pt", BLUE, "o"), ("Image PT, full model", "M9 +RNA PT +image grade +image purity +image PT", "img_pt", ORANGE, "s")]
y = np.arange(len(rows))[::-1]
for yi, (label, model, term, color, marker) in zip(y, rows):
    r = models.loc[model]
    ax.plot([r[f"lo_{term}"], r[f"hi_{term}"]], [yi, yi], color=color, lw=0.9)
    ax.scatter([r[f"HR_{term}"]], [yi], color=color, marker=marker, s=14, zorder=3)
    ax.text(2.25, yi, f"{r[f'HR_{term}']:.2f}", va="center", ha="right", fontsize=6.2, color=INK)
ax.axvline(1, color=MUTED, lw=0.7)
ax.set_xscale("log"); ax.set_xticks([0.5, 0.7, 1, 1.5], ["0.5", "0.7", "1", "1.5"]); ax.minorticks_off(); ax.set_xlim(0.45, 2.3)
ax.set_yticks(y, [r[0] for r in rows], fontsize=6.2)
ax.set_xlabel("HR per SD, 95% CI")
ax.grid(axis="x")
panel(ax, "a", "Nested Cox")
ax = axes[1]
keep = ["RNA PT beyond clinical+ABSOLUTE", "image PT beyond clinical+ABSOLUTE (saved H2 contrast)", "image grade beyond clinical+ABSOLUTE", "image purity beyond clinical+ABSOLUTE", "image PT beyond RNA PT (primary H2 contrast)", "RNA PT beyond image PT", "image PT beyond image grade and purity", "image PT beyond RNA PT, image grade, image purity"]
names = ["RNA PT | clinical", "Image PT | clinical", "Image grade | clinical", "Image purity | clinical", "Image PT | RNA PT", "RNA PT | image PT", "Image PT | image grade, purity", "Image PT | RNA, image grade, purity"]
part = delta.set_index("contrast").loc[keep]
y = np.arange(len(keep))[::-1]
for yi, (_, row) in zip(y, part.iterrows()):
    ax.plot([row.ci_lo, row.ci_hi], [yi, yi], color=BLUE, lw=0.9)
    ax.scatter([row.delta_c_oob_mean], [yi], color=BLUE, s=14, zorder=3)
ax.axvline(0, color=MUTED, lw=0.7)
ax.set_yticks(y, names, fontsize=6.2)
ax.set_xlabel("Out-of-bag delta C, 95% interval")
ax.grid(axis="x")
panel(ax, "b", "Delta C (n=464, 160 events)")
ax = axes[2]
order = ["site (held-out sites)", "nephron index (RNA)", "pathologist composition (TOP+BOTTOM)", "ABSOLUTE linear", "ABSOLUTE spline", "clinical (age, sex, grade4, stage4)", "clinical+ABSOLUTE+composition+index", "image ridge", "image MIL (saved OOF)"]
labels = ["Site (held-out)", "Nephron index (RNA)", "Pathologist composition", "ABSOLUTE linear", "ABSOLUTE spline", "Clinical", "All baselines combined", "Image ridge", "Image MIL"]
part = compete.set_index("predictor").loc[order]
y = np.arange(len(order))[::-1]
for yi, (name, row) in zip(y, part.iterrows()):
    color = ORANGE if "image" in name else BLUE
    ax.plot([row.ci_lo, row.ci_hi], [yi, yi], color=color, lw=0.9)
    ax.scatter([row.spearman], [yi], color=color, s=14, zorder=3, marker="s" if "image" in name else "o")
ax.axvline(0, color=MUTED, lw=0.7)
ax.set_yticks(y, labels, fontsize=6.2)
ax.set_xlabel("Spearman with RNA PT, site-cluster CI")
ax.grid(axis="x")
panel(ax, "c", "Recovery, identical patients")
fig.tight_layout()
save(fig, "d04_h2")

# CPTAC.
C = OUT / "d07_cptac"
est = pd.read_csv(C / "cptac_survival_estimates.csv")
axis = pd.read_csv(C / "axis_correlations_linear_vs_log.csv")
fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.9), gridspec_kw=dict(width_ratios=[1.1, 1]))
ax = axes[0]
scores = [("PT no-FBP1, linear FPKM (repository)", "Linear FPKM (repository)"), ("PT no-FBP1, log2(FPKM+1)", "log2(FPKM+1)"), ("PT no-FBP1, log2(TPM+1), TCGA definition", "log2(TPM+1), TCGA definition"), ("PT no-FBP1, protein", "Protein")]
methods = [("Cox unpenalized", BLUE, "o", 0.2), ("Firth penalized, profile likelihood", ORANGE, "s", 0), ("Cox ridge penalizer 0.05", AQUA, "^", -0.2)]
y = np.arange(len(scores))[::-1]
for yi, (score, _) in zip(y, scores):
    for method, color, marker, shift in methods:
        r = est[(est.score == score) & (est.method == method)].iloc[0]
        ax.plot([r.lo, r.hi], [yi + shift, yi + shift], color=color, lw=0.9)
        ax.scatter([r.HR], [yi + shift], color=color, marker=marker, s=14, zorder=3, label=method.replace(", profile likelihood", "").replace(" penalizer 0.05", " (0.05)") if yi == y[0] else None)
ax.axvline(1, color=MUTED, lw=0.7)
ax.set_xscale("log"); ax.set_xticks([0.35, 0.5, 0.7, 1, 1.25], ["0.35", "0.5", "0.7", "1", "1.25"]); ax.minorticks_off()
ax.set_yticks(y, [s[1] for s in scores], fontsize=6.6)
ax.set_xlabel("PT hazard ratio per SD, 95% CI (n=104, 21 deaths)")
ax.grid(axis="x")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.0), fontsize=6)
ax.set_ylim(-0.55, len(scores) - 0.1 + 0.7)
panel(ax, "a", "CPTAC estimate by scale and estimator")
ax = axes[1]
keep = ["fatty_acid_oxidation", "hif_target", "vegf_ligand_hypoxia", "endothelial_angio", "immotion_angio", "glycolysis", "myeloid_inflammation", "immotion_myeloid", "emt", "stromal", "immune"]
part = axis.set_index("axis").loc[keep]
y = np.arange(len(keep))[::-1]
for yi, (name, row) in zip(y, part.iterrows()):
    ax.plot([row.r_linear_repo, row.r_log2], [yi, yi], color=RULE, lw=1.2, zorder=1)
ax.scatter(part.r_linear_repo, y, color=MUTED, s=15, marker="o", zorder=3, label="Linear FPKM (repository)")
ax.scatter(part.r_log2, y, color=BLUE, s=15, marker="s", zorder=3, label="log2(TPM+1)")
ax.axvline(0, color=MUTED, lw=0.7)
ax.set_yticks(y, keep, fontsize=6.2)
ax.set_xlabel("Pearson r with PT score, n=110")
ax.grid(axis="x")
ax.legend(loc="lower right", fontsize=6)
panel(ax, "b", "Axis correlations by RNA scale")
fig.tight_layout()
save(fig, "d07_cptac")
