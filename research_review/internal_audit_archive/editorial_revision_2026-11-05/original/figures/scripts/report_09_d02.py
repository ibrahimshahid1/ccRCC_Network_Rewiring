"""Figures: D02 index validity, tumor-intrinsic evidence, conditional estimates."""
import json
import numpy as np
import pandas as pd
from scipy import stats
from report_09_common import *

A = OUT / "d02a_nephron_index"
tcga, cptac = pd.read_csv(A / "tumor_table_TCGA.csv", index_col=0), pd.read_csv(A / "tumor_table_CPTAC.csv", index_col=0)
results = pd.read_csv(A / "d02a_conditional_results.csv")
def get(cohort, name):
    r = results[(results.cohort == cohort) & (results.analysis == name)].iloc[0]
    return r


# Figure: validity and scatter.
fig, axes = plt.subplots(1, 3, figsize=(7.1, 2.55), gridspec_kw=dict(width_ratios=[1, 1, 1.05]))
ax = axes[0]
mix = pd.read_csv(A / "insilico_mixtures.csv")
for cohort, color, marker in (("TCGA", TCGA_COLOR, "o"), ("CPTAC", CPTAC_COLOR, "s")):
    part = mix[(mix.cohort == cohort)]
    x = part.true_f.replace(0, 0.002)
    ax.plot(x, part.f_median_mean.replace(0, np.nan).fillna(part.f_median_mean), color=color, marker=marker, ms=3.5, lw=1.1, label=cohort)
    ax.fill_between(x, part.f_median_q10.clip(lower=1e-4), part.f_median_q90, color=color, alpha=0.14, lw=0)
ax.plot([0.002, 0.3], [0.002, 0.3], color=MUTED, lw=0.6, ls=(0, (3, 2)))
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xticks([0.002, 0.01, 0.05, 0.3], ["0", "0.01", "0.05", "0.3"])
ax.minorticks_off()
ax.set_xlabel("Known benign fraction in the mixture")
ax.set_ylabel("Estimated benign fraction")
ax.legend(loc="upper left")
panel(ax, "a", "In-silico mixtures")
for ax, table, cohort, color, letter in ((axes[1], tcga, "TCGA", TCGA_COLOR, "b"), (axes[2], cptac, "CPTAC", CPTAC_COLOR, "c")):
    flagged = table.flag_non_ccrcc_phenotype.astype(bool)
    ax.scatter(table.I_log[~flagged], table.pt[~flagged], s=5, color=color, alpha=0.55, lw=0, zorder=2, label="ccRCC-like")
    ax.scatter(table.I_log[flagged], table.pt[flagged], s=11, facecolors="none", edgecolors=INK, linewidths=0.6, marker="^", zorder=3, label="CA9 and NDUFA4L2 low")
    rho = get(cohort, "Spearman PT vs I_log")
    ax.text(0.97, 0.97, f"Spearman {rho.estimate:+.3f}\n95% CI {rho.ci_lo:+.3f} to {rho.ci_hi:+.3f}\nn={int(rho.n)}", transform=ax.transAxes, ha="right", va="top", fontsize=6.6)
    ax.set_xlabel("Non-PT nephron index (tumor SD)")
    ax.set_ylabel("PT score")
    ax.grid(True)
    panel(ax, letter, f"{cohort} tumors")
axes[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, handletextpad=0.2, fontsize=6.3)
fig.tight_layout()
save(fig, "d02_index")

# Figure: intrinsic evidence.
fig, axes = plt.subplots(1, 3, figsize=(7.1, 2.7), gridspec_kw=dict(width_ratios=[1.15, 1, 1.05]))
ax = axes[0]
genes = pd.read_csv(OUT / "d02_verdict" / "pt_gene_evidence_table.csv", index_col=0)
concord = pd.read_csv(OUT / "d02_verdict" / "single_cell_vs_bulk_ratio.csv").set_index("cohort")
x = genes.ratio_benign_median.clip(lower=1e-4)
ax.plot([1e-4, 3], [1e-4, 3], color=MUTED, lw=0.6, ls=(0, (3, 2)))
ax.scatter(x, genes.TCGA_tumor_over_cortical, s=14, color=TCGA_COLOR, marker="o", edgecolors="white", linewidths=0.3, zorder=3, label=f"TCGA, rho {concord.loc['TCGA','spearman_sc_ratio_vs_bulk_ratio']:.2f}")
ax.scatter(x, genes.CPTAC_tumor_over_cortical, s=14, color=CPTAC_COLOR, marker="s", edgecolors="white", linewidths=0.3, zorder=3, label=f"CPTAC, rho {concord.loc['CPTAC','spearman_sc_ratio_vs_bulk_ratio']:.2f}")
offsets = {"ALDOB": (5, -8), "SLC34A1": (5, 3), "PCK1": (5, -7), "GATM": (-22, 3), "MIOX": (-20, -3), "GLYAT": (5, 1), "LRP2": (-20, 2), "CUBN": (5, -9), "CDHR5": (-24, 3), "SLC22A5": (5, 3)}
for gene, row in genes.iterrows():
    ax.annotate(gene, (max(row.ratio_benign_median, 1e-4), row.TCGA_tumor_over_cortical), xytext=offsets.get(gene, (3, 3)), textcoords="offset points", fontsize=5.6, color=MUTED)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("Malignant / benign PT, single cell (median of 7)")
ax.set_ylabel("Tumor / cortical normal, bulk TPM")
ax.legend(loc="lower right")
panel(ax, "a", "Gene pattern, cell versus bulk")
ax = axes[1]
for table, color, name in ((tcga, TCGA_COLOR, "TCGA"), (cptac, CPTAC_COLOR, "CPTAC")):
    for column, style, label in (("attr_share_cortical_f_cons", "-", "cortical anchor, consensus f"), ("attr_share_cortex_rich", (0, (3, 2)), "95th percentile ratio anchor")):
        values = np.sort(table[column].to_numpy())
        ax.step(values, np.arange(1, len(values) + 1) / len(values), color=color, ls=style, lw=1.0, label=f"{name}, {label}")
ax.axvline(0.5, color=MUTED, lw=0.6)
ax.set_xlabel("Share of PT TPM attributable to benign kidney")
ax.set_ylabel("Cumulative share of tumors")
ax.set_ylim(0, 1.01)
ax.legend(loc="lower right", fontsize=5.3, handlelength=2.2)
panel(ax, "b", "Linear attribution")
ax = axes[2]
scores = pd.read_csv(OUT / "d02c_scrna_pt" / "patient_pt_score.csv")
malignant = scores[scores.group == "malignant"].sort_values("score")
benign = scores[scores.group != "malignant"].sort_values("score")
ypos = np.arange(len(malignant))
ax.errorbar(malignant.score, ypos, xerr=[malignant.score - malignant.ci_lo, malignant.ci_hi - malignant.score], fmt="o", ms=3.5, color=ORANGE, elinewidth=0.8, capsize=0, label="Malignant cells")
ypos2 = np.arange(len(benign)) + len(malignant)
ax.errorbar(benign.score, ypos2, xerr=[benign.score - benign.ci_lo, benign.ci_hi - benign.score], fmt="s", ms=3.5, color=BLUE, elinewidth=0.8, capsize=0, label="Benign PT-A cells")
ax.set_yticks(np.r_[ypos, ypos2], list(malignant.unit) + list(benign.unit), fontsize=6)
ax.set_xlabel("PT score (malignant-cell z units)")
ax.grid(axis="x")
ax.legend(loc="center right", fontsize=6)
panel(ax, "c", "Patient as the unit")
fig.tight_layout()
save(fig, "d02_intrinsic")

# Figure: conditional estimates.
rows = [("Adjusted", "HR PT adjusted"), ("Adjusted + index", "HR PT adjusted + I_log"), ("Adjusted + index spline", "HR PT adjusted + spline I_log"),
        ("Corrected PT, cortical anchor (post hoc)", "AMEND HR corrected PT adjusted, cortical anchor, f_cons"), ("Lowest-index half", "HR PT adjusted, lowest-index half"), ("Highest-index half", "HR PT adjusted, highest-index half"),
        ("f_cons below 0.01 (post hoc)", "AMEND HR PT adjusted, f_cons < 0.01"), ("Phenotype flag excluded (post hoc)", "AMEND HR PT adjusted, phenotype flag excluded")]
fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.75), gridspec_kw=dict(width_ratios=[1.25, 1]))
ax = axes[0]
y = np.arange(len(rows))[::-1]
for cohort, color, marker, shift in (("TCGA", TCGA_COLOR, "o", 0.16), ("CPTAC", CPTAC_COLOR, "s", -0.16)):
    for yi, (label, name) in zip(y, rows):
        r = get(cohort, name)
        ax.plot([r.ci_lo, r.ci_hi], [yi + shift, yi + shift], color=color, lw=0.9)
        ax.scatter([r.estimate], [yi + shift], color=color, marker=marker, s=14, zorder=3, label=cohort if yi == y[0] else None)
ax.axvline(1, color=MUTED, lw=0.7)
ax.set_xscale("log"); ax.set_xticks([0.3, 0.5, 0.7, 1, 1.5, 2], ["0.3", "0.5", "0.7", "1", "1.5", "2"])
ax.minorticks_off()
ax.set_yticks(y, [r[0] for r in rows], fontsize=6.6)
ax.set_xlabel("PT hazard ratio per SD, 95% CI")
ax.legend(loc="upper right")
ax.grid(axis="x")
panel(ax, "a", "PT and survival, conditional on benign content")
ax = axes[1]
pairs = [("PT~FAO, TCGA", "TCGA", "Pearson PT vs FAO", "Partial Pearson PT vs FAO given I_log spline", "AMEND Pearson PT vs FAO, f_cons < 0.01"),
         ("PT~FAO, CPTAC", "CPTAC", "Pearson PT vs FAO", "Partial Pearson PT vs FAO given I_log spline", "AMEND Pearson PT vs FAO, f_cons < 0.01"),
         ("PT~myeloid, TCGA", "TCGA", "Pearson PT vs myeloid", "Partial Pearson PT vs myeloid given I_log spline", "AMEND Pearson PT vs myeloid, f_cons < 0.01"),
         ("PT~myeloid, CPTAC", "CPTAC", "Pearson PT vs myeloid", "Partial Pearson PT vs myeloid given I_log spline", "AMEND Pearson PT vs myeloid, f_cons < 0.01"),
         ("Image~RNA PT, TCGA", "TCGA", "Spearman image vs RNA PT", "Partial Spearman image vs RNA PT given I_log", "AMEND Spearman image vs RNA PT, f_cons < 0.01")]
y = np.arange(len(pairs))[::-1]
for yi, (label, cohort, raw, partial, low) in zip(y, pairs):
    for name, color, marker, shift, text in ((raw, MUTED, "o", 0.2, "All tumors"), (partial, BLUE, "s", 0, "Given index spline"), (low, ORANGE, "^", -0.2, "f_cons below 0.01")):
        r = get(cohort, name)
        if pd.notna(r.ci_lo):
            ax.plot([r.ci_lo, r.ci_hi], [yi + shift, yi + shift], color=color, lw=0.9)
        ax.scatter([r.estimate], [yi + shift], color=color, marker=marker, s=13, zorder=3, label=text if yi == y[0] else None)
ax.axvline(0, color=MUTED, lw=0.7)
ax.set_yticks(y, [p[0] for p in pairs], fontsize=6.6)
ax.set_xlabel("Correlation")
ax.legend(loc="center right", fontsize=6)
ax.grid(axis="x")
panel(ax, "b", "Couplings and image recovery")
fig.tight_layout()
save(fig, "d02_conditional")
