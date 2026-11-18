"""Figure: main results across phenotype flag and swap analysis sets."""
from report_10_common import *

t = pd.read_csv(OUT / "s2d_flag_swap" / "sensitivity_results.csv")
short = {"A all tumors": "A all", "B flagged excluded": "B flag out", "C TCGA-CW-5591 excluded": "C 5591 out", "D TCGA-CW-5591 uses -11A RNA": "D 5591 swapped", "E flagged excluded, TCGA-CW-5591 uses -11A RNA": "E flag out, 5591 swapped"}
colors = {"A all": MUTED, "B flag out": ORANGE, "C 5591 out": BLUE, "D 5591 swapped": BLUE, "E flag out, 5591 swapped": ORANGE}
groups = [("HR per SD", ["TCGA PT HR, M3 covariates", "TCGA PT HR, no purity", "CPTAC PT HR, 4 covariates"], ["TCGA, M3", "TCGA, no purity", "CPTAC"], 1.0),
          ("Pearson r with PT", ["TCGA PT with FAO, Pearson", "CPTAC PT with FAO, Pearson", "TCGA PT with myeloid inflammation, Pearson", "CPTAC PT with myeloid inflammation, Pearson"], ["TCGA, FAO", "CPTAC, FAO", "TCGA, myeloid", "CPTAC, myeloid"], 0.0),
          ("Spearman, image PT vs RNA PT", ["H1 MIL ensemble, restricted", "H1 ridge ensemble, restricted", "H1 ridge, complete refit in the set"], ["MIL, restricted", "Ridge, restricted", "Ridge, refit"], None),
          ("Out-of-bag delta C", ["Delta C, RNA PT beyond clinical and ABSOLUTE", "Delta C, image PT beyond clinical and ABSOLUTE", "Delta C, image PT beyond RNA PT"], ["RNA PT | clinical", "Image PT | clinical", "Image PT | RNA PT"], 0.0)]
fig, axes = plt.subplots(2, 2, figsize=(7.3, 4.9), gridspec_kw=dict(wspace=0.32, hspace=0.34))
for ax, (xlabel, results, names, null), letter in zip(axes.ravel(), groups, "abcd"):
    y = 0
    ticks = []
    for result, name in zip(results, names):
        part = t[t.result == result]
        part = part[part.set.isin(short)]
        n = len(part)
        ticks.append(y - (n - 1) * 0.17 / 2)
        for k, row in enumerate(part.itertuples()):
            label = short[row.set]
            interval(ax, y - k * 0.17, row.estimate, row.lo, row.hi, colors[label], size=9, lw=0.8, marker="s" if "swapped" in label else "o", label=label if result == results[0] else None)
        y -= n * 0.17 + 0.42
    if null is not None:
        ax.axvline(null, color=MUTED, lw=0.7)
    ax.set_yticks(ticks, names, fontsize=6.6)
    ax.set_xlabel(xlabel, fontsize=7)
    ax.grid(axis="x")
    ax.tick_params(axis="x", labelsize=6.2)
    panel(ax, letter)
axes[0, 0].set_xscale("log")
axes[0, 0].set_xticks([0.4, 0.6, 0.8, 1], ["0.4", "0.6", "0.8", "1"])
axes[0, 0].minorticks_off()
handles, labels = axes[1, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=5, bbox_to_anchor=(0.5, 0.0), handletextpad=0.2, columnspacing=1.0)
save(fig, "flag_swap")
