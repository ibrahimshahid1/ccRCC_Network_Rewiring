"""Figures: D01 before and after; D19 module coordination across designs."""
import numpy as np
import pandas as pd
from report_09_common import *

# D01
table = pd.read_csv(OUT / "d01_scrna_reference" / "d01_estimator_comparison.csv")
units = pd.read_csv(OUT / "d01_scrna_reference" / "d01_unit_rewiring.csv")
labels = ["V0  self-inclusive\n(saved artifact)", "V1  normal donors\nleave self out", "V2  all units\nexclude own donor", "V3  matched reference\nand unit size", "V4  V3 plus depth\nthinned to 750 UMI"]
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9), gridspec_kw=dict(width_ratios=[1.15, 1]))
ax = axes[0]
y = np.arange(5)[::-1]
ax.barh(y, table.rewired_q10, height=0.42, color=BLUE, zorder=2)
for yi, value, shift in zip(y, table.rewired_q10, table.rewired_q10_after_unit_shift_removed):
    ax.text(value + 8, yi, f"{value} genes; {shift} after unit shift removed", va="center", fontsize=6.8, color=INK)
ax.set_yticks(y, labels, fontsize=6.8)
ax.set_xlim(0, 800)
ax.set_xlabel("Genes with BH q at most 0.10, of 800")
ax.grid(axis="x", zorder=0)
panel(ax, "a", "Per-gene count by reference design")
ax = axes[1]
order = ["V0", "V2", "V3", "V4"]
rng = np.random.default_rng(3)
for i, estimator in enumerate(order):
    part = units[units.estimator == estimator]
    for group, color, offset, marker in (("malignant", ORANGE, -0.13, "o"), ("normal", BLUE, 0.13, "s")):
        values = part[part.group == group].mean_rewiring.to_numpy()
        ax.scatter(i + offset + rng.uniform(-0.05, 0.05, len(values)), values, s=16, color=color, marker=marker, edgecolors="white", linewidths=0.4, zorder=3,
                   label=("Malignant patient (n=7)" if group == "malignant" else "Normal donor (n=3)") if i == 0 else None)
ax.set_xticks(range(4), order)
ax.set_ylabel("Mean rewiring per gene (sum of |delta z|)")
ax.grid(axis="y")
ax.set_ylim(9, 35)
ax.legend(loc="upper center", ncol=1)
panel(ax, "b", "Unit means under four designs")
fig.tight_layout()
save(fig, "d01_estimators")

# D19
long = pd.read_csv(OUT / "d19_module_coordination" / "unit_coordination.csv")
designs = [("panel genes only, full depth", "Panel\nfull"),
           ("panel genes only, 190 cells per unit, thinned to 1500 UMI, 30 draws", "Panel\n1500"),
           ("panel genes only, 190 cells per unit, thinned to 750 UMI, 30 draws", "Panel\n750"),
           ("all cells, full depth", "All\nfull"),
           ("all expressed genes, 190 cells per unit, thinned to 1500 UMI, 30 draws", "All\n1500"),
           ("190 cells per unit, thinned to 750 UMI, 30 draws", "All\n750")]
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=False)
for ax, module, title, letter in zip(axes, ("glycolysis", "PT_identity"), ("Glycolysis module", "PT-identity module"), "ab"):
    for i, (design, _) in enumerate(designs):
        part = long[(long.design == design) & (long.module == module)]
        for group, color, offset, marker in (("malignant", ORANGE, -0.14, "o"), ("normal", BLUE, 0.14, "s")):
            values = part[part.group == group].coordination.to_numpy()
            ax.scatter(np.full(len(values), i + offset), values, s=14, color=color, marker=marker, edgecolors="white", linewidths=0.4, zorder=3,
                       label=("Malignant patient (n=7)" if group == "malignant" else "Normal donor (n=3)") if i == 0 else None)
    ax.axhline(0.058, color=MUTED, lw=0.7, ls=(0, (3, 2)))
    ax.axvline(2.5, color=RULE, lw=0.7)
    ax.set_xticks(range(6), [d[1] for d in designs], fontsize=6.6)
    ax.set_xlabel("Gene list (panel or all expressed) and depth (UMI per cell)")
    ax.set_ylabel("Mean within-module |r| per unit")
    ax.grid(axis="y")
    panel(ax, letter, title)
axes[0].legend(loc="upper right")
axes[0].text(5.45, 0.048, "floor at 190 cells", ha="right", va="top", fontsize=6.3, color=MUTED)
axes[0].set_ylim(0.02, None)
axes[1].set_ylim(0.03, None)
fig.tight_layout()
save(fig, "d19_coordination")
