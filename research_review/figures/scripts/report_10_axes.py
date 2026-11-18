"""Figure: PT with 20 axes, intervals, simultaneous intervals and the random gene-set range."""
from report_10_common import *

D = OUT / "s2c_module_axes"
t = pd.read_csv(D / "axes_intervals.csv")
ref = pd.read_csv(D / "random_reference.csv")
emtab = pd.read_csv(OUT / "s2a_third_cohort" / "pt_axes_emtab.csv").set_index("axis")
order = ["fatty_acid_oxidation", "hif_target", "vegf_ligand_hypoxia", "angiogenesis", "immotion_angio", "endothelial_angio", "glycolysis", "hypoxia_glycolysis", "oxphos_tca", "t_effector", "immune", "immotion_teff", "javelin26", "mtorc1", "nutrient_stress_upr", "mtor_stress", "emt", "stromal", "myeloid_inflammation", "immotion_myeloid"]
names = dict(fatty_acid_oxidation="FAO", hif_target="HIF targets", vegf_ligand_hypoxia="VEGF ligand, hypoxia", angiogenesis="Angiogenesis", immotion_angio="IMmotion angiogenesis", endothelial_angio="Endothelial", glycolysis="Glycolysis", hypoxia_glycolysis="Hypoxia, glycolysis", oxphos_tca="OXPHOS, TCA", t_effector="T effector", immune="Immune", immotion_teff="IMmotion T effector", javelin26="JAVELIN 26", mtorc1="mTORC1", nutrient_stress_upr="Nutrient stress, UPR", mtor_stress="mTOR stress", emt="EMT", stromal="Stromal", myeloid_inflammation="Myeloid inflammation", immotion_myeloid="IMmotion myeloid")
fig, axes = plt.subplots(1, 3, figsize=(7.3, 3.9), gridspec_kw=dict(width_ratios=[1, 1, 0.92], wspace=0.1))
for ax, cohort, letter, color in ((axes[0], "TCGA", "a", BLUE), (axes[1], "CPTAC", "b", ORANGE)):
    part = t[(t.cohort == cohort) & (t.version == "U")].set_index("axis")
    r = ref[ref.cohort == cohort].set_index("axis")
    for k, axis in enumerate(order):
        y = -k
        ax.fill_betweenx([y - 0.42, y + 0.42], r.loc[axis, "random_q025"], r.loc[axis, "random_q975"], color=BAND, lw=0, zorder=1)
        row = part.loc[axis]
        ax.plot([row.sim_lo, row.sim_hi], [y, y], color=color, lw=0.6, alpha=0.55, zorder=2)
        interval(ax, y, row.r, row.lo, row.hi, color, lw=1.6, size=14)
    ax.axvline(0, color=MUTED, lw=0.7, zorder=1)
    ax.set_xlim(-0.75, 0.95)
    ax.set_ylim(-len(order) + 0.4, 0.6)
    ax.set_xlabel(f"Pearson r with PT, n = {int(part.n.iloc[0])}")
    ax.grid(axis="x", zorder=0)
    panel(ax, letter, cohort)
axes[0].set_yticks([-k for k in range(len(order))], [names[a] for a in order], fontsize=6.6)
axes[1].set_yticks([])
axes[1].spines["left"].set_visible(False)
ax = axes[2]
rows = []
labels = dict(U="unadjusted", P="purity, infiltration", N="nephron index", F="all, with clinical")
y = 0
ticks, tick_labels = [], []
for axis, title in (("fatty_acid_oxidation", "FAO"), ("myeloid_inflammation", "Myeloid")):
    for version in ("U", "P", "N", "F"):
        a = t[(t.cohort == "TCGA") & (t.axis == axis) & (t.version == version)].iloc[0]
        b = t[(t.cohort == "CPTAC") & (t.axis == axis) & (t.version == version)].iloc[0]
        interval(ax, y + 0.17, a.r, a.lo, a.hi, BLUE, size=12)
        interval(ax, y - 0.17, b.r, b.lo, b.hi, ORANGE, marker="s", size=12)
        ticks.append(y)
        tick_labels.append(f"{title}, {labels[version]}")
        y -= 1
    key = "FAO" if axis == "fatty_acid_oxidation" else "myeloid inflammation"
    e = emtab.loc[key]
    interval(ax, y, e.r, e.lo, e.hi, AQUA, marker="^", size=14)
    ticks.append(y)
    tick_labels.append(f"{title}, E-MTAB-1980")
    y -= 1.4
ax.axvline(0, color=MUTED, lw=0.7)
ax.set_xlim(-0.75, 0.95)
ax.yaxis.tick_right()
ax.spines["left"].set_visible(False)
ax.set_yticks(ticks, tick_labels, fontsize=6.0)
ax.set_xlabel("r with PT, 95% CI")
ax.grid(axis="x")
panel(ax, "c", "Adjustment")
save(fig, "axes")
