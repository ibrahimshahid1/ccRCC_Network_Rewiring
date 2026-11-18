"""Figure: within malignant cells, protein level, curated endpoints and full-resolution covariates."""
from report_10_common import *

D = OUT / "s2e_extra"
cells = pd.read_csv(D / "malignant_cell_pt_fao.csv").sort_values("excess", ascending=False)
protein = pd.read_csv(D / "protein_axes.csv")
ends = pd.read_csv(D / "curated_endpoints.csv")
res = pd.read_csv(D / "full_resolution_covariates.csv")
fig, axes = plt.subplots(1, 3, figsize=(7.3, 2.7), gridspec_kw=dict(width_ratios=[1.0, 0.8, 0.95], wspace=0.95))
ax = axes[0]
for k, row in enumerate(cells.itertuples()):
    y = -k
    ax.fill_betweenx([y - 0.36, y + 0.36], row.random_q025, row.random_q975, color=BAND, lw=0)
    ax.plot([row.random_median, row.random_median], [y - 0.36, y + 0.36], color=MUTED, lw=0.8)
    ax.scatter([row.spearman_pt_fao], [y], color=BLUE, s=18, zorder=3, edgecolors="white", linewidths=0.4)
ax.set_yticks([-k for k in range(len(cells))], [f"{r.patient}, {r.cells} cells" for r in cells.itertuples()], fontsize=6.2)
ax.axvline(0, color=MUTED, lw=0.7)
ax.set_xlabel("Spearman across malignant cells")
ax.grid(axis="x")
panel(ax, "a", "PT with FAO, 7 tumors")
ax = axes[1]
s2c = pd.read_csv(OUT / "s2c_module_axes" / "axes_intervals.csv")
rna = s2c[(s2c.cohort == "CPTAC") & (s2c.axis == "fatty_acid_oxidation") & (s2c.version == "U")].iloc[0]
rna_m = s2c[(s2c.cohort == "CPTAC") & (s2c.axis == "myeloid_inflammation") & (s2c.version == "U")].iloc[0]
pf = protein[(protein.axis == "FAO") & (protein.version == "unadjusted")].iloc[0]
pm = protein[(protein.axis == "myeloid inflammation") & (protein.version == "unadjusted")].iloc[0]
interval(ax, 0, rna.r, rna.lo, rna.hi, ORANGE, label="RNA")
interval(ax, -0.5, pf.r, pf.lo, pf.hi, AQUA, marker="^", label="Protein")
interval(ax, -1.5, rna_m.r, rna_m.lo, rna_m.hi, ORANGE)
interval(ax, -2.0, pm.r, pm.lo, pm.hi, AQUA, marker="^")
ax.set_yticks([-0.25, -1.75], ["FAO\n9 of 9 proteins", "Myeloid\n5 of 13 proteins"], fontsize=6.4)
ax.axvline(0, color=MUTED, lw=0.7)
ax.set_xlim(-0.65, 0.95)
ax.set_ylim(-2.6, 0.5)
ax.set_xlabel("Pearson r with PT, 95% CI")
ax.grid(axis="x")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.52), handletextpad=0.2)
panel(ax, "b", "CPTAC, n = 110")
ax = axes[2]
items = []
for name, label in (("OS repository", "OS"), ("DSS CDR", "DSS"), ("PFI CDR", "PFI")):
    r = ends[(ends.endpoint == name) & (ends.model == "M3 covariates")].iloc[0]
    items.append((f"TCGA {label}, {int(r.events)} events", r.HR, r.lo, r.hi, BLUE))
for r in res.itertuples():
    if r.model.startswith("no purity"):
        continue
    items.append((f"{r.cohort}, 4-level grade, stage", r.hr_categorical, r.lo, r.hi, ORANGE))
for k, (label, hr, lo, hi, color) in enumerate(items):
    interval(ax, -k, hr, lo, hi, color)
ax.set_yticks([-k for k in range(len(items))], [i[0] for i in items], fontsize=6.2)
ax.axvline(1, color=MUTED, lw=0.7)
ax.set_xscale("log")
ax.set_xticks([0.4, 0.6, 0.8, 1], ["0.4", "0.6", "0.8", "1"])
ax.minorticks_off()
ax.set_xlabel("PT HR per SD, 95% CI")
ax.grid(axis="x")
panel(ax, "c", "Endpoints and covariates")
save(fig, "extra")
