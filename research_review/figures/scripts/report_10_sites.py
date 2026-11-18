"""Figure: random-effects forests across tissue source sites."""
from report_10_common import *

D = OUT / "s2b_site_heterogeneity"
meta = pd.read_csv(OUT / "s4_adjudication" / "meta_recomputed.csv")
sites = pd.read_csv(D / "site_spearman.csv")
hr = pd.read_csv(D / "site_hr_lp.csv")
fig, axes = plt.subplots(1, 2, figsize=(7.3, 3.2), gridspec_kw=dict(wspace=0.62))
ax = axes[0]
mil = sites[sites.predictor == "mil"].sort_values("n", ascending=False)
ridge = sites[sites.predictor == "ridge"].set_index("site")
y = 0
ticks, labels = [], []
for row in mil.itertuples():
    half = 1.96 * np.sqrt(row.var_fhp)
    interval(ax, y + 0.16, row.spearman, np.tanh(row.z - half), np.tanh(row.z + half), BLUE, label="MIL" if y == 0 else None)
    r = ridge.loc[row.site]
    half = 1.96 * np.sqrt(r.var_fhp)
    interval(ax, y - 0.16, r.spearman, np.tanh(r.z - half), np.tanh(r.z + half), ORANGE, marker="s", label="Ridge" if y == 0 else None)
    ticks.append(y)
    labels.append(f"{row.site}, n = {row.n}")
    y -= 1
y -= 0.4
for name, color, shift in (("mil", BLUE, 0.16), ("ridge", ORANGE, -0.16)):
    m = meta[(meta.analysis == f"{name} rho, sites with at least 20 patients") & (meta.method == "REML")].iloc[0]
    ax.plot([m.pi_lo, m.pi_hi], [y + shift, y + shift], color=color, lw=3.2, alpha=0.28, solid_capstyle="butt")
    interval(ax, y + shift, m.estimate, m.lo_hk_trunc, m.hi_hk_trunc, color, marker="D", size=20)
ticks.append(y)
labels.append("Random effects\nband: prediction interval")
ax.axvline(0, color=MUTED, lw=0.7)
ax.set_yticks(ticks, labels, fontsize=6.6)
ax.set_xlim(-0.05, 1.0)
ax.set_xlabel("Within-site Spearman, image PT vs RNA PT, 95% CI")
ax.grid(axis="x")
ax.legend(loc="upper right", handletextpad=0.2)
panel(ax, "a", "Image recovery within held-out sites")
ax = axes[1]
y = 0
ticks, labels = [], []
for row in hr.sort_values("n", ascending=False).itertuples():
    interval(ax, y, row.HR, row.lo, row.hi, BLUE)
    ticks.append(y)
    labels.append(f"{row.site}, {row.n} patients, {row.deaths} deaths")
    y -= 1
y -= 0.4
m = meta[(meta.analysis.str.contains("primary")) & (meta.method == "REML")].iloc[0]
ax.plot([m.pi_lo, m.pi_hi], [y, y], color=BLUE, lw=3.2, alpha=0.28, solid_capstyle="butt")
interval(ax, y, m.estimate, m.lo_hk_trunc, m.hi_hk_trunc, BLUE, marker="D", size=20)
ticks.append(y)
labels.append("Random effects\nband: prediction interval")
s = meta[(meta.analysis == "PT HR, all covariates free, at least 15 deaths") & (meta.method == "REML")].iloc[0]
y -= 1.3
interval(ax, y, s.estimate, s.lo_hk_trunc, s.hi_hk_trunc, ORANGE, marker="D", size=20)
ticks.append(y)
labels.append("Sensitivity, covariates free\nk = 4")
ax.axvline(1, color=MUTED, lw=0.7)
ax.set_xscale("log")
ax.set_xticks([0.2, 0.4, 0.7, 1, 1.5], ["0.2", "0.4", "0.7", "1", "1.5"])
ax.minorticks_off()
ax.set_xlim(0.14, 1.6)
ax.set_yticks(ticks, labels, fontsize=6.6)
ax.set_xlabel("PT HR per cohort SD within site, 95% CI")
ax.grid(axis="x")
panel(ax, "b", "Adjusted PT hazard ratio")
save(fig, "sites")
