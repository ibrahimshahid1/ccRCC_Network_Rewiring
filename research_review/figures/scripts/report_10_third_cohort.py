"""Figure: E-MTAB-1980 replication with comparator, Kaplan-Meier and random gene-set reference."""
from lifelines import KaplanMeierFitter
from report_10_common import *

D = OUT / "s2a_third_cohort"
est = pd.read_csv(D / "survival_estimates.csv")
pool = pd.read_csv(OUT / "s4_adjudication" / "pooled_recomputed.csv")
km = pd.read_csv(D / "km_table.csv", index_col=0)
hrs = np.load(D / "random_set_hr.npy")
fig, axes = plt.subplots(1, 3, figsize=(7.3, 2.75), gridspec_kw=dict(width_ratios=[1.35, 1, 1], wspace=0.34))
ax = axes[0]
primary = est[est.method == "Cox unpenalized"]
order = ["TCGA", "CPTAC", "E-MTAB-1980"]
y = 0
ticks, labels = [], []
for cohort in order:
    p = primary[(primary.cohort == cohort) & (primary.score == "PT 10 genes")].iloc[0]
    c = primary[(primary.cohort == cohort) & (primary.score == "Distal comparator")].iloc[0]
    interval(ax, y + 0.17, p.HR, p.lo, p.hi, BLUE, label="PT, 10 genes" if y == 0 else None)
    interval(ax, y - 0.17, c.HR, c.lo, c.hi, ORANGE, marker="s", label="Distal comparator" if y == 0 else None)
    ticks.append(y)
    labels.append(f"{cohort}\n{int(p.n)} patients, {int(p.events)} deaths")
    y -= 1
for score, color, marker, shift in (("PT 10 genes", BLUE, "D", 0.17), ("Distal comparator", ORANGE, "D", -0.17)):
    r = pool[(pool.score == score) & (pool.method == "REML")].iloc[0]
    interval(ax, y + shift, r.HR, r.lo_hk_trunc, r.hi_hk_trunc, color, marker=marker)
ticks.append(y)
labels.append("Pooled, exploratory\nREML, floored Hartung-Knapp")
ax.axvline(1, color=MUTED, lw=0.7)
ax.set_xscale("log")
ax.set_xticks([0.4, 0.6, 0.8, 1, 1.2], ["0.4", "0.6", "0.8", "1", "1.2"])
ax.minorticks_off()
ax.set_xlim(0.33, 1.25)
ax.set_yticks(ticks, labels, fontsize=6.4)
ax.set_ylim(y - 0.6, 0.6)
ax.set_xlabel("HR per SD, adjusted, 95% CI")
ax.grid(axis="x")
ax.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.17), ncol=2, handletextpad=0.2, columnspacing=0.8)
panel(ax, "a", "Same model form in three cohorts")
ax = axes[1]
for name, color in (("low", ORANGE), ("middle", AQUA), ("high", BLUE)):
    part = km[km.tertile == name]
    fit = KaplanMeierFitter().fit(part.os_time, part.os_event)
    ax.step(fit.survival_function_.index, fit.survival_function_.iloc[:, 0], where="post", color=color, lw=1.1)
    last_t, last_s = fit.survival_function_.index[-1], fit.survival_function_.iloc[-1, 0]
    ax.text(last_t + 1.5, last_s, f"{name}", fontsize=6.4, va="center", color=INK)
ax.set_ylim(0, 1.03)
ax.set_xlim(0, 150)
ax.set_xlabel("Months")
ax.set_ylabel("Overall survival")
panel(ax, "b", "E-MTAB-1980 by PT tertile")
ax = axes[2]
values = hrs[np.isfinite(hrs)]
ax.hist(np.clip(values, 0.3, 2.5), bins=np.geomspace(0.3, 2.5, 45), color=BAND, edgecolor="white", linewidth=0.2)
pt = primary[(primary.cohort == "E-MTAB-1980") & (primary.score == "PT 10 genes")].HR.iloc[0]
di = primary[(primary.cohort == "E-MTAB-1980") & (primary.score == "Distal comparator")].HR.iloc[0]
top = ax.get_ylim()[1]
ax.axvline(pt, color=BLUE, lw=1.2)
ax.axvline(di, color=ORANGE, lw=1.2)
ax.axvline(np.percentile(values, 2.5), color=MUTED, lw=0.7, ls=(0, (3, 2)))
ax.text(pt * 1.03, top * 0.97, "PT", color=INK, fontsize=6.4, va="top")
ax.text(di * 0.98, top * 0.86, "distal", color=INK, fontsize=6.4, va="top", ha="right")
ax.text(np.percentile(values, 2.5) * 0.98, top * 0.7, "2.5th\npercentile", color=MUTED, fontsize=5.8, va="top", ha="right")
ax.set_xscale("log")
ax.set_xticks([0.4, 0.7, 1, 1.5, 2.5], ["0.4", "0.7", "1", "1.5", "2.5"])
ax.minorticks_off()
ax.set_xlabel("Adjusted HR, random scores")
ax.set_ylabel("Scores")
panel(ax, "c", "Random gene sets")
save(fig, "third_cohort")
