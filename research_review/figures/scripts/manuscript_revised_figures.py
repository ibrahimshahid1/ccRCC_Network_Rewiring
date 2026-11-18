"""Figures 1, 3, 5 and 6 of research_review/manuscript_revised.tex.

Reads saved output tables only. No model is fitted and nothing is resampled. Fisher z intervals for the site panels are
recomputed from the z and variance columns of the site table, for plotting. Style follows the baseline Figures 1 to 4;
the third cohort color was checked with the dataviz validator (blue, orange, #0A8F6B: all checks pass, all pairs).

Figures 1 and 3 reproduce the plotting code of publication/scripts/publication_figures.py on the same tables, and they
write here so that publication/figures stays untouched. Figure 1 adds numbers at risk under panel a, counted from the
same table as the Kaplan-Meier curves. Figure 3 moves one annotation in panel b, a layout change only.

    .venv/bin/python research_review/figures/scripts/manuscript_revised_figures.py
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter
from matplotlib.lines import Line2D
from scipy import stats

ROOT = Path(__file__).resolve().parents[3]
R = ROOT / "results" / "remediation_2026-11-05"
X = ROOT / "results" / "hne_pt_morphology" / "runs" / "xps_2026-11-04_v1"
S5 = ROOT / "results" / "remediation_2026-11-06" / "s5_population_controls"
FIG = ROOT / "research_review" / "figures" / "manuscript_revised"
FIG.mkdir(parents=True, exist_ok=True)

BLUE, ORANGE, GREEN, GRAY, INK = "#2166AC", "#C65B26", "#0A8F6B", "#61666D", "#20252B"
BAND = "#E3E6E9"
COHORT = {"TCGA": BLUE, "CPTAC": ORANGE, "E-MTAB-1980": GREEN}
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 8.8, "axes.titleweight": "bold",
    "axes.labelsize": 8.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7, "legend.frameon": False,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#84909A", "axes.linewidth": 0.6,
    "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.pad_inches": 0.08,
})


def panel(ax, letter, title):
    ax.set_title(f"{letter}  {title}", loc="left", pad=7)


def hr_axis(ax, lo, hi, ticks):
    ax.set_xscale("log")
    ax.set_xlim(lo, hi)
    ax.set_xticks(ticks, [str(t) for t in ticks])
    ax.minorticks_off()
    ax.axvline(1, color=GRAY, lw=0.8, ls="--", zorder=1)
    ax.grid(axis="x", alpha=0.18)


def interval(ax, y, est, lo, hi, color, marker="o", size=4.6, lw=1.4, zorder=3):
    ax.plot([lo, hi], [y, y], color=color, lw=lw, solid_capstyle="round", zorder=zorder)
    ax.plot(est, y, marker, color=color, ms=size, mec="white", mew=0.5, zorder=zorder + 1)


def diamond(ax, y, est, lo, hi, color, half=0.26):
    ax.fill([lo, est, hi, est], [y, y + half, y, y - half], color=color, lw=0, zorder=4)


# Same rcParams as publication/scripts/publication_figures.py, so that Figures 1 and 3 keep their appearance.
PUB_RC = {"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 9, "axes.titleweight": "bold", "axes.labelsize": 9,
          "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 7.5, "legend.frameon": False, "axes.spines.top": False,
          "axes.spines.right": False, "axes.edgecolor": "#84909A", "axes.linewidth": 0.6, "pdf.fonttype": 42,
          "savefig.bbox": "tight", "savefig.pad_inches": 0.10}
RISK_TIMES = [0, 2, 4, 6, 8, 10]


def pub_panel(ax, k, title):
    ax.set_title(f"{k}  {title}", loc="left", pad=9)


def pub_save(fig, name):
    fig.savefig(FIG / f"{name}.pdf")
    fig.savefig(FIG / f"{name}.png", dpi=180)
    plt.close(fig)


def at_risk(durations, times):
    """Patients still under observation at each time, the Kaplan-Meier risk set read at that time."""
    return [int((durations >= t).sum()) for t in times]


def figure1():
    """Figure 1 of the baseline, with numbers at risk under panel a. Panels and data are otherwise those of the baseline."""
    t = pd.read_csv(R / "d02a_nephron_index/tumor_table_TCGA.csv", index_col=0)
    c = pd.read_csv(R / "d02a_nephron_index/tumor_table_CPTAC.csv", index_col=0)
    cond = pd.read_csv(R / "d02a_nephron_index/d02a_conditional_results.csv")
    get = lambda cohort, analysis: cond[(cond.cohort == cohort) & (cond.analysis == analysis)].iloc[0]
    defs = pd.read_csv(R / "d14_pt_definitions/pt_definitions.csv", index_col="definition")
    cp = pd.read_csv(R / "d07_cptac/cptac_survival_estimates.csv")
    with plt.rc_context(PUB_RC):
        fig, ax = plt.subplots(2, 2, figsize=(7.15, 6.7), layout="constrained")
        fig.set_constrained_layout_pads(w_pad=0.08, h_pad=0.08, wspace=0.10, hspace=0.12)
        ax_km, ax_b, ax_c, ax_d = ax[0, 0], ax[0, 1], ax[1, 0], ax[1, 1]
        # The risk table hangs under panel a; constrained layout keeps panels a and b on one baseline.
        ax_risk = ax_km.inset_axes([0, -0.555, 1, 0.27])

        f = t.dropna(subset=["pt", "os_time", "os_event"])
        ter = np.digitize(f.pt, f.pt.quantile([1 / 3, 2 / 3]).values)
        assert len(f) == 529 and int(f.os_event.sum()) == 173
        rows, table_rows = [("Lowest PT", ORANGE), ("Middle PT", GRAY), ("Highest PT", BLUE)], []
        for i, (name, color) in enumerate(rows):
            sub = f[ter == i]
            km = KaplanMeierFitter().fit(sub.os_time / 365.25, sub.os_event)
            ax_km.step(km.survival_function_.index, km.survival_function_.iloc[:, 0], where="post", color=color, lw=1.4, label=f"{name} (n={len(sub)})")
            counts = at_risk(sub.os_time / 365.25, RISK_TIMES)
            # Cross-check against the risk set of the fitted Kaplan-Meier table.
            events = km.event_table
            for time, count in zip(RISK_TIMES, counts):
                later = events[events.index >= time]
                assert count == (int(later.iloc[0].at_risk) if len(later) else 0), (name, time)
            table_rows.append((name, counts))
        ax_km.set(xlim=(0, 10), ylim=(0, 1.03), xlabel="Follow-up (years)", ylabel="Overall survival")
        ax_km.legend(loc="lower left")
        pub_panel(ax_km, "a", "TCGA survival by PT tertile")

        ax_risk.set_xlim(0, 10)
        ax_risk.set_ylim(-0.6, 2.6)
        ax_risk.set_xticks([])
        ax_risk.set_yticks([2, 1, 0], [r[0].split()[0] for r in table_rows], fontsize=7)
        ax_risk.tick_params(axis="y", length=0, pad=11)
        for side in ("top", "right", "left", "bottom"):
            ax_risk.spines[side].set_visible(False)
        for y, (name, counts) in zip([2, 1, 0], table_rows):
            for time, count in zip(RISK_TIMES, counts):
                ax_risk.text(time, y, str(count), ha="center", va="center", fontsize=7, color=INK)
        ax_risk.set_title("Numbers at risk, by PT tertile", loc="left", fontsize=7.5, fontweight="normal", pad=2)

        tr, cr = get("TCGA", "HR PT adjusted"), get("CPTAC", "HR PT adjusted")
        dt, pr = defs.loc["PanglaoDB distal tubule (comparator)"], cp[(cp.score == "PT no-FBP1, protein") & (cp.method == "Cox unpenalized")].iloc[0]
        forest = [("TCGA PT", tr.estimate, tr.ci_lo, tr.ci_hi, BLUE), ("TCGA distal", dt.tcga_hr, dt.tcga_lo, dt.tcga_hi, GRAY),
                  ("CPTAC PT", cr.estimate, cr.ci_lo, cr.ci_hi, ORANGE), ("CPTAC protein", pr.HR, pr.lo, pr.hi, ORANGE)]
        for i, (label, v, lo, hi, col) in enumerate(forest):
            y = len(forest) - 1 - i
            ax_b.plot([lo, hi], [y, y], color=col, lw=1.4)
            ax_b.plot(v, y, "o", color=col, ms=4.5)
        ax_b.set_yticks(range(len(forest))[::-1], [r[0] for r in forest])
        ax_b.axvline(1, color=GRAY, lw=0.8, ls="--")
        ax_b.grid(axis="x", alpha=0.18)
        ax_b.set_xscale("log")
        ax_b.set_xticks([0.4, 0.6, 0.8, 1, 1.2], [0.4, 0.6, 0.8, 1, 1.2])
        ax_b.minorticks_off()
        ax_b.set(xlim=(0.35, 1.25), xlabel="Adjusted HR per SD (95% CI)")
        pub_panel(ax_b, "b", "Clinical-adjusted associations")

        for a, col, name, k in [(ax_c, "fao", "FAO score", "c"), (ax_d, "myeloid", "Myeloid inflammation score", "d")]:
            for tab, cohort, color, marker in [(t, "TCGA", BLUE, "o"), (c, "CPTAC", ORANGE, "s")]:
                rr = stats.pearsonr(tab.pt, tab[col]).statistic
                a.scatter(tab.pt, tab[col], s=9 if marker == "o" else 13, alpha=0.45, marker=marker, c=color, linewidths=0, label=f"{cohort}: r={rr:.3f}")
            a.set(xlabel="PT score", ylabel=name)
            a.legend(loc="upper left" if col == "fao" else "upper right")
            pub_panel(a, k, "PT and " + ("FAO" if col == "fao" else "myeloid expression"))
        assert round(tr.estimate, 3) == 0.637 and round(tr.ci_lo, 3) == 0.551 and round(tr.ci_hi, 3) == 0.736
        assert round(cr.estimate, 3) == 0.732 and round(cr.ci_lo, 3) == 0.496 and round(cr.ci_hi, 3) == 1.080
        pub_save(fig, "figure1_molecular")
    for name, counts in table_rows:
        print("at risk", name, dict(zip(RISK_TIMES, counts)))


def figure3():
    """Layout-only redraw of Figure 3: the Observed ridge annotation in panel b moves clear of the legend."""
    o = pd.read_csv(X / "oof_abmil.csv")
    h = pd.read_csv(X / "h1_recovery.csv").iloc[0]
    with plt.rc_context(PUB_RC):
        fig, ax = plt.subplots(2, 2, figsize=(7.15, 6.25), layout="constrained")
        fig.set_constrained_layout_pads(w_pad=0.08, h_pad=0.08, wspace=0.12, hspace=0.12)
        a = ax[0, 0]
        a.scatter(o.rna_pt_identity_no_fbp1, o.img_pt_identity_no_fbp1, s=10, alpha=0.4, c=BLUE, linewidths=0)
        a.text(0.04, 0.96, "ρ=0.479 (95% CI 0.410–0.539)\nn=510; predictions fixed in bootstrap", transform=a.transAxes, va="top", fontsize=7.6)
        a.set(xlabel="RNA PT score", ylabel="Out-of-fold MIL prediction")
        pub_panel(a, "a", "MIL recovery across held-out sites")
        a = ax[0, 1]
        for name, color, label in [("null_all.npz", BLUE, "Across all patients"), ("null_within_site.npz", ORANGE, "Within source site")]:
            v = np.load(R / "d09_d11_ridge" / name)["ensemble"]
            a.hist(v, bins=np.linspace(-0.35, 0.52, 65), color=color, alpha=0.65, label=label)
        a.axvline(0.45707505490556427, color=INK, lw=1.2)
        # The only change from the baseline: the annotation sits left of the line, below the legend, in the empty part of the panel.
        a.text(0.44, 0.76, "Observed ridge: 0.457\nP=0.0001 per scheme", transform=a.get_xaxis_transform(), ha="right", va="top", fontsize=7.8)
        a.legend(loc="upper left", bbox_to_anchor=(0, 1.0))
        a.set(xlabel="Ridge Spearman correlation", ylabel="Permutation count")
        a.set_ylim(0, a.get_ylim()[1] * 1.35)
        pub_panel(a, "b", "Ridge permutation calibration")
        a = ax[1, 0]
        lr = pd.read_csv(R / "d09_d11_ridge/leave_one_site_out.csv").set_index("site")
        lm = pd.read_csv(R / "d09_d11_mil_refits/leave_one_site_out_mil.csv").set_index("site")
        y = np.arange(len(lr))
        a.errorbar(lr.spearman, y + 0.12, xerr=[lr.spearman - lr.ci_lo, lr.ci_hi - lr.spearman], fmt="o", color=BLUE, ms=4, lw=1, label="Ridge: conditional 95% CI")
        a.plot(lm.loc[lr.index].rho_mean_prediction, y - 0.12, "s", color=ORANGE, ms=4, label="MIL: 3-seed mean prediction")
        a.set_yticks(y, [f'{s} (n={int(lr.loc[s, "n"])})' for s in lr.index])
        a.set(xlim=(0, 1), xlabel="Within-site Spearman correlation")
        a.legend(loc="upper left", fontsize=7)
        a.set_ylim(-0.6, 8.3)
        pub_panel(a, "c", "Leave-one-site-out recovery")
        a = ax[1, 1]
        a.bar([0, 1], [h.spearman, 0.45703190391531917], color=[ORANGE, BLUE], width=0.5)
        a.set(xticks=[0, 1], xticklabels=["Attention MIL", "Mean-pooled ridge"], ylim=(0, 0.65), ylabel="Spearman correlation")
        a.text(0.5, 0.61, "Paired MIL − ridge: +0.022\n95% CI −0.013 to +0.065", ha="center", va="top", fontsize=8)
        for i, v in enumerate([h.spearman, 0.45703190391531917]):
            a.text(i, v + 0.015, f"{v:.3f}", ha="center", fontsize=9)
        pub_panel(a, "d", "Comparison of saved predictions")
        assert round(h.spearman, 3) == 0.479
        pub_save(fig, "figure3_recovery")


def figure5():
    est = pd.read_csv(R / "s2a_third_cohort/survival_estimates.csv")
    est = est[est.method.eq("Cox unpenalized")]
    pooled = pd.read_csv(R / "s4_adjudication/pooled_recomputed.csv")
    pooled = pooled[pooled.method.eq("REML")].set_index("analysis")
    joint = pd.read_csv(R / "s2a_third_cohort/joint_pt_distal.csv")
    random_hr = np.load(R / "s2a_third_cohort/random_set_hr.npy")
    meta = pd.read_csv(R / "s4_adjudication/meta_recomputed.csv")
    meta = meta[meta.method.eq("REML")].set_index("analysis")
    site_hr = pd.read_csv(R / "s2b_site_heterogeneity/site_hr_lp.csv")
    site_rho = pd.read_csv(R / "s2b_site_heterogeneity/site_spearman.csv")

    labeled = pd.read_csv(S5 / "s5b_cptac/cptac_results.csv")
    labeled = labeled[labeled.result.str.startswith("PT HR, four") & labeled.set.eq("R labeled clear-cell")
                      & labeled.standardization.str.startswith("gene z-scores rebuilt")].iloc[0]
    assert (int(labeled.n), int(labeled.events)) == (97, 20)

    fig = plt.figure(figsize=(7.2, 5.45))
    top = fig.add_gridspec(1, 3, left=0.135, right=0.985, top=0.95, bottom=0.59, wspace=0.13, width_ratios=[1, 1, 0.98])
    bottom = fig.add_gridspec(1, 2, left=0.205, right=0.985, top=0.47, bottom=0.08, wspace=0.40)
    ax_a = fig.add_subplot(top[0, 0])
    ax_b = fig.add_subplot(top[0, 1], sharey=ax_a)
    ax_c = fig.add_subplot(top[0, 2])
    ax_d = fig.add_subplot(bottom[0, 0])
    ax_e = fig.add_subplot(bottom[0, 1])

    # a, b: the same rows. Panel a holds each score alone, in one model form across cohorts, then the exploratory pooled
    # rows. Panel b holds PT and distal entered jointly, with the reading of the written rule above each cohort.
    read = {"TCGA": "favors PT over distal", "CPTAC": "not separable", "E-MTAB-1980": "not separable"}
    labels, y = [], 0
    for cohort in ["TCGA", "CPTAC", "E-MTAB-1980"]:
        ax_b.text(0.315, -y + 0.72, read[cohort], fontsize=6.6, color=GRAY, ha="left", va="center")
        for score, term, tag, marker in [("PT 10 genes", "pt", "PT", "o"), ("Distal comparator", "distal", "distal", "s")]:
            row = est[est.cohort.eq(cohort) & est.score.eq(score)].iloc[0]
            interval(ax_a, -y, row.HR, row.lo, row.hi, COHORT[cohort], marker)
            row = joint[joint.cohort.eq(cohort) & joint.term.eq(term)].iloc[0]
            interval(ax_b, -y, row.HR, row.lo, row.hi, COHORT[cohort], marker)
            labels.append((-y, f"{cohort} {tag}"))
            y += 1
        if cohort == "CPTAC":
            # Post hoc row, panel a only: PT on the tumors the source study labeled clear-cell. Open marker and dashed line.
            y += 0.3
            ax_a.plot([labeled.lo, labeled.hi], [-y, -y], color=ORANGE, lw=1.4, ls=(0, (2.2, 1.2)), zorder=3)
            ax_a.plot(labeled.estimate, -y, "o", mfc="white", mec=ORANGE, mew=1.2, ms=4.8, zorder=4)
            labels.append((-y, "CPTAC PT, clear-cell\n(post hoc)"))
            y += 1
        y += 0.65
    for score, tag in [("PT 10 genes", "PT"), ("Distal comparator", "distal")]:
        row = pooled.loc[score]
        ax_a.plot([row.pi_lo, row.pi_hi], [-y, -y], color=GRAY, lw=0.7, zorder=2)
        diamond(ax_a, -y, row.estimate, row.lo_hk_trunc, row.hi_hk_trunc, GRAY)
        labels.append((-y, f"Pooled {tag}"))
        y += 1
    ax_a.set_yticks([l[0] for l in labels], [l[1] for l in labels], linespacing=0.95)
    hr_axis(ax_a, 0.25, 1.9, [0.3, 0.5, 1, 1.5])
    ax_a.set_ylim(-y + 0.45, 1.0)
    ax_a.set_xlabel("Adjusted HR per SD (95% CI)")
    panel(ax_a, "a", "Each score alone")
    hr_axis(ax_b, 0.3, 1.9, [0.5, 1, 1.5])
    ax_b.tick_params(axis="y", labelleft=False, length=0)
    ax_b.set_xlabel("Adjusted HR per SD (95% CI)")
    panel(ax_b, "b", "Joint model")

    # c: random 10-gene scores in E-MTAB-1980.
    values = random_hr[np.isfinite(random_hr)]
    bins = np.logspace(np.log10(0.3), np.log10(3.0), 46)
    ax_c.hist(values, bins=bins, color="#B4BBC2", edgecolor="white", linewidth=0.25)
    q_lo, q_hi = np.percentile(values, [2.5, 97.5])
    peak = ax_c.get_ylim()[1]
    pt = est[est.cohort.eq("E-MTAB-1980") & est.score.eq("PT 10 genes")].iloc[0].HR
    distal = est[est.cohort.eq("E-MTAB-1980") & est.score.eq("Distal comparator")].iloc[0].HR
    ax_c.axvline(pt, color=GREEN, lw=1.3, zorder=3)
    ax_c.axvline(distal, color=GREEN, lw=1.3, ls=(0, (2, 1.2)), zorder=3)
    ax_c.plot([q_lo, q_hi], [peak * 1.03, peak * 1.03], color=GRAY, lw=1.0, solid_capstyle="butt")
    ax_c.text(1.12, peak * 1.06, "central 95%", fontsize=6.4, color=GRAY, ha="center", va="bottom")
    ax_c.text(pt * 1.05, peak * 1.36, "solid: PT, 5.65 percentile", fontsize=6.4, color=INK, ha="left", va="center")
    ax_c.text(pt * 1.05, peak * 1.25, "dotted: distal, 1.60", fontsize=6.4, color=INK, ha="left", va="center")
    ax_c.set_xscale("log")
    ax_c.set_xlim(0.3, 3.0)
    ax_c.set_xticks([0.5, 1, 2], ["0.5", "1", "2"])
    ax_c.minorticks_off()
    ax_c.set_ylim(0, peak * 1.43)
    ax_c.set_xlabel("HR per SD, E-MTAB-1980")
    ax_c.yaxis.tick_right()
    ax_c.yaxis.set_label_position("right")
    ax_c.spines["left"].set_visible(False)
    ax_c.spines["right"].set_visible(True)
    ax_c.set_ylabel("Random 10-gene sets", labelpad=2)
    panel(ax_c, "c", "Random scores")

    # d: within-site PT HR with a fixed clinical linear predictor.
    primary = meta.loc["PT HR with fixed clinical linear predictor (primary)"]
    free = meta.loc["PT HR, all covariates free, at least 15 deaths"]
    n_rows = len(site_hr)
    ax_d.axvspan(primary.pi_lo, primary.pi_hi, color=BAND, lw=0, zorder=0)
    ticks, tick_labels = [], []
    for i, row in enumerate(site_hr.itertuples()):
        interval(ax_d, -i, row.HR, row.lo, row.hi, BLUE)
        ticks.append(-i)
        tick_labels.append(f"{row.site} ({row.n}, {row.deaths})")
    diamond(ax_d, -n_rows, primary.estimate, primary.lo_hk_trunc, primary.hi_hk_trunc, INK)
    ticks.append(-n_rows)
    tick_labels.append("Random-effects mean")
    interval(ax_d, -n_rows - 1.15, free.estimate, free.lo_hk_trunc, free.hi_hk_trunc, GRAY, "D", size=3.8, lw=1.0)
    ticks.append(-n_rows - 1.15)
    tick_labels.append("Mean, covariates free")
    ax_d.set_yticks(ticks, tick_labels)
    hr_axis(ax_d, 0.14, 1.7, [0.2, 0.5, 1, 1.5])
    ax_d.set_ylim(-n_rows - 1.7, 0.6)
    ax_d.set_xlabel("Within-site PT HR per SD (95% CI)")
    ax_d.set_ylabel("Site (patients, deaths)")
    panel(ax_d, "d", "Survival across sites, TCGA")

    # e: within-site Spearman, MIL and ridge.
    ax_e.axvspan(meta.loc["mil rho, sites with at least 20 patients"].pi_lo,
                 meta.loc["mil rho, sites with at least 20 patients"].pi_hi, color=BAND, lw=0, zorder=0)
    sites = site_rho[site_rho.predictor.eq("mil")].site.tolist()
    ticks, tick_labels = [], []
    for i, site in enumerate(sites):
        for predictor, offset, color, marker in [("mil", 0.15, BLUE, "o"), ("ridge", -0.15, ORANGE, "s")]:
            row = site_rho[site_rho.predictor.eq(predictor) & site_rho.site.eq(site)].iloc[0]
            half = 1.96 * np.sqrt(row.var_fhp)
            interval(ax_e, -i + offset, row.spearman, np.tanh(row.z - half), np.tanh(row.z + half), color, marker, size=3.8, lw=1.0)
        ticks.append(-i)
        tick_labels.append(f"{site} ({int(row.n)})")
    k = len(sites)
    for label, analysis, offset, color in [("MIL", "mil rho, sites with at least 20 patients", 0.0, BLUE),
                                           ("ridge", "ridge rho, sites with at least 20 patients", -1.0, ORANGE)]:
        row = meta.loc[analysis]
        diamond(ax_e, -k + offset, row.estimate, row.lo_hk_trunc, row.hi_hk_trunc, color)
        ticks.append(-k + offset)
        tick_labels.append(f"Mean, {label}")
    ax_e.set_yticks(ticks, tick_labels)
    ax_e.set_xlim(0.0, 1.0)
    ax_e.grid(axis="x", alpha=0.18)
    ax_e.set_ylim(-k - 1.6, 0.6)
    ax_e.set_xlabel("Within-site Spearman, image PT with RNA PT")
    ax_e.set_ylabel("Site (patients)")
    ax_e.legend(handles=[Line2D([0], [0], marker="o", color=BLUE, lw=1.0, ms=3.8, label="MIL"),
                         Line2D([0], [0], marker="s", color=ORANGE, lw=1.0, ms=3.8, label="Ridge")],
                loc="lower right", handlelength=1.6)
    panel(ax_e, "e", "Image recovery across sites, TCGA")

    fig.savefig(FIG / "figure5_external_sites.pdf")
    fig.savefig(FIG / "figure5_external_sites.png", dpi=180)
    plt.close(fig)


SCORE = {"hif_target": "HIF targets", "vegf_ligand_hypoxia": "VEGF ligand, hypoxia", "hallmark_hypoxia": "Hallmark Hypoxia",
         "buffa_metagene": "Buffa metagene", "winter_up": "Winter metagene", "ragnum32": "Ragnum signature",
         "immotion_angio": "IMmotion150 angiogenesis"}


def figure6():
    calibration = pd.read_csv(R / "hypoxia/a_axes/calibration_pt_with_scores.csv")
    protein = pd.read_csv(R / "hypoxia/e_pseudohypoxia/protein_scores.csv").set_index("score")
    morph = pd.read_csv(R / "hypoxia/d_morphology/morphology_scores.csv").set_index("score")
    noflag = pd.read_csv(R / "hypoxia/f_flag_labels/morphology_noflag.csv").set_index("score")
    hallmark = pd.read_csv(R / "hypoxia/p_post_hoc/p2_hallmark_immune.csv")
    survival = pd.read_csv(R / "hypoxia/g_survival/survival_scores.csv")

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.2), layout="constrained")
    fig.set_constrained_layout_pads(w_pad=0.05, h_pad=0.05, wspace=0.05, hspace=0.06)
    order = ["immotion_angio", "vegf_ligand_hypoxia", "hallmark_hypoxia", "hif_target", "ragnum32", "winter_up", "buffa_metagene"]

    # a: PT with each score against expression-matched random gene sets, RNA and protein.
    ax = axes[0, 0]
    ticks, tick_labels, y = [], [], 0
    for score in ["hif_target", "hallmark_hypoxia", "immotion_angio"]:
        ax.text(-0.76, -y, SCORE[score], fontsize=7, fontweight="bold", color=INK, ha="left", va="center")
        y += 0.95
        for cohort in ["TCGA", "CPTAC", "E-MTAB-1980"]:
            row = calibration[calibration.cohort.eq(cohort) & calibration.score.eq(score)].iloc[0]
            ax.plot([row.RE_q025, row.RE_q975], [-y, -y], color=BAND, lw=4.0, solid_capstyle="butt", zorder=1)
            interval(ax, -y, row.r, row.lo, row.hi, COHORT[cohort], "o", size=3.8, lw=1.1)
            ticks.append(-y)
            tick_labels.append(cohort)
            y += 1
        row = protein.loc[score]
        ax.plot([row.random_q025, row.random_q975], [-y, -y], color=BAND, lw=4.0, solid_capstyle="butt", zorder=1)
        interval(ax, -y, row.r_pt_protein, row.lo_pt, row.hi_pt, ORANGE, "s", size=3.6, lw=1.1)
        ticks.append(-y)
        tick_labels.append("CPTAC protein")
        y += 1.05
    ax.set_yticks(ticks, tick_labels)
    ax.axvline(0, color=GRAY, lw=0.8, ls="--", zorder=1)
    ax.set_xlim(-0.78, 0.82)
    ax.set_xticks([-0.5, 0, 0.5], ["−0.5", "0", "0.5"])
    ax.set_ylim(-y + 0.6, 0.6)
    ax.grid(axis="x", alpha=0.18)
    ax.set_xlabel("Pearson r with the PT score (95% interval)")
    panel(ax, "a", "PT with each score, against random sets")

    # b: image recovery beyond PT, seven scores.
    ax = axes[0, 1]
    for i, score in enumerate(order):
        row = morph.loc[score]
        ax.plot([row.RP_median_T2, row.RP_q975_T2], [-i, -i], color=BAND, lw=4.6, solid_capstyle="butt", zorder=1)
        interval(ax, -i, row.T2, row.T2_lo, row.T2_hi, BLUE, "o", size=4.0, lw=1.2)
        ax.plot(noflag.loc[score].T2, -i - 0.3, "D", color=ORANGE, ms=3.2, mec="white", mew=0.4, zorder=5)
    ax.set_yticks([-i for i in range(len(order))], [SCORE[s] for s in order])
    ax.set_xlim(0.0, 0.62)
    ax.set_ylim(-len(order) - 1.75, 0.6)
    ax.grid(axis="x", alpha=0.18)
    ax.set_xlabel("T2, image recovery beyond PT", fontsize=8)
    ax.legend(handles=[Line2D([0], [0], marker="o", color=BLUE, lw=1.2, ms=4.0, label="All patients, site-cluster 95% interval"),
                       Line2D([0], [0], marker="D", color=ORANGE, lw=0, ms=3.2, label="Refit without 28 flagged tumors"),
                       Line2D([0], [0], color=BAND, lw=4.6, label="Matched random, median to 97.5 percentile")],
              loc="lower right", handlelength=1.6, borderaxespad=0.1)
    panel(ax, "b", "Recovery from images, TCGA")

    # c: all 50 Hallmark sets with the myeloid module given PT.
    ax = axes[1, 0]
    handles = []
    for cohort in ["TCGA", "CPTAC", "E-MTAB-1980"]:
        part = hallmark[hallmark.cohort.eq(cohort)].sort_values("rank_abs")
        ax.plot(part.rank_abs, part.partial_r_myeloid, "-", color=COHORT[cohort], lw=1.0, zorder=2)
        hyp = part[part.hallmark_set.eq("Hypoxia")].iloc[0]
        ax.plot(hyp.rank_abs, hyp.partial_r_myeloid, "o", color=COHORT[cohort], ms=6.2, mec="white", mew=0.7, zorder=4)
        handles.append(Line2D([0], [0], color=COHORT[cohort], lw=1.0, marker="o", ms=5, mec="white", mew=0.5,
                              label=f"{cohort}: Hypoxia ranks {int(hyp.rank_abs)}"))
    ax.axhline(0, color=GRAY, lw=0.8, ls="--", zorder=1)
    ax.set_xlim(0, 51)
    ax.grid(axis="y", alpha=0.18)
    ax.set_xlabel("Rank among 50 Hallmark sets (highest partial r first)")
    ax.set_ylabel("Partial r with myeloid module, given PT")
    ax.legend(handles=handles, loc="lower left", title="Large dot: Hallmark Hypoxia", title_fontsize=7, alignment="left")
    panel(ax, "c", "Hypoxia among curated sets, post hoc")

    # d: paired out-of-bag Delta C beyond PT, TCGA.
    ax = axes[1, 1]
    tcga = survival[survival.cohort.eq("TCGA")].set_index("score")
    for i, score in enumerate(order):
        row = tcga.loc[score]
        interval(ax, -i, row.dc_M2_M1, row.dc_M2_M1_lo, row.dc_M2_M1_hi, BLUE, "o", size=4.0, lw=1.2)
    ax.set_yticks([-i for i in range(len(order))], [SCORE[s] for s in order])
    ax.axvline(0, color=GRAY, lw=0.8, ls="--", zorder=1)
    ax.set_xlim(-0.035, 0.02)
    ax.set_xticks([-0.03, -0.02, -0.01, 0, 0.01, 0.02], ["−0.03", "−0.02", "−0.01", "0", "0.01", "0.02"])
    ax.set_ylim(-len(order) + 0.4, 0.6)
    ax.grid(axis="x", alpha=0.18)
    ax.set_xlabel(r"Out-of-bag $\Delta$C beyond PT (95% interval)")
    panel(ax, "d", "Added discrimination, TCGA")

    fig.savefig(FIG / "figure6_hypoxia.pdf")
    fig.savefig(FIG / "figure6_hypoxia.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    figure1()
    figure3()
    figure5()
    figure6()
    print("wrote", FIG)
