"""Figures for report 11 (hypoxia feasibility). Everything is read from results/remediation_2026-11-05/hypoxia/, except panel b of the
global factor figure, which recomputes per-patient values from the expression loader used by the analysis.
    .venv/bin/python -I research_review/figures/scripts/report_11_figures.py
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from report_10_common import *  # noqa: F403,E402

ROOT = Path(__file__).resolve().parents[3]
R = ROOT / "results" / "remediation_2026-11-05" / "hypoxia"
FIG = ROOT / "research_review" / "figures" / "report_11"
FIG.mkdir(parents=True, exist_ok=True)
SEVEN = ["hallmark_hypoxia", "hif_target", "vegf_ligand_hypoxia", "buffa_metagene", "winter_up", "ragnum32", "immotion_angio"]
NAMES = dict(hallmark_hypoxia="Hallmark Hypoxia", hif_target="HIF targets (repo)", vegf_ligand_hypoxia="VEGF ligand, hypoxia (repo)", buffa_metagene="Buffa metagene", winter_up="Winter metagene", ragnum32="Ragnum signature", immotion_angio="IMmotion150 angiogenesis", glycolysis="Glycolysis (repo)", angiogenesis="Angiogenesis (repo)", hypoxia_glycolysis="Hypoxia-glycolysis (repo)", endothelial_angio="Endothelial (repo)")
COLORS = {"TCGA": BLUE, "CPTAC": ORANGE, "E-MTAB-1980": AQUA}
MARKERS = {"TCGA": "o", "CPTAC": "s", "E-MTAB-1980": "^"}


def save(fig, name):
    fig.savefig(FIG / f"{name}.pdf")
    plt.close(fig)


def fig_rule():
    verdict = json.loads((R / "verdict.json").read_text())
    gate = pd.read_csv(R / "a_axes" / "gate_scores.csv")
    g = gate[(gate.score == "hallmark_hypoxia") & (gate.set == "all tumors")].set_index("cohort")
    fig, ax = plt.subplots(figsize=(7.3, 2.75))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 40)
    ax.axis("off")

    def box(x, y, w, h, title, body, edge=RULE, fill="#F7F8F9"):
        ax.add_patch(plt.Rectangle((x, y), w, h, facecolor=fill, edgecolor=edge, lw=0.8))
        ax.text(x + 1, y + h - 1.4, title, fontsize=7.4, fontweight="bold", va="top", color=INK)
        ax.text(x + 1, y + h - 5.0, body, fontsize=6.1, va="top", color=INK, linespacing=1.3)

    box(0.5, 11, 34.5, 28, "Part A. Separability gate: passes", f"Hallmark Hypoxia, TCGA then CPTAC\nR\u00b2 on PT {g.loc['TCGA','A1_r2_on_pt']:.3f}, {g.loc['CPTAC','A1_r2_on_pt']:.3f}  (at most 0.70)\nSD ratio in PT deciles {g.loc['TCGA','A2_decile_sd_ratio']:.3f}, {g.loc['CPTAC','A2_decile_sd_ratio']:.3f}  (at least 0.50)\nResidual reliability {g.loc['TCGA','A3_residual_reliability']:.3f}, {g.loc['CPTAC','A3_residual_reliability']:.3f}  (at least 0.70)\nReliability above random in both\nR\u00b2 on composition {g.loc['TCGA','A5_r2_residual_on_composition']:.3f}, {g.loc['CPTAC','A5_r2_residual_on_composition']:.3f}  (at most 0.70)")
    box(39, 21, 33.5, 18, "Part C. Immune limb: SUPPORTED", "Myeloid module SUPPORTED, immune module\nINDETERMINATE. Label unchanged without\nflagged tumors. Leukocyte fraction does\nnot follow the myeloid module.")
    box(39, 1, 33.5, 18, "Part D. Morphology limb: SUPPORTED", "T2 above matched random scores, permutation\nand coherent controls. EXCLUDED without\nflagged tumors. Excess over random scores\nhas an interval that includes 0.")
    box(76, 21, 23.5, 18, "Verdict from the rule", f"{verdict['verdict']}\nBoth limbs decided in both\ntumor sets. Expression only;\nimages within TCGA.", edge=BLUE)
    box(76, 1, 23.5, 18, "Fixed before any result", "Low tissue oxygen:\nNOT_CURRENTLY_TESTABLE\nNo oxygen or tracer\nmeasurement in any cohort.", edge=ORANGE)
    for (x0, y0, x1, y1) in ((35, 27, 39, 30), (35, 22, 39, 10), (72.5, 30, 76, 30), (72.5, 10, 76, 26)):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.8))
    ax.text(0.5, 8, "Schematic of the written rule,\nfilled with its outputs.", fontsize=6.4, color=MUTED, va="top")
    save(fig, "fig_rule")


def fig_calibration():
    t = pd.read_csv(R / "a_axes" / "calibration_pt_with_scores.csv")
    gate = pd.read_csv(R / "a_axes" / "gate_scores.csv")
    order = SEVEN + ["glycolysis", "hypoxia_glycolysis", "angiogenesis", "endothelial_angio"]
    fig, axes = plt.subplots(1, 3, figsize=(7.3, 3.0), sharex=True, gridspec_kw=dict(wspace=0.08))
    for ax, cohort, letter in zip(axes, COLORS, "abc"):
        part = t[t.cohort == cohort].set_index("score")
        flag = gate[(gate.cohort == cohort) & (gate.set == "flagged excluded")].set_index("score")
        for k, name in enumerate(order):
            y = -k
            row = part.loc[name]
            ax.fill_betweenx([y - 0.42, y + 0.42], row.RE_q025, row.RE_q975, color=BAND, lw=0, zorder=1)
            interval(ax, y, row.r, row.lo, row.hi, COLORS[cohort], marker=MARKERS[cohort], lw=1.4, size=14)
            if name in flag.index:
                ax.scatter([flag.loc[name, "r_pt"]], [y], marker="D", s=11, facecolors="white", edgecolors=INK, linewidths=0.6, zorder=6)
        ax.axvline(0, color=MUTED, lw=0.7, zorder=1)
        ax.set_ylim(-len(order) + 0.4, 0.6)
        ax.set_xlim(-0.75, 0.95)
        ax.set_xlabel(f"Pearson r with PT, n = {int(part.n.iloc[0])}")
        ax.grid(axis="x", zorder=0)
        panel(ax, letter, cohort)
    axes[0].set_yticks([-k for k in range(len(order))], [NAMES[a] for a in order], fontsize=6.6)
    for ax in axes[1:]:
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
    handles = [plt.Rectangle((0, 0), 1, 1, color=BAND, label="Central 95% of random sets, size and expression matched"), plt.Line2D([], [], color=MUTED, marker="o", ms=3.5, lw=1.2, label="r and 95% bootstrap interval"), plt.Line2D([], [], color="none", marker="D", ms=3.2, markerfacecolor="white", markeredgecolor=INK, label="r without flagged tumors")]
    fig.legend(handles=handles, loc="lower center", ncol=3, bbox_to_anchor=(0.55, -0.11))
    save(fig, "fig_calibration")


def fig_global():
    import s3_common as C  # noqa: E402
    import modules as mod  # noqa: E402
    sets, _ = C.gene_sets()
    all_declared = sorted({g for v in sets.values() for g in v})
    tcga = C.load_tcga()
    tpm = np.power(2.0, tcga.expr.astype(np.float64)) - 1
    top = tpm.mean(0).sort_values(ascending=False).index[:100]
    share = (tpm[top].sum(1) / tpm.sum(1)).to_numpy()
    G = C.zscore(tcga.expr[C.pool_genes(tcga, all_declared)].to_numpy(np.float32)).mean(1).astype(float)
    summary = json.loads((R / "p_post_hoc" / "p1_global_factor.json").read_text())
    corr = pd.read_csv(R / "p_post_hoc" / "p1_global_factor_correlates.csv")
    calib = pd.read_csv(R / "a_axes" / "calibration_pt_with_scores.csv")
    pub = pd.read_csv(R / "p_post_hoc" / "p7_published_scores.csv")
    fig, axes = plt.subplots(1, 3, figsize=(7.3, 2.45), gridspec_kw=dict(wspace=0.38, width_ratios=[1, 1.05, 0.9]))
    ax = axes[0]
    labels = ["TCGA", "CPTAC", "E-MTAB-1980"]
    original = [calib[(calib.cohort == c) & (calib.score == "hallmark_hypoxia")].coherence_RE_median.iloc[0] for c in labels]
    for k, c in enumerate(labels):
        ax.bar(k, original[k], width=0.62, color=COLORS[c], zorder=3)
        ax.text(k, original[k] + 0.006, f"{original[k]:.3f}", ha="center", fontsize=6.6)
    ax.set_xticks(range(3), labels, fontsize=6.8)
    ax.set_ylabel("Mean pairwise r among random genes")
    ax.set_ylim(0, 0.34)
    ax.grid(axis="y", zorder=0)
    panel(ax, "a", "Coherence of random genes")
    ax = axes[1]
    ax.scatter(share, G, s=6, color=BLUE, alpha=0.65, lw=0, zorder=3)
    ax.set_xlabel("Share of TPM in the 100 most abundant genes")
    ax.set_ylabel("Global expression covariate G")
    ax.grid(zorder=0)
    rho = corr[(corr.cohort == "TCGA") & (corr.measure == "share of TPM in the top 100 genes")].spearman_with_G.iloc[0]
    ax.text(0.97, 0.94, f"Spearman {rho:.3f}\nn = {len(G)}", transform=ax.transAxes, ha="right", va="top", fontsize=6.8)
    panel(ax, "b", "TCGA: G and TPM composition")
    ax = axes[2]
    for k, row in pub.iterrows():
        name = dict(BUFFA="Buffa", WINTER="Winter", RAGNUM="Ragnum")[row.published]
        ax.plot([0, 1], [row.spearman_raw, row.spearman_given_G], color=BLUE, lw=1.1, marker="o", ms=3.5, zorder=3)
        nudge = dict(Buffa=0.0, Winter=0.024, Ragnum=-0.024)[name]
        ax.text(1.05, row.spearman_given_G + nudge, f"{name} {row.spearman_given_G:.3f}", fontsize=6.4, va="center")
        ax.text(-0.05, row.spearman_raw, f"{row.spearman_raw:.3f}", fontsize=6.4, va="center", ha="right")
    ax.set_xticks([0, 1], ["gene-list\nscore", "G removed"], fontsize=6.6)
    ax.set_xlim(-0.45, 1.75)
    ax.set_ylim(0, 0.95)
    ax.set_ylabel("Spearman with published score")
    ax.grid(axis="y", zorder=0)
    panel(ax, "c", "Agreement with cBioPortal")
    save(fig, "fig_global")


def fig_immune():
    t = pd.read_csv(R / "c_immune" / "immune_partial.csv")
    im = pd.read_csv(R / "p_post_hoc" / "p2_hallmark_immune.csv")
    fig, axes = plt.subplots(1, 3, figsize=(7.3, 3.2), gridspec_kw=dict(wspace=0.55, width_ratios=[1.0, 1.0, 0.95]))
    ax = axes[0]
    outcomes = ["myeloid_inflammation", "immotion_myeloid", "immune", "t_effector", "javelin26", "stromal", "leukocyte_fraction", "cibersort_macrophages", "cibersort_m2", "cibersort_cd8", "cibersort_treg", "cibersort_neutrophils"]
    onames = dict(myeloid_inflammation="Myeloid module", immotion_myeloid="IMmotion myeloid", immune="Immune module", t_effector="T effector", javelin26="JAVELIN 26", stromal="Stromal module", leukocyte_fraction="Leukocyte fraction", cibersort_macrophages="CIBERSORT macrophages", cibersort_m2="CIBERSORT M2", cibersort_cd8="CIBERSORT CD8", cibersort_treg="CIBERSORT Treg", cibersort_neutrophils="CIBERSORT neutrophils")
    part = t[(t.cohort == "TCGA") & (t.score == "hallmark_hypoxia")].set_index("outcome")
    for k, name in enumerate(outcomes):
        row = part.loc[name]
        ax.fill_betweenx([-k - 0.42, -k + 0.42], row.RP_q025, row.RP_q975, color=BAND, lw=0, zorder=1)
        interval(ax, -k, row.partial_r, row.lo, row.hi, BLUE, lw=1.4, size=14)
    ax.axvline(0, color=MUTED, lw=0.7)
    ax.set_yticks([-k for k in range(len(outcomes))], [onames[o] for o in outcomes], fontsize=6.3)
    ax.set_ylim(-len(outcomes) + 0.4, 0.6)
    ax.set_xlabel("Partial r, Hallmark, TCGA")
    ax.grid(axis="x", zorder=0)
    panel(ax, "a", "Immune outcomes")
    ax = axes[1]
    gap = 0.26
    for j, cohort in enumerate(COLORS):
        part = t[(t.cohort == cohort) & (t.outcome == "myeloid_inflammation")].set_index("score")
        for k, name in enumerate(SEVEN):
            row = part.loc[name]
            y = -k + gap * (1 - j)
            ax.fill_betweenx([y - 0.11, y + 0.11], row.RP_q025, row.RP_q975, color=BAND, lw=0, zorder=1)
            interval(ax, y, row.partial_r, row.lo, row.hi, COLORS[cohort], marker=MARKERS[cohort], lw=1.0, size=9)
    ax.axvline(0, color=MUTED, lw=0.7)
    ax.set_yticks([-k for k in range(7)], [NAMES[n].replace(" (repo)", "") for n in SEVEN], fontsize=6.3)
    ax.set_ylim(-6.6, 0.6)
    ax.set_xlabel("Partial r with myeloid module")
    ax.grid(axis="x", zorder=0)
    handles = [plt.Line2D([], [], color=COLORS[c], marker=MARKERS[c], ms=3.5, lw=1, label=c) for c in COLORS] + [plt.Rectangle((0, 0), 1, 1, color=BAND, label="Matched random, central 95%")]
    panel(ax, "b", "Seven scores, three cohorts")
    fig.legend(handles=handles, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.1))
    ax = axes[2]
    for j, cohort in enumerate(("TCGA", "CPTAC")):
        part = im[im.cohort == cohort].sort_values("partial_r_myeloid", ascending=False).reset_index(drop=True)
        x = np.full(len(part), j) + np.linspace(-0.16, 0.16, len(part))
        ax.scatter(x, part.partial_r_myeloid, s=7, color=BAND, edgecolors=MUTED, linewidths=0.3, zorder=2)
        hyp = part[part.hallmark_set == "Hypoxia"]
        ax.scatter([x[hyp.index[0]]], hyp.partial_r_myeloid, s=24, color=COLORS[cohort], marker=MARKERS[cohort], edgecolors="white", linewidths=0.4, zorder=4)
        ax.text(j + 0.2, hyp.partial_r_myeloid.iloc[0], f"Hypoxia\nrank {int(hyp.rank_abs.iloc[0])} of 50", fontsize=6.0, va="center")
        top = part.iloc[0]
        ax.text(j - 0.16, top.partial_r_myeloid + 0.03, "TNF-alpha, NF-kB", fontsize=5.6, ha="left")
    ax.set_xticks([0, 1], ["TCGA", "CPTAC"], fontsize=6.8)
    ax.set_xlim(-0.35, 1.75)
    ax.set_ylim(-0.03, 0.9)
    ax.set_ylabel("Partial r with myeloid module")
    ax.grid(axis="y", zorder=0)
    panel(ax, "c", "50 Hallmark sets, post hoc")
    save(fig, "fig_immune")


def fig_morphology():
    t = pd.read_csv(R / "d_morphology" / "morphology_scores.csv").set_index("score")
    flag = pd.read_csv(R / "f_flag_labels" / "morphology_noflag.csv").set_index("score")
    decision = json.loads((R / "d_morphology" / "morphology_decision.json").read_text())
    rp = np.load(R / "d_morphology" / "rp_hallmark_hypoxia.npz")["T2"]
    rpc = np.load(R / "d_morphology" / "rpc_hallmark_hypoxia.npz")["T2"]
    perm = np.load(R / "d_morphology" / "perm_hallmark_hypoxia.npz")["T2"]
    im = pd.read_csv(R / "p_post_hoc" / "p2_hallmark_images.csv").sort_values("T2", ascending=False).reset_index(drop=True)
    fig, axes = plt.subplots(1, 3, figsize=(7.3, 2.95), gridspec_kw=dict(wspace=0.82, width_ratios=[1.0, 0.9, 0.8]))
    ax = axes[0]
    bins = np.linspace(-0.2, 0.42, 63)
    ax.hist(perm, bins=bins, color=GRID, density=True, zorder=2)
    ax.hist(rp, bins=bins, color=MUTED, alpha=0.85, density=True, zorder=3)
    ax.hist(rpc, bins=bins, histtype="step", color=INK, lw=0.7, density=True, zorder=4)
    obs = t.loc["hallmark_hypoxia", "T2"]
    ax.axvline(obs, color=BLUE, lw=1.3, zorder=5)
    ax.set_xlabel("T2, partial Spearman")
    ax.set_ylabel("Density")
    ax.set_xlim(-0.2, 0.5)
    ax.set_ylim(0, 40)
    ax.text(obs + 0.012, 37.5, f"Hallmark\n{obs:.3f}", color=INK, fontsize=6.4, va="top")
    ax.text(-0.19, 13.5, "Permutation within\nsite and PT block", color=INK, fontsize=6.0, va="bottom")
    ax.text(-0.19, 33, "Matched random scores:\nR-P filled, R-PC outline", color=INK, fontsize=6.0, va="center")
    panel(ax, "a", "Controls, n = 510")
    ax = axes[1]
    for k, name in enumerate(SEVEN):
        row = t.loc[name]
        y = -k
        lo_band = row.RP_median_T2 - (row.RP_q975_T2 - row.RP_median_T2)
        ax.fill_betweenx([y - 0.34, y + 0.34], lo_band, row.RP_q975_T2, color=BAND, lw=0, zorder=1)
        interval(ax, y + 0.12, row.T2, row.T2_lo, row.T2_hi, BLUE, lw=1.2, size=13)
        ax.scatter([flag.loc[name, "T2"]], [y - 0.16], marker="D", s=11, facecolors="white", edgecolors=INK, linewidths=0.6, zorder=6)
        ax.fill_betweenx([y - 0.34, y - 0.02], flag.loc[name, "RP_median_T2"] - (flag.loc[name, "RP_q975_T2"] - flag.loc[name, "RP_median_T2"]), flag.loc[name, "RP_q975_T2"], color=GRID, lw=0, zorder=1)
    ax.axvline(0, color=MUTED, lw=0.7)
    ax.set_yticks([-k for k in range(7)], [NAMES[n].replace(" (repo)", "") for n in SEVEN], fontsize=6.3)
    ax.set_ylim(-6.6, 0.6)
    ax.set_xlim(0, 0.62)
    ax.set_xlabel("T2 and site-cluster interval")
    ax.grid(axis="x", zorder=0)
    panel(ax, "b", "Seven scores")
    ax = axes[2]
    y = np.arange(len(im))
    ax.scatter(im.T2, -y, s=6, color=BAND, edgecolors=MUTED, linewidths=0.3, zorder=2)
    hyp = im[im.hallmark_set == "Hypoxia"]
    ax.scatter(hyp.T2, -hyp.index, s=24, color=BLUE, edgecolors="white", linewidths=0.4, zorder=4)
    ax.text(hyp.T2.iloc[0] + 0.02, -hyp.index[0], f"Hypoxia, rank {int(hyp.rank_T2.iloc[0])}", fontsize=6.2, va="center")
    ax.text(im.T2.iloc[0] + 0.02, 0, im.hallmark_set.iloc[0], fontsize=6.0, va="center")
    ax.set_xlim(0, 0.62)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("T2")
    ax.grid(axis="x", zorder=0)
    panel(ax, "c", "50 Hallmark sets, post hoc")
    handles = [plt.Line2D([], [], color=BLUE, marker="o", ms=3.5, lw=1.2, label="All 510 patients"), plt.Rectangle((0, 0), 1, 1, color=BAND, label="R-P up to the 97.5th percentile"), plt.Line2D([], [], color="none", marker="D", ms=3.2, markerfacecolor="white", markeredgecolor=INK, label="Refit without flagged tumors, n = 482"), plt.Rectangle((0, 0), 1, 1, color=GRID, label="R-P without flagged tumors")]
    fig.legend(handles=handles, loc="lower center", ncol=4, bbox_to_anchor=(0.55, -0.1))
    save(fig, "fig_morphology")


def fig_source():
    s = pd.read_csv(R / "p_post_hoc" / "p3_p4_splits.csv")
    g = pd.read_csv(R / "e_pseudohypoxia" / "genetic_terms.csv")
    one = pd.read_csv(R / "p_post_hoc" / "p6_single_genes.csv")
    fig, axes = plt.subplots(1, 3, figsize=(7.3, 2.7), gridspec_kw=dict(wspace=1.02, width_ratios=[1.0, 0.95, 0.72]))
    ax = axes[0]
    rows = s[s.split.isin(["stress overlap", "cell source, hallmark_hypoxia"])].reset_index(drop=True)
    names = ["Shared with TNF-alpha NF-kB", "Remainder", "Tumor-dominant", "Not tumor-dominant"]
    y = 0
    ticks, labels = [], []
    for k, row in rows.iterrows():
        for column, q, med, color, marker, off in (("TCGA_partial_r", "TCGA_RP_q975", "TCGA_RP_median", BLUE, "o", 0.25), ("CPTAC_partial_r", "CPTAC_RP_q975", "CPTAC_RP_median", ORANGE, "s", 0.0), ("T2", "RP_q975_T2", "RP_median_T2", INK, "D", -0.25)):
            ax.fill_betweenx([y + off - 0.1, y + off + 0.1], row[med] - (row[q] - row[med]), row[q], color=BAND, lw=0, zorder=1)
            ax.scatter([row[column]], [y + off], s=13, color=color, marker=marker, zorder=4, edgecolors="white", linewidths=0.3)
        ticks.append(y)
        labels.append(f"{names[k]}\n({int(row.genes)} genes)")
        y -= 1
    ax.set_yticks(ticks, labels, fontsize=6.1)
    ax.set_xlim(0.1, 0.8)
    ax.set_ylim(y + 0.5, 0.6)
    ax.set_xlabel("Partial r with myeloid, or T2")
    ax.grid(axis="x", zorder=0)
    handles = [plt.Line2D([], [], color="none", marker="o", markerfacecolor=BLUE, markeredgecolor="white", ms=4, label="TCGA myeloid"), plt.Line2D([], [], color="none", marker="s", markerfacecolor=ORANGE, markeredgecolor="white", ms=4, label="CPTAC myeloid"), plt.Line2D([], [], color="none", marker="D", markerfacecolor=INK, markeredgecolor="white", ms=4, label="TCGA T2")]
    handles.append(plt.Rectangle((0, 0), 1, 1, color=BAND, label="Matched random, central 95%"))
    fig.legend(handles=handles, loc="lower center", ncol=4, bbox_to_anchor=(0.4, -0.1))
    panel(ax, "a", "Hallmark split, post hoc")
    ax = axes[1]
    part = g[(g.cohort == "TCGA") & (g.set == "all tumors") & (g.score == "hallmark_hypoxia")]
    part2 = g[(g.cohort == "CPTAC") & (g.set == "all tumors") & (g.score == "hallmark_hypoxia")]
    y = 0
    ticks, labels = [], []
    for table, color, marker, tag in ((part, BLUE, "o", "TCGA"), (part2, ORANGE, "s", "CPTAC")):
        for _, row in table.iterrows():
            interval(ax, y, row.beta_sd, row.lo, row.hi, color, marker=marker, lw=1.1, size=11)
            ticks.append(y)
            labels.append(f"{tag} {row.term.replace('_mut', ' mutation').replace('_loss', ' loss').replace('arm ', '').replace('arm_', '').replace('3p loss', '3p loss')} ({int(row.carriers)}/{int(row.n)})")
            y -= 1
        y -= 0.5
    ax.axvline(0, color=MUTED, lw=0.7)
    ax.set_yticks(ticks, labels, fontsize=5.8)
    ax.set_xlabel("Hallmark, SD per alteration")
    ax.set_xlim(-1.9, 2.0)
    ax.grid(axis="x", zorder=0)
    panel(ax, "b", "Genetic terms")
    ax = axes[2]
    for j, gene in enumerate(("EPAS1", "HIF1A")):
        for k, cohort in enumerate(COLORS):
            row = one[(one.gene == gene) & (one.cohort == cohort)].iloc[0]
            y = -(j * 3.6 + k)
            ax.fill_betweenx([y - 0.36, y + 0.36], row.random_q025, row.random_q975, color=BAND, lw=0, zorder=1)
            ax.scatter([row.r_with_pt], [y], s=16, color=COLORS[cohort], marker=MARKERS[cohort], zorder=4, edgecolors="white", linewidths=0.3)
    ax.axvline(0, color=MUTED, lw=0.7)
    ax.set_yticks([-1, -4.6], ["EPAS1 mRNA", "HIF1A mRNA"], fontsize=6.4)
    ax.set_xlabel("r with PT")
    ax.grid(axis="x", zorder=0)
    panel(ax, "c", "Single genes, post hoc")
    save(fig, "fig_source")


def fig_protein_survival():
    p = pd.read_csv(R / "e_pseudohypoxia" / "protein_scores.csv").set_index("score")
    calib = pd.read_csv(R / "a_axes" / "calibration_pt_with_scores.csv")
    s = pd.read_csv(R / "g_survival" / "survival_scores.csv")
    fig, axes = plt.subplots(1, 3, figsize=(7.3, 2.75), gridspec_kw=dict(wspace=0.5, width_ratios=[1, 1, 1.08]))
    labels = [NAMES[n].replace(" (repo)", "") for n in SEVEN]
    ax = axes[0]
    rna = calib[calib.cohort == "CPTAC"].set_index("score")
    for k, name in enumerate(SEVEN):
        row = p.loc[name]
        ax.fill_betweenx([-k - 0.4, -k + 0.4], row.random_q025, row.random_q975, color=BAND, lw=0, zorder=1)
        interval(ax, -k + 0.13, row.r_pt_protein, row.lo_pt, row.hi_pt, ORANGE, marker="s", lw=1.2, size=12)
        ax.scatter([rna.loc[name, "r"]], [-k - 0.15], marker="D", s=12, facecolors="white", edgecolors=INK, linewidths=0.6, zorder=5)
    ax.axvline(0, color=MUTED, lw=0.7)
    ax.set_yticks([-k for k in range(7)], labels, fontsize=6.3)
    ax.set_ylim(-6.6, 0.6)
    ax.set_xlabel("r with PT, CPTAC, n = 110")
    ax.grid(axis="x", zorder=0)
    panel(ax, "a", "Protein against RNA")
    legend_items = [plt.Line2D([], [], color=ORANGE, marker="s", ms=3.3, lw=1.1, label="Protein r, CPTAC"), plt.Line2D([], [], color="none", marker="D", ms=3.2, markerfacecolor="white", markeredgecolor=INK, label="RNA r, CPTAC"), plt.Rectangle((0, 0), 1, 1, color=BAND, label="Random sets, central 95%")]
    ax = axes[1]
    gap = 0.26
    for j, cohort in enumerate(COLORS):
        part = s[s.cohort == cohort].set_index("score")
        for k, name in enumerate(SEVEN):
            row = part.loc[name]
            y = -k + gap * (1 - j)
            ax.fill_betweenx([y - 0.11, y + 0.11], row.RP_q025_hr, row.RP_q975_hr, color=BAND, lw=0, zorder=1)
            interval(ax, y, row.score_m2_hr, row.score_m2_lo, row.score_m2_hi, COLORS[cohort], marker=MARKERS[cohort], lw=1.0, size=9)
    ax.axvline(1, color=MUTED, lw=0.7)
    ax.set_xscale("log")
    ax.set_xticks([0.5, 1, 2, 4], ["0.5", "1", "2", "4"])
    ax.minorticks_off()
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-6.6, 0.6)
    ax.set_xlabel("HR per SD, given PT")
    ax.grid(axis="x", zorder=0)
    legend_items += [plt.Line2D([], [], color=COLORS[c], marker=MARKERS[c], ms=3.2, lw=1, label=f"HR, {c}") for c in COLORS]
    panel(ax, "b", "Survival, stage stratified")
    ax = axes[2]
    part = s[s.cohort == "TCGA"].set_index("score")
    for k, name in enumerate(SEVEN):
        row = part.loc[name]
        interval(ax, -k + 0.14, row.dc_M2_M1, row.dc_M2_M1_lo, row.dc_M2_M1_hi, BLUE, lw=1.2, size=12)
        interval(ax, -k - 0.14, row.dc_M3_M2, row.dc_M3_M2_lo, row.dc_M3_M2_hi, MUTED, marker="v", lw=1.0, size=11)
    ax.axvline(0, color=MUTED, lw=0.7)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-6.6, 0.6)
    ax.set_xlabel("Delta C, TCGA")
    ax.grid(axis="x", zorder=0)
    legend_items += [plt.Line2D([], [], color=BLUE, marker="o", ms=3.2, lw=1, label="Delta C, score beyond PT"), plt.Line2D([], [], color=MUTED, marker="v", ms=3.2, lw=1, label="Delta C, interaction beyond score")]
    fig.legend(handles=legend_items, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.16))
    panel(ax, "c", "Nested discrimination")
    save(fig, "fig_protein_survival")


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "ccrcc_analysis" / "remediation"))
    fig_rule()
    fig_calibration()
    fig_global()
    fig_immune()
    fig_morphology()
    fig_source()
    fig_protein_survival()
    print("done")
