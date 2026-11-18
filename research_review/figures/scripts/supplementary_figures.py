"""Supplementary Figures S1 to S8, drawn from saved output tables. No statistic is fitted here.
    OMP_NUM_THREADS=1 .venv/bin/python -I research_review/figures/scripts/supplementary_figures.py [S1 S2 ...]

Palette: the first three categorical slots of the reference palette, validated all-pairs (light surface) with
validate_palette.js; grey is reserved for random-set reference distributions. Identity is never colour alone: rows,
markers and direct labels carry it as well.
"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
RES = ROOT / "results" / "remediation_2026-11-05"
ART = ROOT / "ccrcc_analysis" / "artifacts"
OUT = ROOT / "research_review" / "figures" / "supplementary"
OUT.mkdir(parents=True, exist_ok=True)

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, RULE, GRID, BAND, REF = "#1F2933", "#52606D", "#CBD2D9", "#E4E7EB", "#D5DAE0", "#9AA5B1"
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"], "font.size": 7.5,
    "axes.titlesize": 8, "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.labelsize": 7.5,
    "axes.edgecolor": RULE, "axes.linewidth": 0.6, "axes.labelcolor": INK, "text.color": INK, "xtick.color": MUTED,
    "ytick.color": INK, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5, "ytick.major.size": 0,
    "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "figure.dpi": 150, "savefig.bbox": "tight",
    "lines.linewidth": 1.0, "grid.color": GRID, "grid.linewidth": 0.5, "legend.frameon": False, "legend.fontsize": 6.8,
})
SEVEN = ["hallmark_hypoxia", "hif_target", "vegf_ligand_hypoxia", "buffa_metagene", "winter_up", "ragnum32", "immotion_angio"]
NAMES = dict(hallmark_hypoxia="Hallmark Hypoxia", hif_target="HIF targets", vegf_ligand_hypoxia="VEGF ligand, hypoxia", buffa_metagene="Buffa metagene",
             winter_up="Winter up", ragnum32="Ragnum 32", immotion_angio="IMmotion150 angiogenesis")


def panel(ax, letter, title=""):
    ax.set_title(f"{letter}  {title}" if title else letter)


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf")
    plt.close(fig)


def interval(ax, y, x, lo, hi, color, marker="o", size=15, lw=1.0, zorder=3, label=None, face=None):
    ax.plot([lo, hi], [y, y], color=color, lw=lw, solid_capstyle="round", zorder=zorder)
    ax.scatter([x], [y], color=color if face is None else face, marker=marker, s=size, zorder=zorder + 1, edgecolors=color if face is not None else "white",
               linewidths=0.6 if face is not None else 0.4, label=label)


# ---------------------------------------------------------------------------- S1
PT_GENES = ["LRP2", "CDHR5", "SLC22A5", "GATM", "GLYAT", "MIOX", "CUBN", "SLC34A1", "ALDOB", "PCK1"]


def load_cache(name):
    data = np.load(RES / "_cache" / name, allow_pickle=False)
    return data["X"], data["samples"], data["genes"]


def groups_tcga():
    X, samples, genes = load_cache("tcga_log2tpm.npz")
    first = {}
    for i, g in enumerate(genes):
        first.setdefault(str(g), i)
    want = PT_GENES + ["SLC12A3", "CA9"]
    frame = pd.DataFrame(X[:, [first[g] for g in want]], index=samples.astype(str), columns=want, dtype=np.float64)
    del X
    meta = pd.read_csv(ART / "samples.csv").set_index("barcode")
    tumor = frame.loc[[b for b in frame.index if meta.loc[b, "sample_type"] == "tumor"]].copy()
    tumor["patient"] = ["-".join(b.split("-")[:3]) for b in tumor.index]
    tumor = tumor.drop_duplicates("patient").set_index("patient")
    normal = frame.loc[[b for b in frame.index if meta.loc[b, "sample_type"] == "normal"]]
    mean, sd = tumor[PT_GENES].mean(), tumor[PT_GENES].std(ddof=0)
    t = ((tumor[PT_GENES] - mean) / sd).mean(axis=1)
    n = ((normal[PT_GENES] - mean) / sd).mean(axis=1)
    cortical = ((2 ** normal["SLC12A3"] - 1) >= 100) & ((2 ** normal["CA9"] - 1) < 20)
    saved = pd.read_csv(RES / "d02a_nephron_index" / "tumor_table_TCGA.csv").set_index("patient")["pt"]
    assert np.corrcoef(t.reindex(saved.index), saved)[0, 1] > 0.999
    return t, n, cortical


def groups_cptac():
    X, samples, genes = load_cache("cptac_rna.npz")
    totals = np.nansum(X.astype(np.float64), axis=1)
    first = {}
    for i, g in enumerate(genes):
        first.setdefault(str(g), i)
    want = PT_GENES + ["SLC12A3", "CA9"]
    tpm = pd.DataFrame(X[:, [first[g] for g in want]], index=samples.astype(str), columns=want, dtype=np.float64).div(totals, axis=0) * 1e6
    del X
    log2 = np.log2(tpm + 1)
    is_normal = log2.index.str.endswith(".N")
    tumor, normal = log2.loc[~is_normal], log2.loc[is_normal]
    mean, sd = tumor[PT_GENES].mean(), tumor[PT_GENES].std(ddof=0)
    t = ((tumor[PT_GENES] - mean) / sd).mean(axis=1)
    n = ((normal[PT_GENES] - mean) / sd).mean(axis=1)
    cortical = (tpm.loc[is_normal, "SLC12A3"] >= 100) & (tpm.loc[is_normal, "CA9"] < 20)
    saved = pd.read_csv(RES / "d02a_nephron_index" / "tumor_table_CPTAC.csv", index_col=0)["pt"]
    assert np.corrcoef(t.reindex(saved.index), saved)[0, 1] > 0.999
    return t, n, cortical


def fig_s1():
    rng = np.random.default_rng(20261105)
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.15), gridspec_kw=dict(wspace=0.62))
    counts = {}
    for ax, (name, loader), letter in zip(axes, (("TCGA-KIRC", groups_tcga), ("CPTAC ccRCC", groups_cptac)), "ab"):
        t, n, cortical = loader()
        counts[name] = dict(tumors=len(t), normals=len(n), cortical=int(cortical.sum()), normal_median=float(n.median()))
        rows = [(t.to_numpy(), f"Tumors (n={len(t)})", BLUE), (n[cortical].to_numpy(), f"Adjacent normals meeting\nthe cortical rule (n={int(cortical.sum())})", ORANGE),
                (n[~cortical].to_numpy(), f"Other adjacent normals\n(n={int((~cortical).sum())})", AQUA)]
        for k, (values, _, color) in enumerate(rows):
            y = 2 - k
            ax.scatter(values, y + rng.uniform(-0.2, 0.2, len(values)), s=5, color=color, alpha=0.55, linewidths=0, zorder=2)
            ax.plot([np.median(values)] * 2, [y - 0.33, y + 0.33], color=INK, lw=1.3, zorder=3)
        ax.set_yticks([2, 1, 0], [r[1] for r in rows], fontsize=6.8)
        ax.set_ylim(-0.55, 2.55)
        ax.set_xlabel("PT score (tumor-standardized units)")
        ax.axvline(0, color=RULE, lw=0.6, zorder=1)
        ax.grid(axis="x", zorder=0)
        panel(ax, letter, name)
    print("S1", counts)
    save(fig, "figS1_pt_tumor_normal")


# ---------------------------------------------------------------------------- S2
def fig_s2():
    table = pd.read_csv(RES / "d02c_scrna_pt" / "patient_pt_score.csv")
    malignant = table[table.group == "malignant"].sort_values("score")
    benign = table[table.group != "malignant"].sort_values("score")
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.3), gridspec_kw=dict(width_ratios=[1.45, 1], wspace=0.42))
    ax = axes[0]
    for k, (_, row) in enumerate(malignant.iterrows()):
        interval(ax, k, row.score, row.ci_lo, row.ci_hi, BLUE)
    ax.set_yticks(range(len(malignant)), [f"{r.unit} ({r.cells} cells)" for r in malignant.itertuples()], fontsize=6.8)
    ax.axvline(0, color=RULE, lw=0.6, zorder=1)
    ax.set_xlabel("PT score of malignant cells (malignant-cell z-score units)")
    ax.grid(axis="x", zorder=0)
    ax.set_ylim(-0.6, len(malignant) - 0.4)
    panel(ax, "a", "Malignant cells, 7 patients")
    ax = axes[1]
    for k, (_, row) in enumerate(benign.iterrows()):
        interval(ax, k, row.score, row.ci_lo, row.ci_hi, ORANGE, marker="s")
    ax.set_yticks(range(len(benign)), [f"{r.unit} ({r.cells} cells)" for r in benign.itertuples()], fontsize=6.8)
    ax.set_xlabel("Same score, benign PT-A cells")
    ax.grid(axis="x", zorder=0)
    ax.set_ylim(-0.6, len(benign) - 0.4)
    panel(ax, "b", "Benign PT-A cells, 3 donors")
    save(fig, "figS2_malignant_pt_by_patient")


# ---------------------------------------------------------------------------- S3
def fig_s3():
    s5c = ROOT / "results" / "remediation_2026-11-06" / "s5_population_controls" / "s5c_comparator"
    tcga = pd.read_csv(RES / "d14_pt_definitions" / "random_gene_set_hr_rho.csv").hr.to_numpy()
    tcga_sum = json.loads((RES / "d14_pt_definitions" / "random_set_summary.json").read_text())
    defs = pd.read_csv(RES / "d14_pt_definitions" / "pt_definitions.csv")
    distal_tcga = defs[defs.definition.str.contains("distal")].tcga_hr.iloc[0]
    pct = pd.read_csv(s5c / "random_10_gene_percentiles.csv")
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.5), gridspec_kw=dict(wspace=0.2, hspace=0.42))

    def draw(ax, values, lo, hi, marks, letter, title):
        bins = np.exp(np.linspace(np.log(0.36), np.log(2.7), 70))
        ax.axvspan(lo, hi, color=BAND, alpha=0.45, lw=0, zorder=0)
        ax.hist(values, bins=bins, color=REF, zorder=2, rwidth=0.86)
        top = ax.get_ylim()[1]
        ax.set_ylim(0, top * 1.12)
        ax.set_xscale("log")
        ax.set_xticks([0.4, 0.6, 0.8, 1, 1.5, 2, 2.5], ["0.4", "0.6", "0.8", "1", "1.5", "2", "2.5"])
        ax.minorticks_off()
        ax.set_xlim(0.36, 2.7)
        for label, hr, color, style in marks:
            ax.axvline(hr, color=color, lw=1.3, ls=style, zorder=3, label=label)
        ax.legend(loc="upper right", handlelength=1.6, borderaxespad=0.1, labelspacing=0.25, title="HR (percentile)", title_fontsize=6.8, alignment="left")
        ax.set_xlabel("Adjusted HR per SD of a random 10-gene score (log scale)")
        ax.set_ylabel("Random scores")
        ax.grid(axis="y", zorder=1)
        panel(ax, letter, title)

    draw(axes[0, 0], tcga, tcga_sum["random_hr_q025"], tcga_sum["random_hr_q975"],
         [(f'PT {tcga_sum["pt_hr"]:.3f} (below all)', tcga_sum["pt_hr"], BLUE, "-"), (f"Distal {distal_tcga:.3f} (below all)", distal_tcga, ORANGE, "-")],
         "a", "TCGA-KIRC with purity, 483 patients, 164 deaths")
    spec = [(axes[0, 1], "TCGA", "b", "TCGA-KIRC without purity, 518 patients, 171 deaths"),
            (axes[1, 0], "CPTAC", "c", "CPTAC, all patients, 104 patients, 21 deaths"),
            (axes[1, 1], "E-MTAB-1980", "d", "E-MTAB-1980, 99 patients, 23 deaths")]
    for ax, cohort, letter, title in spec:
        values = np.load(s5c / f"random_set_hr_{cohort}.npy")
        values = values[np.isfinite(values)]
        rows = pct[pct.cohort.eq(cohort)]
        get = lambda name: rows[rows.score.str.startswith(name)].iloc[0]
        pt, unf, fil = get("PT 10 genes"), get("Distal comparator, unf"), get("Distal comparator, fil")
        assert abs(np.percentile(values, 2.5) - pt.random_q025) < 1e-9 and abs(np.percentile(values, 97.5) - pt.random_q975) < 1e-9
        marks = [(f"PT {pt.HR:.3f} ({pt.percentile:.2f})", pt.HR, BLUE, "-"),
                 (f"Distal {unf.HR:.3f} ({unf.percentile:.2f})", unf.HR, ORANGE, "-"),
                 (f"Filtered {fil.HR:.3f} ({fil.percentile:.2f})", fil.HR, AQUA, (0, (2.5, 1.2)))]
        draw(ax, values, pt.random_q025, pt.random_q975, marks, letter, title)
    save(fig, "figS3_random_gene_hr")


# ---------------------------------------------------------------------------- S4
def fig_s4():
    rho = pd.read_csv(RES / "s2b_site_heterogeneity" / "site_spearman.csv")
    hr = pd.read_csv(RES / "s2b_site_heterogeneity" / "site_hr_lp.csv")
    full = pd.read_csv(RES / "s2b_site_heterogeneity" / "site_hr_full_covariates.csv")
    meta = pd.read_csv(RES / "s4_adjudication" / "meta_recomputed.csv")
    meta = meta[meta.method == "REML"].set_index("analysis")
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.05), gridspec_kw=dict(wspace=0.46))
    ax = axes[0]
    sites = ["BP", "B0", "CJ", "A3", "CZ", "B8", "AK"]
    ys = {s: len(sites) + 2.4 - i for i, s in enumerate(sites)}
    for predictor, color, offset, marker, label in (("mil", BLUE, 0.15, "o", "MIL"), ("ridge", ORANGE, -0.15, "s", "Mean-pooled ridge")):
        part = rho[rho.predictor == predictor].set_index("site")
        for s in sites:
            r = part.loc[s]
            half = 1.96 * np.sqrt(r.var_fhp)
            interval(ax, ys[s] + offset, np.tanh(r.z), np.tanh(r.z - half), np.tanh(r.z + half), color, marker=marker, size=12, lw=0.8, label=label if s == "BP" else None)
    rows = (("mil rho, sites with at least 20 patients", BLUE, "o", 1.25, "MIL, random effects"), ("ridge rho, sites with at least 20 patients", ORANGE, "s", 0.5, "Ridge, random effects"))
    for analysis, color, marker, y, _ in rows:
        m = meta.loc[analysis]
        ax.plot([m.pi_lo, m.pi_hi], [y, y], color=color, lw=3.2, alpha=0.28, solid_capstyle="butt", zorder=2)
        interval(ax, y, m.estimate, m.lo_hk_trunc, m.hi_hk_trunc, color, marker=marker, size=17, lw=1.2)
    ax.axhline(1.85, color=RULE, lw=0.6)
    n = rho[rho.predictor == "mil"].set_index("site").n
    ax.set_yticks([ys[s] for s in sites] + [1.25, 0.5], [f"{s} (n={n[s]})" for s in sites] + ["MIL, summary", "Ridge, summary"], fontsize=6.8)
    ax.axvline(0, color=RULE, lw=0.6)
    ax.set_xlim(-0.05, 1.0)
    ax.set_ylim(0.0, len(sites) + 3.7)
    ax.set_xlabel("Within-site Spearman, image score with RNA PT")
    ax.grid(axis="x", zorder=0)
    ax.legend(loc="upper left", bbox_to_anchor=(-0.01, 1.02), handletextpad=0.2, ncol=2, columnspacing=0.8)
    panel(ax, "a", "Image recovery, 7 sites, 461 patients")
    ax = axes[1]
    names = ["BP", "B0", "CJ", "A3", "CZ"]
    ys = {s: len(names) + 2.3 - i for i, s in enumerate(names)}
    main = hr.set_index("site")
    other = full.set_index("site")
    for s in names:
        r = main.loc[s]
        interval(ax, ys[s] + 0.14, r.HR, r.lo, r.hi, BLUE, size=12, lw=0.8, label="Fixed clinical predictor (primary)" if s == "BP" else None)
        if s in other.index:
            f = other.loc[s]
            interval(ax, ys[s] - 0.16, f.HR, f.lo, f.hi, ORANGE, marker="s", size=12, lw=0.8, label="All covariates free (sensitivity)" if s == "BP" else None)
    for analysis, color, marker, y in (("PT HR with fixed clinical linear predictor (primary)", BLUE, "o", 1.25), ("PT HR, all covariates free, at least 15 deaths", ORANGE, "s", 0.5)):
        m = meta.loc[analysis]
        ax.plot([max(m.pi_lo, 0.03), min(m.pi_hi, 8)], [y, y], color=color, lw=3.2, alpha=0.28, solid_capstyle="butt", zorder=2)
        interval(ax, y, m.estimate, m.lo_hk_trunc, m.hi_hk_trunc, color, marker=marker, size=17, lw=1.2)
    ax.axhline(1.85, color=RULE, lw=0.6)
    ax.axvline(1, color=MUTED, lw=0.7)
    ax.set_xscale("log")
    ax.set_xticks([0.05, 0.1, 0.25, 0.5, 1, 2, 4, 8], ["0.05", "0.1", "0.25", "0.5", "1", "2", "4", "8"])
    ax.minorticks_off()
    ax.set_xlim(0.03, 8)
    ax.set_ylim(0.0, len(names) + 4.15)
    ax.set_yticks([ys[s] for s in names] + [1.25, 0.5], [f"{s} ({main.loc[s].n:.0f}; {main.loc[s].deaths:.0f} deaths)" for s in names] + ["Primary, summary", "Sensitivity, summary"], fontsize=6.8)
    ax.set_xlabel("Adjusted HR per SD of PT (log scale)")
    ax.grid(axis="x", zorder=0)
    ax.legend(loc="upper left", bbox_to_anchor=(-0.01, 1.02), handletextpad=0.2, frameon=True, facecolor="white", edgecolor="none", framealpha=1)
    panel(ax, "b", "PT hazard ratio by site")
    save(fig, "figS4_site_recovery_hr")


# ---------------------------------------------------------------------------- S5
def fig_s5():
    controls = pd.read_csv(RES / "d12_coupling" / "random_gene_set_controls.csv")
    pairs = pd.read_csv(RES / "d12_coupling" / "coupling_pairs.csv").set_index("pair")
    heads = pd.read_csv(RES / "d12_coupling" / "mil_independent_heads.csv").set_index("head")
    summary = json.loads((RES / "d12_coupling" / "d12_summary.json").read_text())
    perm = pd.read_csv(RES / "d09_d11_mil_refits" / "mil_permutation_rho.csv")
    recovery = pd.read_csv(RES / "d12_coupling" / "ridge_independent_recovery.csv").set_index("target")
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.55), gridspec_kw=dict(width_ratios=[1.3, 1, 0.92], wspace=0.5))
    ax = axes[0]
    ax.scatter(controls.rna_r_with_pt, controls.image_r_with_pt, s=2.2, color=REF, alpha=0.45, linewidths=0, zorder=1, rasterized=True)
    x = np.array([-0.3, 0.85])
    ax.plot(x, summary["calibration_intercept"] + summary["calibration_slope"] * x, color=INK, lw=0.9, zorder=2)
    ax.plot(x, x, color=MUTED, lw=0.6, zorder=2)
    marks = [("pt~fao", "PT–FAO", (-5, 5), "right"), ("pt~myeloid", "PT–myeloid", (6, -7), "left"), ("pt~emt", "PT–EMT", (6, -6), "left"), ("pt~fao_shuffled", "PT–shuffled FAO", (5, 6), "left")]
    for key, label, offset, ha in marks:
        r = pairs.loc[key]
        ax.scatter([r.rna_r], [r.ridge_independent_r], s=20, color=BLUE, edgecolors="white", linewidths=0.5, zorder=4)
        ax.annotate(label, (r.rna_r, r.ridge_independent_r), xytext=offset, textcoords="offset points", fontsize=6.5, ha=ha, zorder=5, bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.82))
    ax.set_xlim(-0.3, 0.85)
    ax.set_ylim(-0.4, 1.0)
    ax.set_xlabel("r with PT, RNA")
    ax.set_ylabel("r with PT, independent ridge predictors")
    ax.grid(zorder=0)
    ax.text(0.84, -0.3, "Grey: 2,000 random 10-gene targets\nBlack: fitted calibration line\nThin: equal correlation", fontsize=5.9, ha="right", va="bottom", color=MUTED)
    panel(ax, "a", "Calibration")
    ax = axes[1]
    labels = ["RNA", "Independent\nridge", "Independent\nMIL heads"]
    fao = [pairs.loc["pt~fao"].rna_r, pairs.loc["pt~fao"].ridge_independent_r, heads.loc["fao"].independent_mil_r_with_pt]
    shuffled = [pairs.loc["pt~fao_shuffled"].rna_r, pairs.loc["pt~fao_shuffled"].ridge_independent_r, heads.loc["faoshuffled"].independent_mil_r_with_pt]
    for k in range(3):
        ax.scatter([fao[k]], [2 - k + 0.13], s=18, color=BLUE, zorder=3, label="FAO" if k == 0 else None)
        ax.scatter([shuffled[k]], [2 - k - 0.13], s=16, color=ORANGE, marker="s", zorder=3, label="FAO, shuffled within site" if k == 0 else None)
        ax.text(fao[k] + 0.03 if fao[k] < 0.8 else fao[k] - 0.03, 2 - k + 0.13, f"{fao[k]:.3f}", fontsize=6.3, va="center", ha="left" if fao[k] < 0.8 else "right")
        ax.text(shuffled[k] + 0.03, 2 - k - 0.13, f"{shuffled[k]:.3f}", fontsize=6.3, va="center")
    ax.set_yticks([2, 1, 0], labels, fontsize=6.6)
    ax.set_xlim(0, 1.0)
    ax.set_ylim(-0.5, 3.05)
    ax.set_xlabel("r with PT")
    ax.grid(axis="x", zorder=0)
    ax.legend(loc="upper left", bbox_to_anchor=(-0.04, 1.03), handletextpad=0.1)
    panel(ax, "b", "PT–FAO coupling")
    ax = axes[2]
    rng = np.random.default_rng(1)
    ax.scatter(rng.uniform(-0.12, 0.12, len(perm)), perm.rho, s=11, color=BLUE, edgecolors="white", linewidths=0.3, zorder=3)
    ax.scatter([1], [recovery.loc["fao_shuffled"].rho_recovery], s=16, color=ORANGE, marker="s", zorder=3)
    ax.scatter([2], [heads.loc["faoshuffled"].recovery_rho], s=16, color=AQUA, marker="^", zorder=3)
    ax.axhline(0, color=MUTED, lw=0.6)
    ax.set_xticks([0, 1, 2], ["MIL, PT\nlabel, 10\nruns", "Ridge,\nFAO\nlabel", "MIL\nhead,\nFAO"], fontsize=6.3)
    ax.tick_params(axis="y", colors=MUTED, labelsize=6.6)
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylim(-0.3, 0.2)
    ax.set_ylabel("Spearman with shuffled target")
    ax.grid(axis="y", zorder=0)
    panel(ax, "c", "Recovery, shuffled")
    save(fig, "figS5_coupling_control")


# ---------------------------------------------------------------------------- S6
def fig_s6():
    calib = pd.read_csv(RES / "hypoxia" / "a_axes" / "calibration_pt_with_scores.csv")
    summary = json.loads((RES / "hypoxia" / "p_post_hoc" / "p1_global_factor.json").read_text())
    corr = pd.read_csv(RES / "hypoxia" / "p_post_hoc" / "p1_global_factor_correlates.csv")
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.25), gridspec_kw=dict(width_ratios=[0.78, 0.9, 1.05], wspace=0.86))
    ax = axes[0]
    cohorts = ["TCGA", "CPTAC", "E-MTAB-1980"]
    for k, (c, color, marker) in enumerate(zip(cohorts, (BLUE, ORANGE, AQUA), ("o", "s", "^"))):
        v = calib[(calib.cohort == c) & (calib.score == "hallmark_hypoxia")].coherence_RE_median.iloc[0]
        ax.plot([0, v], [2 - k, 2 - k], color=color, lw=1.0, zorder=2)
        ax.scatter([v], [2 - k], s=20, color=color, marker=marker, zorder=3)
        ax.text(v + 0.012, 2 - k, f"{v:.3f}", fontsize=6.6, va="center")
    ax.set_yticks([2, 1, 0], cohorts, fontsize=6.8)
    ax.set_xlim(0, 0.36)
    ax.set_ylim(-0.5, 2.5)
    ax.set_xlabel("Mean pairwise r, random genes")
    ax.grid(axis="x", zorder=0)
    panel(ax, "a", "Coherence")
    ax = axes[1]
    for c, color, marker in (("TCGA", BLUE, "o"), ("CPTAC", ORANGE, "s")):
        a, b = summary[c]["coherence_original"], summary[c]["coherence_after_renormalizing"]
        ax.plot([0, 1], [a, b], color=color, lw=1.1, marker=marker, ms=3.8, zorder=3)
        ax.text(-0.06, a, f"{a:.3f}", fontsize=6.5, va="center", ha="right")
        ax.text(1.06, b, f"{b:.3f}", fontsize=6.5, va="center")
        ax.text(0.5, (a + b) / 2 + 0.018, c, fontsize=6.6, ha="center", va="bottom")
    ax.set_xticks([0, 1], ["TPM as\ndistributed", "TPM\nrenormalized"], fontsize=6.6)
    ax.set_xlim(-0.42, 1.42)
    ax.set_ylim(0, 0.27)
    ax.tick_params(axis="y", colors=MUTED)
    ax.set_ylabel("Coherence, 200 random 50-gene sets")
    ax.grid(axis="y", zorder=0)
    panel(ax, "b", "Removing abundant genes")
    ax = axes[2]
    measures = ["share of TPM in the top 100 genes", "share of TPM in MT- genes", "genes above TPM 1", "PT", "immune module", "stromal module"]
    labels = ["TPM share, top 100 genes", "TPM share, MT- genes", "Genes above TPM 1", "PT score", "Immune module", "Stromal module"]
    for k, m in enumerate(measures):
        y = len(measures) - 1 - k
        a = corr[(corr.cohort == "TCGA") & (corr.measure == m)].spearman_with_G.iloc[0]
        b = corr[(corr.cohort == "CPTAC") & (corr.measure == m)].spearman_with_G.iloc[0]
        ax.scatter([a], [y + 0.13], s=16, color=BLUE, zorder=3, label="TCGA" if k == 0 else None)
        ax.scatter([b], [y - 0.13], s=14, color=ORANGE, marker="s", zorder=3, label="CPTAC" if k == 0 else None)
    ax.axvline(0, color=MUTED, lw=0.6)
    ax.set_yticks(range(len(measures)), labels[::-1], fontsize=6.6)
    ax.set_xlim(-1, 1)
    ax.set_xlabel("Spearman with the global factor G")
    ax.grid(axis="x", zorder=0)
    ax.legend(loc="lower left", bbox_to_anchor=(-0.02, -0.02), handletextpad=0.1)
    panel(ax, "c", "What G tracks")
    save(fig, "figS6_global_factor")


# ---------------------------------------------------------------------------- S7
def fig_s7():
    bench = json.loads((RES / "d08_network" / "d08_summary.json").read_text())["benchmark_head"]
    table = pd.read_csv(RES / "d01_scrna_reference" / "d01_estimator_comparison.csv")
    long = pd.read_csv(RES / "d19_module_coordination" / "unit_coordination.csv")
    saved = pd.read_csv(RES / "d19_module_coordination" / "saved_panel_reproduction.csv")
    floor = float((RES / "d19_module_coordination" / "floor_note.txt").read_text().split(":")[1])
    fig = plt.figure(figsize=(7.0, 5.0))
    grid = fig.add_gridspec(2, 2, hspace=0.46, wspace=0.78, height_ratios=[1, 1.05], width_ratios=[1, 1.1])
    ax = fig.add_subplot(grid[0, 0])
    rows = [("auroc", "AUROC"), ("sensitivity", "Sensitivity for planted genes"), ("null_fpr", "False-call rate, null genes"), ("de_fcr", "False-call rate, DE genes"), ("comp_fcr", "False-call rate, composition genes")]
    for k, (key, label) in enumerate(rows):
        y = len(rows) - 1 - k
        ax.plot([0, bench[key]], [y, y], color=BLUE, lw=1.0, zorder=2)
        ax.scatter([bench[key]], [y], s=18, color=BLUE, zorder=3)
        ax.text(max(bench[key] + 0.025, 0.12), y, f"{bench[key]:.3f}", fontsize=6.6, va="center")
    ax.set_yticks(range(len(rows)), [r[1] for r in rows][::-1], fontsize=6.6)
    ax.axvline(0.10, color=MUTED, lw=0.7, zorder=1)
    ax.text(0.11, 4.45, "gate limit 0.10", fontsize=6.0, color=MUTED, va="center")
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.5, 4.75)
    ax.set_xlabel("Value on the synthetic benchmark")
    ax.grid(axis="x", zorder=0)
    panel(ax, "a", "Bulk detector, planted truth")
    ax = fig.add_subplot(grid[0, 1])
    labels = ["Reference includes own donor", "Normal donors leave self out", "All units exclude own donor", "Matched reference and unit size", "Matched sizes, depth thinned"]
    for k, row in enumerate(table.itertuples()):
        y = 4 - k
        ax.barh(y, row.rewired_q10, height=0.42, color=BLUE, zorder=2)
        ax.text(row.rewired_q10 + 12, y, f"{row.rewired_q10}", fontsize=6.6, va="center")
    ax.set_yticks([4, 3, 2, 1, 0], labels, fontsize=6.6)
    ax.set_xlim(0, 800)
    ax.set_xlabel("Genes with BH q at most 0.10, of 800\n(0 in every design after removing each unit's mean)")
    ax.grid(axis="x", zorder=0)
    panel(ax, "b", "Per-gene count by reference design")
    designs = [("panel genes only, full depth", "Panel\nfull"), ("panel genes only, 190 cells per unit, thinned to 1500 UMI, 30 draws", "Panel\n1,500"),
               ("panel genes only, 190 cells per unit, thinned to 750 UMI, 30 draws", "Panel\n750"), ("all cells, full depth", "All\nfull"),
               ("all expressed genes, 190 cells per unit, thinned to 1500 UMI, 30 draws", "All\n1,500"), ("190 cells per unit, thinned to 750 UMI, 30 draws", "All\n750")]
    rng = np.random.default_rng(3)
    for slot, module, title, letter in ((grid[1, 0], "glycolysis", "Glycolysis module", "c"), (grid[1, 1], "PT_identity", "PT-identity module", "d")):
        ax = fig.add_subplot(slot)
        for i, (design, _) in enumerate(designs):
            part = long[(long.design == design) & (long.module == module)]
            for group, color, offset, marker in (("malignant", ORANGE, -0.17, "o"), ("normal", BLUE, 0.17, "s")):
                values = part[part.group == group].coordination.to_numpy()
                ax.scatter(i + offset + rng.uniform(-0.05, 0.05, len(values)), values, s=10, color=color, marker=marker, edgecolors="white", linewidths=0.3, zorder=3,
                           label=("Malignant patient (n=7)" if group == "malignant" else "Normal donor (n=3)") if i == 0 else None)
            above = int((part[part.group == "malignant"].coordination.to_numpy() > part[part.group == "normal"].coordination.max()).sum())
            ax.text(i, 0.455, f"{above}/7", fontsize=6.3, ha="center", color=INK)
        ax.axhline(floor, color=MUTED, lw=0.7, zorder=1)
        ax.set_xticks(range(len(designs)), [d[1] for d in designs], fontsize=6.4)
        ax.set_xlabel("Module gene list and depth (UMI per cell)")
        ax.tick_params(axis="y", colors=MUTED)
        ax.set_ylim(0, 0.49)
        ax.set_ylabel("Mean within-module |r| per unit")
        ax.grid(axis="y", zorder=0)
        if letter == "c":
            ax.legend(loc="center right", bbox_to_anchor=(1.02, 0.72), handletextpad=0.1)
        panel(ax, letter, title)
    save(fig, "figS7_coexpression")
    print("S7 saved panel glycolysis", saved[saved.module == "glycolysis"].to_dict("records"))


# ---------------------------------------------------------------------------- S8
def fig_s8():
    s = pd.read_csv(RES / "hypoxia" / "g_survival" / "survival_scores.csv")
    morph = pd.read_csv(RES / "hypoxia" / "d_morphology" / "morphology_scores.csv").set_index("score")
    noflag = pd.read_csv(RES / "hypoxia" / "f_flag_labels" / "morphology_noflag.csv").set_index("score")
    fig = plt.figure(figsize=(7.0, 4.75))
    top = fig.add_gridspec(1, 3, left=0.2, right=0.99, top=0.95, bottom=0.57, wspace=0.12)
    bottom = fig.add_gridspec(1, 2, left=0.2, right=0.99, top=0.44, bottom=0.08, wspace=0.72, width_ratios=[1, 1.45])
    ylab = [NAMES[k] for k in SEVEN]
    for j, (cohort, color, marker, title, letter) in enumerate((("TCGA", BLUE, "o", "TCGA, 483 patients, 164 deaths", "a"), ("CPTAC", ORANGE, "s", "CPTAC, 104 patients, 21 deaths", "b"), ("E-MTAB-1980", AQUA, "^", "E-MTAB-1980, 99 patients, 23 deaths", "c"))):
        ax = fig.add_subplot(top[0, j])
        part = s[s.cohort == cohort].set_index("score")
        for k, score in enumerate(SEVEN):
            r = part.loc[score]
            y = 6 - k
            ax.plot([r.RP_q025_hr, r.RP_q975_hr], [y, y], color=BAND, lw=5.0, solid_capstyle="butt", zorder=1)
            interval(ax, y, r.score_m2_hr, r.score_m2_lo, r.score_m2_hi, color, marker=marker, size=14, lw=0.9)
        ax.axvline(1, color=MUTED, lw=0.7, zorder=2)
        ax.set_xscale("log")
        ax.set_xticks([0.5, 1, 2, 4], ["0.5", "1", "2", "4"])
        ax.minorticks_off()
        ax.set_xlim(0.45, 4.2)
        ax.set_ylim(-0.6, 6.6)
        ax.set_yticks(range(7), ylab[::-1] if j == 0 else [""] * 7, fontsize=6.6)
        ax.set_xlabel("HR per SD, given PT")
        ax.grid(axis="x", zorder=0)
        ax.set_title(f"{letter}  {title}", fontsize=6.9)
    ax = fig.add_subplot(bottom[0, 0])
    part = s[s.cohort == "TCGA"].set_index("score")
    for k, score in enumerate(SEVEN):
        r = part.loc[score]
        interval(ax, 6 - k, r.dc_M2_M1, r.dc_M2_M1_lo, r.dc_M2_M1_hi, BLUE, size=14, lw=0.9)
    ax.axvline(0, color=MUTED, lw=0.7, zorder=2)
    ax.set_yticks(range(7), ylab[::-1], fontsize=6.6)
    ax.set_ylim(-0.6, 6.6)
    ax.set_xlim(-0.04, 0.02)
    ax.set_xticks([-0.04, -0.02, 0, 0.02], ["\u22120.04", "\u22120.02", "0", "0.02"])
    ax.set_xlabel(r"$\Delta$C beyond PT, out of bag")
    ax.grid(axis="x", zorder=0)
    panel(ax, "d", "TCGA, 483 patients")
    ax = fig.add_subplot(bottom[0, 1])
    for k, score in enumerate(SEVEN):
        y = 6 - k
        m, f = morph.loc[score], noflag.loc[score]
        ax.plot([m.RP_median_T2, m.RP_q975_T2], [y + 0.17, y + 0.17], color=BAND, lw=3.2, solid_capstyle="butt", zorder=1)
        ax.plot([f.RP_median_T2, f.RP_q975_T2], [y - 0.17, y - 0.17], color=BAND, lw=3.2, solid_capstyle="butt", zorder=1)
        ax.plot([m.T2_lo, m.T2_hi], [y + 0.17, y + 0.17], color=BLUE, lw=0.9, zorder=2)
        ax.scatter([m.T2], [y + 0.17], s=14, color=BLUE, edgecolors="white", linewidths=0.4, zorder=3, label="All tumors, 510 patients" if k == 0 else None)
        ax.scatter([f.T2], [y - 0.17], s=14, color=ORANGE, marker="s", edgecolors="white", linewidths=0.4, zorder=3, label="Without flagged tumors, 482 patients" if k == 0 else None)
    ax.set_yticks(range(7), ylab[::-1], fontsize=6.6)
    ax.set_ylim(-0.6, 7.75)
    ax.set_xlim(0.05, 0.62)
    ax.set_xlabel("T2, partial Spearman given RNA PT and image PT")
    ax.grid(axis="x", zorder=0)
    ax.legend(loc="upper right", bbox_to_anchor=(1.01, 1.03), handletextpad=0.1, ncol=2, columnspacing=0.8)
    panel(ax, "e", "Image recovery beyond PT")
    save(fig, "figS8_hypoxia_survival")


if __name__ == "__main__":
    wanted = set(sys.argv[1:]) or {f"S{i}" for i in range(1, 9)}
    for name, fn in (("S1", fig_s1), ("S2", fig_s2), ("S3", fig_s3), ("S4", fig_s4), ("S5", fig_s5), ("S6", fig_s6), ("S7", fig_s7), ("S8", fig_s8)):
        if name in wanted:
            fn()
            print("wrote", name)
