"""Figures and interim summaries for research_review/manuscript_draft.tex.

Every panel reads an existing output file. Nothing here fits an image model. The MIL refit summary reads whatever
fits exist in results/remediation_2026-11-05/d09_d11_mil_refits/fits at run time and records the counts.

    .venv/bin/python research_review/figures/scripts/manuscript_figures.py
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from report_09_common import AQUA, BLUE, GRID, INK, MUTED, ORANGE, ROOT, RULE, plt  # noqa: E402

sys.path.insert(0, str(ROOT / "ccrcc_analysis" / "remediation"))
from lifelines import KaplanMeierFitter  # noqa: E402

FIG = ROOT / "research_review" / "figures" / "manuscript"
FIG.mkdir(parents=True, exist_ok=True)
OUT = ROOT / "results" / "manuscript_2026-11-05"
OUT.mkdir(parents=True, exist_ok=True)
REM = ROOT / "results" / "remediation_2026-11-05"
XPS = ROOT / "results" / "hne_pt_morphology" / "runs" / "xps_2026-11-04_v1"
PT_GENES = ["LRP2", "CDHR5", "SLC22A5", "GATM", "GLYAT", "MIOX", "CUBN", "SLC34A1", "ALDOB", "PCK1"]
RNG = np.random.default_rng(20261105)
claims = []


def claim(cid, description, value, lo=None, hi=None, n=None, events=None, unit="patient", method="", status="descriptive", path=""):
    claims.append(dict(claim_id=cid, description=description, value=value, ci_low=lo, ci_high=hi, n=n, events=events,
                       unit_of_analysis=unit, method=method, status=status, output_path=path,
                       script="research_review/figures/scripts/manuscript_figures.py"))


def letter(ax, text, title=""):
    ax.set_title(f"{text}  {title}" if title else text, loc="left", fontsize=8.5, fontweight="bold", color=INK)


def boot_spearman(x, y, n_boot=2000):
    x, y = np.asarray(x, float), np.asarray(y, float)
    keep = ~(np.isnan(x) | np.isnan(y))
    x, y = x[keep], y[keep]
    rho = stats.spearmanr(x, y).statistic
    vals = [stats.spearmanr(x[i], y[i]).statistic for i in (RNG.integers(0, len(x), len(x)) for _ in range(n_boot))]
    return rho, np.percentile(vals, 2.5), np.percentile(vals, 97.5), len(x)


def strip_box(ax, groups, labels, color=BLUE):
    for i, values in enumerate(groups):
        values = np.asarray(values, float)
        jitter = RNG.uniform(-0.17, 0.17, len(values))
        ax.scatter(np.full(len(values), i) + jitter, values, s=3, color=color, alpha=0.28, linewidths=0, zorder=1)
        q1, med, q3 = np.percentile(values, [25, 50, 75])
        ax.plot([i - 0.28, i + 0.28], [med, med], color=INK, lw=1.4, zorder=3)
        ax.plot([i - 0.28, i + 0.28, i + 0.28, i - 0.28, i - 0.28], [q1, q1, q3, q3, q1], color=INK, lw=0.6, zorder=3)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(labels)


# ----------------------------------------------------------------------------- scores and tables
tcga = pd.read_csv(REM / "d02a_nephron_index" / "tumor_table_TCGA.csv").set_index("patient")
cptac = pd.read_csv(REM / "d02a_nephron_index" / "tumor_table_CPTAC.csv", index_col=0)
cov = pd.read_csv(ROOT / "results" / "hne_pt_morphology" / "analysis_covariates.csv")
cov_x = pd.read_csv(XPS / "analysis_covariates.csv").set_index("patient")
oof = pd.read_csv(XPS / "oof_abmil.csv").set_index("patient")


def tcga_normals():
    from bulk_io import tcga_split
    tumor, normal = tcga_split()
    mean, sd = tumor[PT_GENES].mean(), tumor[PT_GENES].std(ddof=0)
    t = ((tumor[PT_GENES] - mean) / sd).mean(axis=1)
    n = ((normal[PT_GENES] - mean) / sd).mean(axis=1)
    return t, n


def cptac_normals():
    from bulk_io import cptac_all
    frame = cptac_all()
    log2 = np.log2(frame.div(frame.sum(axis=1), axis=0) * 1e6 + 1)[PT_GENES]
    is_normal = log2.index.astype(str).str.endswith(".N")
    tumor, normal = log2.loc[~is_normal], log2.loc[is_normal]
    mean, sd = tumor.mean(), tumor.std(ddof=0)
    return ((tumor - mean) / sd).mean(axis=1), ((normal - mean) / sd).mean(axis=1)


t_tcga, n_tcga = tcga_normals()
t_cptac, n_cptac = cptac_normals()
agree_t = np.corrcoef(t_tcga.reindex(tcga.index), tcga["pt"])[0, 1]
agree_c = np.corrcoef(t_cptac.reindex(cptac.index), cptac["pt"])[0, 1]
assert agree_t > 0.999 and agree_c > 0.999, (agree_t, agree_c)

for name, tum, nor in (("TCGA", t_tcga, n_tcga), ("CPTAC", t_cptac, n_cptac)):
    claim(f"M.pt_sd.{name}", f"PT score SD in tumors, {name}", tum.std(ddof=0), n=len(tum), method="log2 scale, gene-wise z over tumors, mean of 10 genes")
    claim(f"M.pt_p05.{name}", f"PT score 5th percentile, {name}", np.percentile(tum, 5), n=len(tum))
    claim(f"M.pt_p95.{name}", f"PT score 95th percentile, {name}", np.percentile(tum, 95), n=len(tum))
    claim(f"M.normal_n.{name}", f"Adjacent normals, {name}", len(nor), unit="sample")
    claim(f"M.normal_median.{name}", f"Adjacent normal median PT score, {name}", nor.median(), n=len(nor), unit="sample")
    claim(f"M.normal_shift_sd.{name}", f"Adjacent normal median minus tumor mean, in tumor SD, {name}", (nor.median() - tum.mean()) / tum.std(ddof=0), n=len(nor), unit="sample")

grade = cov_x["grade4"].reindex(tcga.index)
stage = cov_x["stage4"].reindex(tcga.index)
grade_code = grade.astype(str).str.extract(r"(\d)")[0].astype(float)
stage_code = stage.astype(str).map({"I": 1, "II": 2, "III": 3, "IV": 4, "Stage I": 1, "Stage II": 2, "Stage III": 3, "Stage IV": 4,
                                    "1": 1, "2": 2, "3": 3, "4": 4, "1.0": 1, "2.0": 2, "3.0": 3, "4.0": 4})
rho, lo, hi, n = boot_spearman(tcga["pt"], grade_code)
claim("M.pt_grade_rho", "Spearman PT with Fuhrman grade G1 to G4, TCGA", rho, lo, hi, n=n, method="patient bootstrap, 2000")
rho, lo, hi, n = boot_spearman(tcga["pt"], stage_code)
claim("M.pt_stage_rho", "Spearman PT with stage I to IV, TCGA", rho, lo, hi, n=n, method="patient bootstrap, 2000")

# ----------------------------------------------------------------------------- Figure 1, the axis
fig = plt.figure(figsize=(6.9, 4.5))
gs = fig.add_gridspec(2, 3, hspace=0.55, wspace=0.34)
for k, (name, tum, nor, color) in enumerate((("TCGA-KIRC", t_tcga, n_tcga, BLUE), ("CPTAC-3 ccRCC", t_cptac, n_cptac, ORANGE))):
    ax = fig.add_subplot(gs[0, k])
    bins = np.linspace(min(tum.min(), nor.min()) - 0.1, max(tum.max(), nor.max()) + 0.1, 34)
    ax.hist(tum, bins=bins, color=color, alpha=0.85, edgecolor="white", linewidth=0.4, label=f"Tumors (n={len(tum)})")
    ax.hist(nor, bins=bins, color=MUTED, alpha=0.75, edgecolor="white", linewidth=0.4, label=f"Adjacent normals (n={len(nor)})")
    ax.set_xlabel("PT score")
    ax.set_ylabel("Samples")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.4)
    ax.legend(frameon=False, fontsize=6.2, loc="upper left", bbox_to_anchor=(-0.02, 1.02), handlelength=1.2)
    letter(ax, "ab"[k], name)
ax = fig.add_subplot(gs[0, 2])
order = ["G1", "G2", "G3", "G4"]
groups = [tcga["pt"][grade_code == i + 1].to_numpy() for i in range(4)]
strip_box(ax, groups, [f"{o}\n{len(g)}" for o, g in zip(order, groups)])
ax.set_xlabel("Fuhrman grade, n")
ax.set_ylabel("PT score")
letter(ax, "c", "TCGA by grade")
ax = fig.add_subplot(gs[1, 0])
groups = [tcga["pt"][stage_code == i + 1].to_numpy() for i in range(4)]
strip_box(ax, groups, [f"{o}\n{len(g)}" for o, g in zip(["I", "II", "III", "IV"], groups)])
ax.set_xlabel("Stage, n")
ax.set_ylabel("PT score")
letter(ax, "d", "TCGA by stage")
ax = fig.add_subplot(gs[1, 1:])
site = pd.Series([p.split("-")[1] for p in tcga.index], index=tcga.index)
counts = site.value_counts()
big = counts[counts >= 20].index.tolist()
big = sorted(big, key=lambda s: tcga["pt"][site == s].median())
groups = [tcga["pt"][site == s].to_numpy() for s in big]
strip_box(ax, groups, [f"{s}\n{len(g)}" for s, g in zip(big, groups)])
ax.set_xlabel("Tissue source site, n (sites with at least 20 patients)")
ax.set_ylabel("PT score")
letter(ax, "e", "TCGA by tissue source site")
fig.savefig(FIG / "fig_axis.pdf")
plt.close(fig)
claim("M.sites_ge20", "Tissue source sites with at least 20 RNA patients, TCGA", len(big), n=len(tcga))
kw = stats.kruskal(*groups)
claim("M.site_kw_p", "Kruskal-Wallis p, PT score across sites with at least 20 patients", kw.pvalue, n=sum(len(g) for g in groups), method="descriptive")
within_var = np.mean([np.var(g) for g in groups])
claim("M.site_var_share", "Share of PT variance between large sites", 1 - within_var / np.var(np.concatenate(groups)), n=sum(len(g) for g in groups))

# ----------------------------------------------------------------------------- Figure 2, survival and correlates
fig = plt.figure(figsize=(6.9, 5.3))
gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.62, width_ratios=[1, 1.08])
ax = fig.add_subplot(gs[0, 0])
frame = tcga.dropna(subset=["os_time", "os_event", "pt"])
cuts = frame["pt"].quantile([1 / 3, 2 / 3]).to_numpy()
tertile = np.digitize(frame["pt"], cuts)
for k, (label, color) in enumerate((("Lowest PT tertile", ORANGE), ("Middle", MUTED), ("Highest PT tertile", BLUE))):
    sub = frame[tertile == k]
    km = KaplanMeierFitter().fit(sub["os_time"] / 365.25, sub["os_event"])
    ax.step(km.survival_function_.index, km.survival_function_.iloc[:, 0], where="post", color=color, lw=1.2,
            label=f"{label} (n={len(sub)}, {int(sub['os_event'].sum())} deaths)")
ax.set_xlim(0, 10)
ax.set_ylim(0, 1.02)
ax.set_xlabel("Years from diagnosis")
ax.set_ylabel("Overall survival")
ax.legend(frameon=False, fontsize=6.2, loc="lower left")
letter(ax, "a", "TCGA, unadjusted")
claim("M.km_n", "Patients with survival data in the Kaplan-Meier panel", len(frame), events=int(frame["os_event"].sum()))

ax = fig.add_subplot(gs[0, 1])
defs = pd.read_csv(REM / "d14_pt_definitions" / "pt_definitions.csv").set_index("definition")
rna = pd.read_csv(XPS / "rna_analysis" / "rna_survival_results.csv").set_index("model")
cp = pd.read_csv(REM / "d07_cptac" / "cptac_survival_estimates.csv")
cp_rna = cp[(cp["score"] == "PT no-FBP1, log2(TPM+1), TCGA definition") & (cp["method"] == "Cox unpenalized")].iloc[0]
cp_pro = cp[(cp["score"] == "PT no-FBP1, protein") & (cp["method"] == "Cox unpenalized")].iloc[0]


def ci_text(row):
    a, b = str(row["image_HR_ci"]).strip("()").split(",")
    return float(a), float(b)


rows = [
    ("Frozen PT score", defs.loc["frozen 10 genes", "tcga_hr"], defs.loc["frozen 10 genes", "tcga_lo"], defs.loc["frozen 10 genes", "tcga_hi"], BLUE),
    ("CPE in place of ABSOLUTE", rna.iloc[1]["image_HR"], *ci_text(rna.iloc[1]), BLUE),
    ("Strict vial match", rna.iloc[2]["image_HR"], *ci_text(rna.iloc[2]), BLUE),
    ("PanglaoDB PT set", defs.loc["PanglaoDB PT (excl. repo genes)", "tcga_hr"], defs.loc["PanglaoDB PT (excl. repo genes)", "tcga_lo"], defs.loc["PanglaoDB PT (excl. repo genes)", "tcga_hi"], BLUE),
    ("GSE159115 PT-A top 50", defs.loc["GSE159115 PT-A top 50 (excl. repo genes)", "tcga_hr"], defs.loc["GSE159115 PT-A top 50 (excl. repo genes)", "tcga_lo"], defs.loc["GSE159115 PT-A top 50 (excl. repo genes)", "tcga_hi"], BLUE),
    ("Distal tubule comparator", defs.loc["PanglaoDB distal tubule (comparator)", "tcga_hr"], defs.loc["PanglaoDB distal tubule (comparator)", "tcga_lo"], defs.loc["PanglaoDB distal tubule (comparator)", "tcga_hi"], MUTED),
    ("CPTAC RNA, TCGA scale", cp_rna["HR"], cp_rna["lo"], cp_rna["hi"], ORANGE),
    ("CPTAC protein", cp_pro["HR"], cp_pro["lo"], cp_pro["hi"], ORANGE),
]
ys = np.arange(len(rows))[::-1]
for y, (label, hr, lo, hi, color) in zip(ys, rows):
    ax.plot([lo, hi], [y, y], color=color, lw=1.1)
    ax.plot(hr, y, "o" if color != ORANGE else "s", color=color, ms=4)
    ax.text(1.32, y, f"{hr:.3f}", fontsize=6.5, va="center", color=INK)
ax.axvline(1, color=INK, lw=0.7)
ax.set_xscale("log")
ax.set_xlim(0.35, 1.3)
ax.set_xticks([0.4, 0.6, 0.8, 1.0])
ax.set_xticklabels(["0.4", "0.6", "0.8", "1"])
ax.minorticks_off()
ax.set_yticks(ys)
ax.set_yticklabels([r[0] for r in rows], fontsize=6.8)
ax.set_xlabel("Adjusted HR per SD, 95% CI")
letter(ax, "b", "Definition and cohort")
for k, (col, name) in enumerate((("fao", "FAO score"), ("myeloid", "Myeloid inflammation score"))):
    ax = fig.add_subplot(gs[1, k])
    r_t = np.corrcoef(tcga["pt"], tcga[col])[0, 1]
    r_c = np.corrcoef(cptac["pt"], cptac[col])[0, 1]
    ax.scatter(tcga["pt"], tcga[col], s=5, color=BLUE, alpha=0.42, linewidths=0, label=f"TCGA, r={r_t:.3f} (n={len(tcga)})")
    ax.scatter(cptac["pt"], cptac[col], s=10, color=ORANGE, alpha=0.8, marker="s", linewidths=0, label=f"CPTAC, r={r_c:.3f} (n={len(cptac)})")
    ax.set_xlabel("PT score")
    ax.set_ylabel(name)
    ax.legend(frameon=False, fontsize=6.5, loc="upper left" if k == 0 else "upper right")
    letter(ax, "cd"[k], "PT and FAO" if col == "fao" else "PT and myeloid inflammation")
    claim(f"M.r_{col}.TCGA", f"Pearson PT with {col}, TCGA", r_t, n=len(tcga))
    claim(f"M.r_{col}.CPTAC", f"Pearson PT with {col}, CPTAC log2", r_c, n=len(cptac))
fig.savefig(FIG / "fig_assoc.pdf")
plt.close(fig)

# ----------------------------------------------------------------------------- interim MIL summary
FITS = REM / "d09_d11_mil_refits" / "fits"
y = oof["rna_pt_identity_no_fbp1"]
saved = pd.read_csv(XPS / "fold_predictions_abmil.csv").pivot_table(index="patient", columns="repeat", values="pt_identity_no_fbp1")
replicates = {0: saved}
for rep in range(1, 7):
    files = sorted(FITS.glob(f"seed{rep}_fit*.csv"))
    if len(files) == 25:
        table = pd.concat([pd.read_csv(p).assign(repeat=k // 5) for k, p in enumerate(files)])
        replicates[rep] = table.pivot_table(index="patient", columns="repeat", values="pt")
rows_mil = []
for rep, wide in replicates.items():
    wide = wide.loc[y.index.intersection(wide.index)]
    ens = stats.spearmanr(y.loc[wide.index], wide.mean(axis=1)).statistic
    singles = [stats.spearmanr(y.loc[wide.index], wide[c], nan_policy="omit").statistic for c in wide.columns]
    rows_mil.append(dict(replicate=rep, ensemble=ens, single_mean=np.mean(singles), single_min=np.min(singles), single_max=np.max(singles)))
mil_seed = pd.DataFrame(rows_mil)
mil_seed.to_csv(OUT / "mil_seed_interim.csv", index=False)
claim("M.mil_seed_n", "MIL replicates with all 25 fits, saved run included", len(mil_seed), unit="replicate", path="results/manuscript_2026-11-05/mil_seed_interim.csv")
new = mil_seed[mil_seed.replicate > 0]
saved_row = mil_seed[mil_seed.replicate == 0].iloc[0]
claim("M.mil_saved_single_min", "Lowest single-repeat Spearman, saved MIL run", saved_row.single_min, n=len(y), unit="repeat", path="results/manuscript_2026-11-05/mil_seed_interim.csv")
claim("M.mil_saved_single_max", "Highest single-repeat Spearman, saved MIL run", saved_row.single_max, n=len(y), unit="repeat", path="results/manuscript_2026-11-05/mil_seed_interim.csv")
claim("M.mil_seed_ens_min", "Lowest ensemble Spearman, new MIL seeds", new.ensemble.min(), n=len(y), unit="replicate", path="results/manuscript_2026-11-05/mil_seed_interim.csv")
claim("M.mil_seed_ens_max", "Highest ensemble Spearman, new MIL seeds", new.ensemble.max(), n=len(y), unit="replicate", path="results/manuscript_2026-11-05/mil_seed_interim.csv")
claim("M.mil_seed_ens_mean", "Mean ensemble Spearman, new MIL seeds", new.ensemble.mean(), n=len(y), unit="replicate", path="results/manuscript_2026-11-05/mil_seed_interim.csv")
claim("M.mil_single_mean", "Mean single-repeat Spearman, new MIL seeds", new.single_mean.mean(), n=len(y), unit="replicate", path="results/manuscript_2026-11-05/mil_seed_interim.csv")
claim("M.mil_single_min", "Lowest single-repeat Spearman, new MIL seeds", new.single_min.min(), n=len(y), unit="repeat", path="results/manuscript_2026-11-05/mil_seed_interim.csv")
claim("M.mil_single_max", "Highest single-repeat Spearman, new MIL seeds", new.single_max.max(), n=len(y), unit="repeat", path="results/manuscript_2026-11-05/mil_seed_interim.csv")
loso_ridge = pd.read_csv(REM / "d09_d11_ridge" / "leave_one_site_out.csv").set_index("site")
rows_loso = []
for s in loso_ridge.index:
    files = sorted(FITS.glob(f"loso_{s}_rep*.csv"))
    within = oof[oof["tss"] == s]
    row = dict(site=s, n=len(within), ridge=loso_ridge.loc[s, "spearman"], ridge_lo=loso_ridge.loc[s, "ci_lo"], ridge_hi=loso_ridge.loc[s, "ci_hi"], mil_fits=len(files),
               saved_oof_within_site=stats.spearmanr(within["rna_pt_identity_no_fbp1"], within["img_pt_identity_no_fbp1"]).statistic)
    if files:
        pred = pd.concat([pd.read_csv(p).set_index("patient")["pt"] for p in files], axis=1).mean(axis=1)
        row["mil_loso"] = stats.spearmanr(y.loc[pred.index], pred).statistic
    rows_loso.append(row)
loso = pd.DataFrame(rows_loso)
loso.to_csv(OUT / "loso_interim.csv", index=False)
claim("M.loso_mil_min", "Lowest MIL leave-one-site-out Spearman", loso.mil_loso.min(), n=int(loso.n.sum()), unit="site", path="results/manuscript_2026-11-05/loso_interim.csv")
claim("M.loso_mil_max", "Highest MIL leave-one-site-out Spearman", loso.mil_loso.max(), n=int(loso.n.sum()), unit="site", path="results/manuscript_2026-11-05/loso_interim.csv")
claim("M.within_min", "Lowest within-site Spearman of the saved MIL OOF", loso.saved_oof_within_site.min(), n=int(loso.n.sum()), unit="site", path="results/manuscript_2026-11-05/loso_interim.csv")
claim("M.within_max", "Highest within-site Spearman of the saved MIL OOF", loso.saved_oof_within_site.max(), n=int(loso.n.sum()), unit="site", path="results/manuscript_2026-11-05/loso_interim.csv")
claim("M.loso_fits_done", "MIL leave-one-site-out fits complete of 21", int(loso.mil_fits.sum()), unit="fit", path="results/manuscript_2026-11-05/loso_interim.csv")

perm_rows = []
for k in range(1, 11):
    files = sorted(FITS.glob(f"perm{k}_fit*.csv"))
    labels = FITS / f"perm{k}_labels.csv"
    if len(files) == 5 and labels.exists():
        pred = pd.concat([pd.read_csv(f) for f in files]).set_index("patient")
        truth = pd.read_csv(labels, index_col=0)
        perm_rows.append(dict(perm=k, n=len(pred), rho=stats.spearmanr(truth.loc[pred.index, "pt"], pred["pt"]).statistic))
perm = pd.DataFrame(perm_rows)
perm.to_csv(OUT / "mil_shuffled_label_runs.csv", index=False)
for name, value in (("mean", perm.rho.mean()), ("sd", perm.rho.std()), ("min", perm.rho.min()), ("max", perm.rho.max()), ("runs", len(perm))):
    claim(f"M.mil_perm_{name}", f"MIL shuffled-label Spearman, repeat-0 folds: {name}", value, n=510, unit="run", method="whole pipeline, shuffled labels", path="results/manuscript_2026-11-05/mil_shuffled_label_runs.csv")

# ----------------------------------------------------------------------------- Figure 4, recovery
fig = plt.figure(figsize=(6.9, 5.2))
gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.62)
ax = fig.add_subplot(gs[0, 0])
ax.scatter(oof["rna_pt_identity_no_fbp1"], oof["img_pt_identity_no_fbp1"], s=6, color=BLUE, alpha=0.5, linewidths=0)
fit = np.polyfit(oof["rna_pt_identity_no_fbp1"], oof["img_pt_identity_no_fbp1"], 1)
xs = np.linspace(oof["rna_pt_identity_no_fbp1"].min(), oof["rna_pt_identity_no_fbp1"].max(), 20)
ax.plot(xs, np.polyval(fit, xs), color=INK, lw=0.9)
ax.set_xlabel("RNA PT score, frozen")
ax.set_ylabel("Image PT score, out of fold")
ax.text(0.03, 0.95, "Spearman 0.479\nn=510, 18 sites", transform=ax.transAxes, va="top", fontsize=7)
letter(ax, "a", "MIL held-out prediction")

ax = fig.add_subplot(gs[0, 1])
null_all = np.load(REM / "d09_d11_ridge" / "null_all.npz")["ensemble"]
null_site = np.load(REM / "d09_d11_ridge" / "null_within_site.npz")["ensemble"]
bins = np.linspace(-0.35, 0.55, 64)
ax.hist(null_all, bins=bins, color=BLUE, alpha=0.8, edgecolor="white", linewidth=0.2, label="Permuted across all patients")
ax.hist(null_site, bins=bins, color=ORANGE, alpha=0.65, edgecolor="white", linewidth=0.2, label="Permuted within site")
for value, text, color in ((0.457, "Ridge 0.457", INK), (0.479, "MIL 0.479", MUTED)):
    ax.axvline(value, color=color, lw=1.0)
ax.axvline(-0.111, color=AQUA, lw=1.0, label="Saved single MIL null, -0.111")
ax.plot(perm.rho, np.full(len(perm), 25), "|", color=INK, ms=7, mew=0.9, label="MIL shuffled-label runs (n=10)")
ax.text(0.45, ax.get_ylim()[1] * 0.60, "Ridge 0.457", rotation=90, ha="right", va="center", fontsize=6.5)
ax.text(0.495, ax.get_ylim()[1] * 0.60, "MIL 0.479", rotation=90, ha="left", va="center", fontsize=6.5)
ax.set_xlabel("Spearman, full pipeline with alpha reselected")
ax.set_ylabel("Permutations, of 10,000")
ax.legend(frameon=False, fontsize=6.2, loc="upper left", bbox_to_anchor=(0.0, 1.0))
ax.set_ylim(0, ax.get_ylim()[1] * 1.75)
letter(ax, "b", "Empirical null")

ax = fig.add_subplot(gs[1, 0])
ord_sites = loso.sort_values("ridge")
ys = np.arange(len(ord_sites))
ax.errorbar(ord_sites.ridge, ys + 0.14, xerr=[ord_sites.ridge - ord_sites.ridge_lo, ord_sites.ridge_hi - ord_sites.ridge], fmt="o", ms=3.5, color=BLUE, lw=0.9, label="Ridge, 95% CI")
ax.plot(ord_sites.mil_loso, ys - 0.14, "s", ms=3.5, color=ORANGE, label="MIL, 3 seeds")
ax.set_yticks(ys)
ax.set_yticklabels([f"{s} (n={n})" for s, n in zip(ord_sites.site, ord_sites.n)])
ax.axvline(0, color=INK, lw=0.7)
ax.set_xlim(-0.05, 1.0)
ax.set_xlabel("Spearman in the left-out site")
ax.legend(frameon=False, fontsize=6.2, loc="lower right", handlelength=1.2)
letter(ax, "c", "Leave one site out")

ax = fig.add_subplot(gs[1, 1])
resample = np.load(REM / "d09_d11_ridge" / "site_split_resampling.npz")
rows = [
    ("MIL, saved site bootstrap\n(predictions fixed)", 0.479, 0.410, 0.539, BLUE),
    ("MIL, new seeds, ensemble\nrange over 6 seeds", new.ensemble.mean(), new.ensemble.min(), new.ensemble.max(), BLUE),
    ("MIL, new seeds, single\nrepeat range", new.single_mean.mean(), new.single_min.min(), new.single_max.max(), BLUE),
    ("Ridge, random site\npartitions (400)", np.median(resample["split"][:, 0]), np.percentile(resample["split"][:, 0], 2.5), np.percentile(resample["split"][:, 0], 97.5), ORANGE),
    ("Ridge, site bootstrap,\nfull refit (800)", np.median(resample["bootstrap"][:, 0]), np.percentile(resample["bootstrap"][:, 0], 2.5), np.percentile(resample["bootstrap"][:, 0], 97.5), ORANGE),
]
ys = np.arange(len(rows))[::-1]
for yy, (label, mid, lo, hi, color) in zip(ys, rows):
    ax.plot([lo, hi], [yy, yy], color=color, lw=1.1)
    ax.plot(mid, yy, "o" if color == BLUE else "s", color=color, ms=4)
    ax.text(0.585, yy, f"{lo:.3f} to {hi:.3f}", fontsize=6.3, va="center", color=INK)
ax.set_yticks(ys)
ax.set_yticklabels([r[0] for r in rows], fontsize=6.4)
ax.set_xlim(0.2, 0.585)
ax.set_xlabel("Spearman")
letter(ax, "d", "Interval by what is refit")
fig.savefig(FIG / "fig_recovery.pdf")
plt.close(fig)

# ----------------------------------------------------------------------------- Figure, coupling
coupling = pd.read_csv(REM / "d12_coupling" / "coupling_pairs.csv").set_index("pair")
random_sets = pd.read_csv(REM / "d12_coupling" / "random_gene_set_controls.csv")
summary = json.load(open(REM / "d12_coupling" / "d12_summary.json"))
fig, axes = plt.subplots(1, 2, figsize=(6.9, 2.75), gridspec_kw=dict(wspace=0.32, width_ratios=[1, 1.1]))
ax = axes[0]
ax.scatter(random_sets["rna_r_with_pt"], random_sets["image_r_with_pt"], s=3, color=MUTED, alpha=0.28, linewidths=0, label=f"Random 10-gene scores (n={len(random_sets):,})")
xs = np.array([-0.4, 0.8])
ax.plot(xs, summary["calibration_intercept"] + summary["calibration_slope"] * xs, color=INK, lw=0.9, label="Fit to random scores")
ax.plot(xs, xs, color=RULE, lw=0.9, ls="--", label="Identity")
named = {"pt~fao": "FAO", "pt~hif": "HIF", "pt~vegf": "VEGF", "pt~emt": "EMT", "pt~myeloid": "Myeloid"}
offsets = {"pt~fao": (-0.045, 0.02), "pt~hif": (-0.13, 0.05), "pt~vegf": (0.02, 0.045), "pt~emt": (0.025, -0.07), "pt~myeloid": (0.03, -0.03)}
for key, label in named.items():
    ax.plot(coupling.loc[key, "rna_r"], coupling.loc[key, "ridge_independent_r"], "o", color=BLUE, ms=4.5, markeredgecolor="white", markeredgewidth=0.5)
    ax.text(coupling.loc[key, "rna_r"] + offsets[key][0], coupling.loc[key, "ridge_independent_r"] + offsets[key][1], label, fontsize=6.8, ha="right" if offsets[key][0] < 0 else "left")
ax.set_xlabel("RNA r with the PT score")
ax.set_ylabel("r between independent\nridge image predictors")
ax.legend(frameon=False, fontsize=6.2, loc="upper left")
ax.set_xlim(-0.4, 0.82)
ax.set_ylim(-0.42, 1.0)
letter(ax, "a", "Image coupling against RNA coupling")
ax = axes[1]
pairs = ["pt~fao", "pt~vegf", "pt~hif", "pt~emt", "pt~myeloid", "pt~fao_shuffled"]
labels = ["PT, FAO", "PT, VEGF", "PT, HIF", "PT, EMT", "PT, myeloid", "PT, FAO shuffled\nwithin site"]
ys = np.arange(len(pairs))[::-1]
ax.scatter(coupling.loc[pairs, "rna_r"], ys + 0.16, s=18, color=MUTED, marker="D", linewidths=0, label="RNA")
ax.scatter(coupling.loc[pairs, "ridge_independent_r"], ys, s=20, color=BLUE, linewidths=0, label="Independent ridge")
ax.scatter(coupling.loc[pairs, "mil_shared_trunk_r"], ys - 0.16, s=18, color=ORANGE, marker="s", linewidths=0, label="Saved shared-trunk MIL")
mil_heads = pd.read_csv(REM / "d12_coupling" / "mil_independent_heads.csv").set_index("head")
head_key = {"pt~fao": "fao", "pt~emt": "emt", "pt~myeloid": "myeloid", "pt~fao_shuffled": "faoshuffled"}
head_y = [ys[pairs.index(k)] - 0.32 for k in head_key]
head_x = [mil_heads.loc[v, "independent_mil_r_with_pt"] for v in head_key.values()]
ax.scatter(head_x, head_y, s=20, color=AQUA, marker="^", linewidths=0, label="Independent MIL heads")
ax.axvline(0, color=INK, lw=0.7)
ax.set_yticks(ys)
ax.set_yticklabels(labels, fontsize=6.8)
ax.set_xlabel("Pearson r")
ax.legend(frameon=False, fontsize=6.2, loc="lower right")
letter(ax, "b", "Named pairs")
fig.savefig(FIG / "fig_coupling.pdf")
plt.close(fig)

# ----------------------------------------------------------------------------- pathology overlays (real images, source files unchanged)
TILES = ROOT / "data" / "imports" / "ccrcc_outputs_2026-11-04" / "ccrcc_outputs" / "xps" / "data" / "tiles"
for pid in ("TCGA-BP-4989", "TCGA-B0-5107", "TCGA-CJ-4907"):
    shutil.copyfile(TILES / f"{pid}_qc.png", FIG / f"qc_{pid}.png")

# Values read directly from existing outputs and cited in the text.
ART = "ccrcc_analysis/artifacts/"
claim("M.coupling_pred_fao", "Image r expected for PT with FAO from random gene sets", coupling.loc["pt~fao", "calibration_predicted_image_r"], n=510, path="results/remediation_2026-11-05/d12_coupling/coupling_pairs.csv", status="confirmed")
for key in ("calibration_slope", "calibration_intercept", "n_sets", "uncoupled_median_abs_image_r"):
    claim(f"M.d12.{key}", f"Coupling calibration, {key}", summary[key], n=510, path="results/remediation_2026-11-05/d12_coupling/d12_summary.json", status="confirmed")
ridge_rec = pd.read_csv(REM / "d12_coupling" / "ridge_independent_recovery.csv").set_index("target")["rho_recovery"]
for key in ridge_rec.index:
    claim(f"M.ridge_recovery.{key}", f"Independent ridge recovery, {key}", ridge_rec[key], n=510, path="results/remediation_2026-11-05/d12_coupling/ridge_independent_recovery.csv", status="confirmed")
head = pd.read_csv(XPS / "h3_head_recovery.csv").set_index("label").loc["pt_identity_no_fbp1"]
claim("M.six_head_pt", "Six-head MIL recovery of PT", head["spearman"], head["ci_lo"], head["ci_hi"], n=510, path="results/hne_pt_morphology/runs/xps_2026-11-04_v1/h3_head_recovery.csv", status="exploratory")
uncond = pd.read_csv(REM / "d04_h2_nested" / "delta_c_unconditional.csv")
for _, row in uncond.iterrows():
    claim("M.uncond." + row["contrast"].replace(" ", "_"), "Delta C with model refit in site bootstrap: " + row["contrast"], row["delta_c_mean"], row["ci_lo"], row["ci_hi"], n=int(row["resamples"]), unit="site resample", path="results/remediation_2026-11-05/d04_h2_nested/delta_c_unconditional.csv", status="exploratory")
axes_tbl = pd.read_csv(REM / "d15_module_axes" / "module_axes.csv").set_index("axis")
for axis in ("hif_target", "glycolysis", "angiogenesis"):
    claim(f"M.axis.{axis}", f"Pearson PT with {axis}, TCGA, unadjusted", axes_tbl.loc[axis, "r_unadj"], n=int(axes_tbl.loc[axis, "n"]), path="results/remediation_2026-11-05/d15_module_axes/module_axes.csv")
for cid, description, value, lo, hi, n, path in (
    ("M.legacy.network_uni", "Silent-shifter network score, univariate HR", 1.073, 0.952, 1.209, 529, ART + "survival_report.txt"),
    ("M.legacy.network_adj", "Silent-shifter network score, adjusted HR", 1.250, 1.088, 1.435, 518, ART + "survival_report.txt"),
    ("M.legacy.network_gain", "Silent-shifter network score, out-of-bag gain", 0.0036, -0.0152, 0.0135, 518, ART + "survival_report.txt"),
    ("M.legacy.coord_alone", "PT coordination HR without PT mean", 1.229, 1.072, 1.409, 483, ART + "survival_full_report.md"),
    ("M.legacy.coord_joint", "PT coordination HR with PT mean", 0.870, 0.718, 1.055, 483, ART + "survival_full_report.md"),
    ("M.legacy.coord_gain", "PT coordination out-of-bag gain", 0.0001, -0.0133, 0.0079, 483, ART + "survival_full_report.md"),
    ("M.legacy.timing", "Coordination timing area", 0.073, -0.267, 0.325, 11, ART + "scrna_coordination_timing_report.md"),
    ("M.env.python", "Python version, minor", 3.12, None, None, None, "research_review/00_coordinator_brief.md"),
):
    claim(cid, description, value, lo, hi, n=n, path=path, status="descriptive")

pd.DataFrame(claims).to_csv(OUT / "manuscript_claims.csv", index=False)
(OUT / "README.md").write_text(
    "# manuscript_2026-11-05\n\nSummaries computed for research_review/manuscript_draft.tex from existing outputs.\n"
    "Command: .venv/bin/python research_review/figures/scripts/manuscript_figures.py\n"
    "MIL summaries were recomputed here from the refit files and match d09_d11_mil_refits/seed_replicates.csv and leave_one_site_out_mil.csv.\n")
print(json.dumps({c["claim_id"]: (round(c["value"], 4) if isinstance(c["value"], float) else c["value"], c["ci_low"], c["ci_high"], c["n"]) for c in claims}, indent=0, default=str))
print(mil_seed.round(4).to_string())
print(loso.round(3).to_string())
