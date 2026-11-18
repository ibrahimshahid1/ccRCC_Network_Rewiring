"""D02(a,d) step 2: conditional analyses, linear mixing, bounds, and the pre-specified decision table.
    .venv/bin/python ccrcc_analysis/remediation/d02a_conditional.py
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, OUT_ROOT, XPS, CPTAC, outdir, upsert_claims, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.linear_model import LinearRegression  # noqa: E402
from sklearn.pipeline import make_pipeline  # noqa: E402
from sklearn.preprocessing import SplineTransformer  # noqa: E402

import modules as mod  # noqa: E402
import nephron_index as NI  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
OUT = outdir("d02a_nephron_index")
SCRIPT = Path(__file__)
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
FAO = list(mod.FATTY_ACID_OXIDATION)
MYELOID = list(mod.MYELOID_INFLAMMATION)
RESULTS = OUT / "d02a_conditional_results.csv"
TCGA_COV = ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"]
CPTAC_COV = ["age", "sex_male", "grade_high", "stage_high"]


def z(s):
    s = pd.Series(s, dtype=float)
    return (s - s.mean()) / s.std(ddof=0)


def rank_resid(y, basis):
    return y - basis @ np.linalg.lstsq(basis, y, rcond=None)[0]


def spline_basis(x, n_knots=4):
    x = np.asarray(x, float).reshape(-1, 1)
    basis = SplineTransformer(n_knots=n_knots, degree=3, include_bias=False).fit_transform(stats.rankdata(x).reshape(-1, 1))
    return np.column_stack([np.ones(len(x)), basis])


def partial_corr(a, b, cond, method="spearman"):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if method == "spearman":
        a, b = stats.rankdata(a), stats.rankdata(b)
    basis = spline_basis(cond)
    return float(np.corrcoef(rank_resid(a, basis), rank_resid(b, basis))[0, 1])


def boot_ci(fn, n, B=1000, seed=SEED, groups=None):
    rng = np.random.default_rng(seed)
    out = []
    if groups is None:
        for _ in range(B):
            out.append(fn(rng.integers(0, n, n)))
    else:
        groups = np.asarray(groups)
        sites = np.unique(groups)
        index = {s: np.flatnonzero(groups == s) for s in sites}
        for _ in range(B):
            out.append(fn(np.concatenate([index[s] for s in rng.choice(sites, len(sites))])))
    out = np.asarray(out, float)
    out = out[np.isfinite(out)]
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))


def cox_hr(frame, score, covariates, extra=None, strata=None):
    cols = [score] + covariates + (extra or []) + ["os_time", "os_event"] + ([strata] if strata else [])
    d = frame[cols].dropna().copy()
    d = d[d.os_time > 0]
    d[score] = z(d[score])
    model = CoxPHFitter().fit(d, "os_time", "os_event", strata=[strata] if strata else None)
    row = model.summary.loc[score]
    return dict(coef=float(row["coef"]), hr=float(np.exp(row["coef"])), lo=float(np.exp(row["coef lower 95%"])),
                hi=float(np.exp(row["coef upper 95%"])), p=float(row["p"]), n=len(d), events=int(d.os_event.sum()), c=float(model.concordance_index_))


def oob_r2(x, y, B=500, seed=SEED):
    """Out-of-bag R2 of a cubic spline in x, with percentile interval."""
    x, y = np.asarray(x, float).reshape(-1, 1), np.asarray(y, float)
    rng = np.random.default_rng(seed)
    n, values, preds, counts = len(y), [], np.zeros(len(y)), np.zeros(len(y))
    for _ in range(B):
        idx = rng.integers(0, n, n)
        oob = np.setdiff1d(np.arange(n), idx)
        model = make_pipeline(SplineTransformer(n_knots=4, degree=3, include_bias=False), LinearRegression()).fit(x[idx], y[idx])
        pred = model.predict(x[oob])
        values.append(1 - ((y[oob] - pred) ** 2).sum() / ((y[oob] - y[idx].mean()) ** 2).sum())
        preds[oob] += pred
        counts[oob] += 1
    keep = counts > 0
    point = 1 - ((y[keep] - preds[keep] / counts[keep]) ** 2).sum() / ((y[keep] - y[keep].mean()) ** 2).sum()
    return float(point), float(np.percentile(values, 2.5)), float(np.percentile(values, 97.5))


def assemble_tcga():
    cohort = NI.load_cohort("TCGA")
    survival = pd.read_csv(ART / "survival_full_table.csv", index_col=0)
    frozen = pd.read_csv(XPS.parents[1] / "pt_morphology_labels.csv", index_col=0)
    table = frozen[["pt_identity_no_fbp1", "fatty_acid_oxidation", "myeloid_inflammation"]].rename(
        columns={"pt_identity_no_fbp1": "pt", "fatty_acid_oxidation": "fao", "myeloid_inflammation": "myeloid"})
    table = table.join(survival[TCGA_COV + ["os_time", "os_event"]])
    return cohort, table


def assemble_cptac():
    cohort = NI.load_cohort("CPTAC")
    import cptac_external as CE
    clin = CE.clinical()
    tumor_log = cohort["tumor_log"]
    table = pd.DataFrame(dict(pt=mod.module_score(tumor_log, PT), fao=mod.module_score(tumor_log, FAO),
                              myeloid=mod.module_score(tumor_log, MYELOID)))
    raw = cohort["tumor_tpm"]  # kept for reference; the repo's linear score uses the unnormalized file
    from cptac_io import load_omic
    linear, _ = load_omic("transcriptomics.csv", PT, rna_scale="linear")
    table["pt_repo_linear"] = CE.score(linear, PT).reindex(table.index)
    table = table.join(clin)
    return cohort, table


def per_normal_ratio(cohort, genes, pt, normal_nephron, background):
    """PT-to-nephron ratio across individual adjacent normals, relative to the median-anchor ratio."""
    nt = cohort["normal_tpm"]
    f_j = NI.f_hat_median(nt, normal_nephron, background)
    n_pt = nt[pt].median(0)
    pt_j = nt[pt].div(n_pt).median(axis=1)
    ratio = pt_j / f_j.replace(0, np.nan)
    return pd.DataFrame(dict(f_relative=f_j, pt_relative=pt_j, ratio=ratio))


def run_cohort(name, cohort, table, covariates, rng, image=None):
    rows = []
    def add(analysis, estimate, lo=np.nan, hi=np.nan, n=np.nan, events=np.nan, note=""):
        rows.append(dict(cohort=name, analysis=analysis, estimate=estimate, ci_lo=lo, ci_hi=hi, n=n, events=events, note=note))

    genes = NI.all_frozen_genes()
    segments = NI.frozen_genes()
    tt, nt, tl, nl = cohort["tumor_tpm"], cohort["normal_tpm"], cohort["tumor_log"], cohort["normal_log"]
    table = table.loc[[i for i in table.index if i in tt.index]].copy()
    tt, tl = tt.loc[table.index], tl.loc[table.index]
    table["I_log"] = NI.z_index(tl, genes)
    normal_nephron, background = NI.anchors(tt, nt, genes)
    table["f_hat"] = NI.f_hat_median(tt, normal_nephron, background)
    table["f_pooled"] = NI.f_hat_pooled(tt, normal_nephron, background)
    for segment, members in segments.items():
        table[f"sub_{segment}"] = NI.z_index(tl, members)
    # Sanity: repository scale in CPTAC.
    add("n_tumors", float(len(table)), n=len(table))
    add("f_hat median", float(table.f_hat.median()), n=len(table), note="median-ratio estimator")
    add("f_hat p90", float(table.f_hat.quantile(.9)), n=len(table))
    add("f_hat p95", float(table.f_hat.quantile(.95)), n=len(table))
    add("f_hat max", float(table.f_hat.max()), n=len(table))
    add("share of tumors f_hat >= 0.05", float((table.f_hat >= 0.05).mean()), n=len(table))
    add("share of tumors f_hat >= 0.10", float((table.f_hat >= 0.10).mean()), n=len(table))

    # (1) Variance of PT explained by the index.
    n = len(table)
    pt, I_log = table.pt.to_numpy(float), table.I_log.to_numpy(float)
    rho = stats.spearmanr(pt, I_log).statistic
    lo, hi = boot_ci(lambda i: stats.spearmanr(pt[i], I_log[i]).statistic, n, seed=SEED + 1)
    add("Spearman PT vs I_log", float(rho), lo, hi, n)
    r2, r2_lo, r2_hi = oob_r2(I_log, pt)
    add("OOB spline R2 PT on I_log", r2, r2_lo, r2_hi, n)
    r2f, r2f_lo, r2f_hi = oob_r2(np.log10(table.f_hat.to_numpy() + 1e-4), pt)
    add("OOB spline R2 PT on log10 f_hat", r2f, r2f_lo, r2f_hi, n)
    for segment in segments:
        add(f"Spearman PT vs sub_{segment}", float(stats.spearmanr(pt, table[f"sub_{segment}"]).statistic), n=n)
    sub_cols = [f"sub_{s}" for s in segments]
    X = table[sub_cols].to_numpy(float)
    linear_r2 = 1 - ((pt - LinearRegression().fit(X, pt).predict(X)) ** 2).sum() / ((pt - pt.mean()) ** 2).sum()
    add("In-sample R2 PT on five segment sub-indices", float(linear_r2), n=n)

    # (2) Low-index strata.
    low = table.I_log <= table.I_log.median()
    q1 = table.I_log <= table.I_log.quantile(.25)
    add("SD PT, all tumors", float(table.pt.std()), n=n)
    add("SD PT, lowest-index half", float(table.loc[low, "pt"].std()), n=int(low.sum()))
    add("SD PT, lowest-index quartile", float(table.loc[q1, "pt"].std()), n=int(q1.sum()))
    add("SD ratio PT, low half over all", float(table.loc[low, "pt"].std() / table.pt.std()), *boot_ci(
        lambda i: pd.Series(pt[i])[I_log[i] <= np.median(I_log[i])].std() / pt[i].std(), n, seed=SEED + 2), n=int(low.sum()))
    add("Mean PT, high minus low index half (SD units)", float((table.loc[~low, "pt"].mean() - table.loc[low, "pt"].mean()) / table.pt.std()), n=n)

    # (3) Linear mixing model and attribution.
    ratio_table = per_normal_ratio(cohort, genes, PT, normal_nephron, background)
    ratio_table.to_csv(OUT / f"per_normal_pt_nephron_ratio_{name}.csv")
    q = ratio_table.ratio.dropna().quantile([.05, .5, .95])
    add("Normal PT:nephron ratio p05", float(q[.05]), n=len(ratio_table))
    add("Normal PT:nephron ratio p50", float(q[.5]), n=len(ratio_table))
    add("Normal PT:nephron ratio p95", float(q[.95]), n=len(ratio_table))
    cortex = float(q[.95])
    n_pt = nt[PT].median(0)
    attribution = {}
    for anchor, scale in (("median", 1.0), ("cortex_rich", cortex)):
        fraction = (table.f_hat * scale).clip(upper=0.95)
        share_g = (fraction.to_numpy()[:, None] * n_pt.to_numpy()[None, :]) / tt[PT].to_numpy().clip(min=1e-3)
        share_g = np.minimum(share_g, 1.0)
        share_t = share_g.mean(axis=1)
        pooled_share = np.minimum((fraction.to_numpy() * n_pt.sum()) / tt[PT].sum(axis=1).to_numpy().clip(min=1e-3), 1.0)
        attribution[anchor] = (share_t, pooled_share)
        table[f"attr_share_{anchor}"] = share_t
        add(f"Attributable PT share, mean of genes, {anchor} anchor, median tumor", float(np.median(share_t)), n=n)
        add(f"Attributable PT share, mean of genes, {anchor} anchor, p90 tumor", float(np.quantile(share_t, .9)), n=n)
        add(f"Attributable PT share, pooled TPM, {anchor} anchor, median tumor", float(np.median(pooled_share)), n=n)
        add(f"Attributable PT share, pooled TPM, {anchor} anchor, p90 tumor", float(np.quantile(pooled_share, .9)), n=n)
        add(f"Share of tumors with attributable PT above 0.5, {anchor} anchor", float((share_t > 0.5).mean()), n=n)
        corrected_pt = NI.subtract_benign(tt[PT], n_pt * 1.0, fraction)
        n_fao = nt[FAO].median(0)
        corrected_fao = NI.subtract_benign(tt[FAO], n_fao, fraction)
        n_my = nt[MYELOID].median(0)
        corrected_my = NI.subtract_benign(tt[MYELOID], n_my, fraction)
        table[f"pt_corrected_{anchor}"] = mod.module_score(np.log2(corrected_pt + 1), PT)
        table[f"fao_corrected_{anchor}"] = mod.module_score(np.log2(corrected_fao + 1), FAO)
        table[f"myeloid_corrected_{anchor}"] = mod.module_score(np.log2(corrected_my + 1), MYELOID)
        pc = table[f"pt_corrected_{anchor}"].to_numpy(float)
        add(f"Pearson PT vs corrected PT, {anchor} anchor", float(np.corrcoef(pt, pc)[0, 1]), n=n)
        add(f"SD corrected PT over SD raw, {anchor} anchor (log-z units)",
            float(np.log2(corrected_pt + 1).mean(axis=1).std() / np.log2(tt[PT] + 1).mean(axis=1).std()), n=n)
        add(f"Pearson corrected PT vs corrected FAO, {anchor} anchor", float(np.corrcoef(pc, table[f"fao_corrected_{anchor}"])[0, 1]), n=n)
        add(f"Pearson corrected PT vs corrected myeloid, {anchor} anchor", float(np.corrcoef(pc, table[f"myeloid_corrected_{anchor}"])[0, 1]), n=n)
        add(f"Spearman corrected PT vs I_log, {anchor} anchor", float(stats.spearmanr(pc, I_log).statistic), n=n)

    # (4) Survival.
    if table.os_event.notna().any():
        base = cox_hr(table, "pt", covariates)
        add("HR PT adjusted", base["hr"], base["lo"], base["hi"], base["n"], base["events"], note=f"C={base['c']:.3f}")
        withidx = cox_hr(table, "pt", covariates, ["I_log"])
        add("HR PT adjusted + I_log", withidx["hr"], withidx["lo"], withidx["hi"], withidx["n"], withidx["events"], note=f"C={withidx['c']:.3f}")
        spline = table.copy()
        basis = SplineTransformer(n_knots=4, degree=3, include_bias=False).fit_transform(spline[["I_log"]])
        u, s_, _ = np.linalg.svd(basis - basis.mean(0), full_matrices=False)
        basis = u[:, s_ > s_.max() * 1e-10]
        extra = []
        for i in range(basis.shape[1]):
            spline[f"s{i}"] = basis[:, i] * np.sqrt(len(spline))
            extra.append(f"s{i}")
        withspline = cox_hr(spline, "pt", covariates, extra)
        add("HR PT adjusted + spline I_log", withspline["hr"], withspline["lo"], withspline["hi"], withspline["n"], withspline["events"])
        table["log_f"] = np.log10(table.f_hat + 1e-4)
        withf = cox_hr(table, "pt", covariates, ["log_f"])
        add("HR PT adjusted + log10 f_hat", withf["hr"], withf["lo"], withf["hi"], withf["n"], withf["events"])
        index_alone = cox_hr(table, "I_log", covariates)
        add("HR I_log adjusted, without PT", index_alone["hr"], index_alone["lo"], index_alone["hi"], index_alone["n"], index_alone["events"])
        index_given = cox_hr(table, "I_log", covariates, ["pt"])
        add("HR I_log adjusted + PT", index_given["hr"], index_given["lo"], index_given["hi"], index_given["n"], index_given["events"])
        attenuation = 1 - withidx["coef"] / base["coef"]
        d = table[["pt", "I_log"] + covariates + ["os_time", "os_event"]].dropna()
        d = d[d.os_time > 0]
        def attn(i):
            try:
                part = d.iloc[i]
                b = cox_hr(part, "pt", covariates)["coef"]
                f = cox_hr(part, "pt", covariates, ["I_log"])["coef"]
                return 1 - f / b
            except Exception:
                return np.nan
        add("Log-HR attenuation by I_log (fraction)", float(attenuation), *boot_ci(attn, len(d), B=300, seed=SEED + 3), n=len(d), events=int(d.os_event.sum()))
        for anchor in ("median", "cortex_rich"):
            corrected = cox_hr(table, f"pt_corrected_{anchor}", covariates)
            add(f"HR corrected PT adjusted, {anchor} anchor", corrected["hr"], corrected["lo"], corrected["hi"], corrected["n"], corrected["events"])
        lowframe = table[low]
        try:
            low_cox = cox_hr(lowframe, "pt", covariates)
            add("HR PT adjusted, lowest-index half", low_cox["hr"], low_cox["lo"], low_cox["hi"], low_cox["n"], low_cox["events"])
        except Exception as exc:
            add("HR PT adjusted, lowest-index half", np.nan, note=str(exc))
        try:
            high_cox = cox_hr(table[~low], "pt", covariates)
            add("HR PT adjusted, highest-index half", high_cox["hr"], high_cox["lo"], high_cox["hi"], high_cox["n"], high_cox["events"])
        except Exception as exc:
            add("HR PT adjusted, highest-index half", np.nan, note=str(exc))
        # Stage stratified in case of PH violation.
        if "purity_absolute" in covariates:
            strat = cox_hr(table, "pt", [c for c in covariates if c != "stage_high"], ["I_log"], strata="stage_high")
            add("HR PT, stage stratified + I_log", strat["hr"], strat["lo"], strat["hi"], strat["n"], strat["events"])

    # (5) Couplings.
    for label, column in (("FAO", "fao"), ("myeloid", "myeloid")):
        other = table[column].to_numpy(float)
        r = float(np.corrcoef(pt, other)[0, 1])
        add(f"Pearson PT vs {label}", r, *boot_ci(lambda i: np.corrcoef(pt[i], other[i])[0, 1], n, seed=SEED + 4), n=n)
        pr = partial_corr(pt, other, I_log, method="pearson")
        add(f"Partial Pearson PT vs {label} given I_log spline", pr, *boot_ci(
            lambda i: partial_corr(pt[i], other[i], I_log[i], method="pearson"), n, B=500, seed=SEED + 5), n=n)
        low_mask = low.to_numpy()
        add(f"Pearson PT vs {label}, lowest-index half", float(np.corrcoef(pt[low_mask], other[low_mask])[0, 1]), n=int(low_mask.sum()))
        q1_mask = q1.to_numpy()
        add(f"Pearson PT vs {label}, lowest-index quartile", float(np.corrcoef(pt[q1_mask], other[q1_mask])[0, 1]), n=int(q1_mask.sum()))

    # (6) Image recovery, TCGA only, conditional on saved out-of-fold predictions.
    if image is not None:
        m = table.join(image[["img_pt_identity_no_fbp1", "tss"]], how="inner")
        a, b, cond = m.pt.to_numpy(float), m.img_pt_identity_no_fbp1.to_numpy(float), m.I_log.to_numpy(float)
        sites = m.tss.to_numpy()
        n_img = len(m)
        add("Spearman image vs RNA PT", float(stats.spearmanr(a, b).statistic),
            *boot_ci(lambda i: stats.spearmanr(a[i], b[i]).statistic, n_img, groups=sites, seed=SEED + 6), n=n_img)
        add("Partial Spearman image vs RNA PT given I_log", partial_corr(a, b, cond),
            *boot_ci(lambda i: partial_corr(a[i], b[i], cond[i]), n_img, groups=sites, B=500, seed=SEED + 7), n=n_img)
        lowm = m.I_log <= m.I_log.median()
        la, lb = a[lowm.to_numpy()], b[lowm.to_numpy()]
        add("Spearman image vs RNA PT, lowest-index half", float(stats.spearmanr(la, lb).statistic),
            *boot_ci(lambda i: stats.spearmanr(la[i], lb[i]).statistic, len(la), groups=sites[lowm.to_numpy()], seed=SEED + 8), n=len(la))
        ha, hb = a[~lowm.to_numpy()], b[~lowm.to_numpy()]
        add("Spearman image vs RNA PT, highest-index half", float(stats.spearmanr(ha, hb).statistic),
            *boot_ci(lambda i: stats.spearmanr(ha[i], hb[i]).statistic, len(ha), groups=sites[~lowm.to_numpy()], seed=SEED + 9), n=len(ha))
        add("Spearman image PT vs I_log", float(stats.spearmanr(b, cond).statistic),
            *boot_ci(lambda i: stats.spearmanr(b[i], cond[i]).statistic, n_img, groups=sites, seed=SEED + 10), n=n_img)
        for anchor in ("median", "cortex_rich"):
            c = m[f"pt_corrected_{anchor}"].to_numpy(float)
            add(f"Spearman image vs corrected RNA PT, {anchor} anchor", float(stats.spearmanr(c, b).statistic),
                *boot_ci(lambda i: stats.spearmanr(c[i], b[i]).statistic, n_img, groups=sites, seed=SEED + 11), n=n_img)

    # (7) Semi-synthetic detectability: add known admixture on top of the observed tumors.
    union = PT + [g for g in genes if g not in PT]
    tumor_values = tt[union].to_numpy()
    normal_values = nt[union].to_numpy()
    mean, sd = tl[union].mean(0).to_numpy(), tl[union].std(0).to_numpy() + 1e-9
    pt_idx = [union.index(g) for g in PT]
    gene_idx = [union.index(g) for g in genes]
    semi = []
    for sigma in (0.005, 0.01, 0.02, 0.05, 0.11):
        spear, r2s, share = [], [], []
        for _ in range(200):
            f = np.minimum(np.abs(rng.normal(0, sigma, len(tumor_values))), 0.6)
            j = rng.integers(0, len(normal_values), len(tumor_values))
            mixed = f[:, None] * normal_values[j] + (1 - f[:, None]) * tumor_values
            logged = (np.log2(mixed + 1) - mean) / sd
            s_pt = logged[:, pt_idx].mean(1)
            s_idx = logged[:, gene_idx].mean(1)
            spear.append(stats.spearmanr(s_pt, s_idx).statistic)
            r2s.append(np.corrcoef(s_pt, s_idx)[0, 1] ** 2)
            share.append(np.corrcoef(s_pt, f)[0, 1] ** 2)
        semi.append(dict(cohort=name, added_f_half_normal_sigma=sigma, spearman_pt_index=float(np.mean(spear)),
                         r2_pt_index=float(np.mean(r2s)), r2_pt_on_true_added_f=float(np.mean(share))))

    # (8) Linear bound.
    bound = []
    pt_ratio = tt[PT].div(n_pt)
    for gene in PT:
        bound.append(dict(cohort=name, gene=gene, normal_median_tpm=float(n_pt[gene]), tumor_median_tpm=float(tt[gene].median()),
                          tumor_over_normal=float(tt[gene].median() / n_pt[gene]), tumor_sd_tpm=float(tt[gene].std()),
                          f_if_all_sd_admixture=float(tt[gene].std() / n_pt[gene]),
                          f_if_all_median_admixture=float(tt[gene].median() / n_pt[gene])))
    bound = pd.DataFrame(bound)
    add("Bound: f needed if all PT SD were admixture, median over genes", float(bound.f_if_all_sd_admixture.median()), n=n)
    add("Bound: f needed if all PT SD were admixture, min over genes", float(bound.f_if_all_sd_admixture.min()), n=n)
    add("Bound: f needed if all PT SD were admixture, max over genes", float(bound.f_if_all_sd_admixture.max()), n=n)
    add("Bound: median tumor over normal TPM ratio, max over PT genes", float(bound.tumor_over_normal.max()), n=n)
    add("Bound: median tumor over normal TPM ratio, min over PT genes", float(bound.tumor_over_normal.min()), n=n)
    add("Bound: fold spread of tumor-over-normal ratio among PT genes", float(bound.tumor_over_normal.max() / bound.tumor_over_normal.min()), n=n)
    needed = pt_ratio.median(axis=1)
    upper = tt[genes].div(normal_nephron).quantile(0.25, axis=1)
    add("Non-negativity: f needed for PT (median PT gene ratio), median tumor", float(needed.median()), n=n)
    add("Non-negativity: f upper bound from 25th pct of nephron gene ratios, median tumor", float(upper.median()), n=n)
    add("Non-negativity: share of tumors where PT level exceeds nephron upper bound", float((needed > upper).mean()), n=n)
    add("Non-negativity: share of tumors where PT level exceeds cortex-rich nephron upper bound", float((needed > upper * cortex).mean()), n=n)

    # Fingerprint: direction of tumor-to-tumor PT variance relative to pure admixture.
    M = pt_ratio.to_numpy()
    centered = M - M.mean(0)
    u, s_, vt = np.linalg.svd(centered, full_matrices=False)
    uniform = np.ones(len(PT)) / np.sqrt(len(PT))
    cosine = float(abs(vt[0] @ uniform))
    share = float(s_[0] ** 2 / (s_ ** 2).sum())
    def cos_fn(i):
        c = M[i] - M[i].mean(0)
        return abs(np.linalg.svd(c, full_matrices=False)[2][0] @ uniform)
    add("Fingerprint cosine PC1 with uniform direction", cosine, *boot_ci(cos_fn, n, B=300, seed=SEED + 12), n=n)
    add("Fingerprint PC1 variance share", share, n=n)
    pc1 = pd.Series(vt[0], index=PT)
    pc1 = pc1 * np.sign(pc1.sum())
    # Positive control: same statistic on simulated pure admixture on top of the lowest-index tumors.
    lowest = tt[PT].loc[table.I_log <= table.I_log.quantile(.25)].to_numpy()
    control = []
    for _ in range(200):
        f = np.minimum(np.abs(rng.normal(0, 0.11, n)), 0.6)
        i = rng.integers(0, len(lowest), n)
        j = rng.integers(0, len(normal_values), n)
        mixed = f[:, None] * nt[PT].to_numpy()[j] + (1 - f[:, None]) * lowest[i]
        ratio = mixed / n_pt.to_numpy()
        vt_c = np.linalg.svd(ratio - ratio.mean(0), full_matrices=False)[2]
        control.append(abs(vt_c[0] @ uniform))
    add("Fingerprint cosine under simulated pure admixture (positive control, SD 0.11)", float(np.mean(control)), *np.percentile(control, [2.5, 97.5]), n=n)
    bound = bound.assign(pc1_loading=pc1.reindex(bound.gene).values)
    # Log-scale comparison to the audit's first-order bound.
    pt_tumor_log = mod.module_score(tl, PT)
    pt_normal_log = ((nl[PT] - tl[PT].mean(0)) / tl[PT].std(0)).mean(axis=1)
    add("PT score: normals above tumors, tumor-score SD units (log2 TPM)", float((pt_normal_log.mean() - pt_tumor_log.mean()) / pt_tumor_log.std()), n=len(nl))
    add("First-order bound on log scale: tumor PT SD over normal shift", float(pt_tumor_log.std() / (pt_normal_log.mean() - pt_tumor_log.mean())), n=n)

    # ---------- Post hoc amendment (AMENDMENT_2026-11-05_D02.md) ----------
    cortical = NI.cortical_normals(nt)
    add("AMEND n cortical normals", float(len(cortical)), n=len(nt))
    n_ctx = nt.loc[cortical, genes].median(0)
    bg_ctx = np.minimum(tt[genes].quantile(0.05), n_ctx * 0.5)
    table["f_cons"] = NI.f_consensus(tt, n_ctx, bg_ctx, segments)
    table["flag_non_ccrcc_phenotype"] = NI.phenotype_flag(tt)
    add("AMEND flagged non-ccRCC phenotype, count", float(table.flag_non_ccrcc_phenotype.sum()), n=n)
    add("AMEND flagged non-ccRCC phenotype, mean PT", float(table.loc[table.flag_non_ccrcc_phenotype, "pt"].mean()), n=int(table.flag_non_ccrcc_phenotype.sum()))
    add("AMEND unflagged mean PT", float(table.loc[~table.flag_non_ccrcc_phenotype, "pt"].mean()), n=int((~table.flag_non_ccrcc_phenotype).sum()))
    for level in (.5, .9, .95, .99):
        add(f"AMEND f_cons p{int(level*100)}", float(table.f_cons.quantile(level)), n=n)
    add("AMEND f_cons max", float(table.f_cons.max()), n=n)
    for cut in (0.01, 0.02, 0.05, 0.10):
        add(f"AMEND share of tumors f_cons >= {cut}", float((table.f_cons >= cut).mean()), n=n)
    add("AMEND Spearman f_hat vs f_cons", float(stats.spearmanr(table.f_hat, table.f_cons).statistic), n=n)
    logcons = np.log10(table.f_cons.to_numpy(float) + 1e-4)
    rho = stats.spearmanr(pt, logcons).statistic
    add("AMEND Spearman PT vs f_cons", float(rho), *boot_ci(lambda i: stats.spearmanr(pt[i], logcons[i]).statistic, n, seed=SEED + 20), n=n)
    rr = oob_r2(stats.rankdata(I_log), pt)
    add("AMEND OOB spline R2 PT on rank I_log", *rr, n=n)
    rr = oob_r2(stats.rankdata(logcons), pt)
    add("AMEND OOB spline R2 PT on rank f_cons", *rr, n=n)
    pt_ctx = nt.loc[cortical, PT].median(0)
    pt_all_ctx = pt_ctx
    # Attribution under the cortical anchor, with both f estimators.
    for label, fraction in (("f_hat_prespec", table.f_hat), ("f_cons", table.f_cons)):
        fraction = fraction.clip(upper=0.95)
        share_g = (fraction.to_numpy()[:, None] * pt_ctx.to_numpy()[None, :]) / tt[PT].to_numpy().clip(min=1e-3)
        share_g = np.minimum(share_g, 1.0)
        share_t = share_g.mean(axis=1)
        pooled = np.minimum((fraction.to_numpy() * pt_ctx.sum()) / tt[PT].sum(axis=1).to_numpy().clip(min=1e-3), 1.0)
        table[f"attr_share_cortical_{label}"] = share_t
        add(f"AMEND attributable PT share, mean of genes, cortical anchor, {label}, median tumor", float(np.median(share_t)), n=n)
        add(f"AMEND attributable PT share, mean of genes, cortical anchor, {label}, p90 tumor", float(np.quantile(share_t, .9)), n=n)
        add(f"AMEND attributable PT share, pooled TPM, cortical anchor, {label}, median tumor", float(np.median(pooled)), n=n)
        add(f"AMEND attributable PT share, pooled TPM, cortical anchor, {label}, p90 tumor", float(np.quantile(pooled, .9)), n=n)
        add(f"AMEND share of tumors with attributable PT above 0.5, cortical anchor, {label}", float((share_t > 0.5).mean()), n=n)
        corrected = NI.subtract_benign(tt[PT], pt_ctx, fraction)
        column = f"pt_corrected_ctx_{label}"
        table[column] = mod.module_score(np.log2(corrected + 1), PT)
        add(f"AMEND Pearson PT vs corrected PT, cortical anchor, {label}", float(np.corrcoef(pt, table[column])[0, 1]), n=n)
        cfao = NI.subtract_benign(tt[FAO], nt.loc[cortical, FAO].median(0), fraction)
        cmye = NI.subtract_benign(tt[MYELOID], nt.loc[cortical, MYELOID].median(0), fraction)
        add(f"AMEND Pearson corrected PT vs corrected FAO, cortical anchor, {label}", float(np.corrcoef(table[column], mod.module_score(np.log2(cfao + 1), FAO))[0, 1]), n=n)
        add(f"AMEND Pearson corrected PT vs corrected myeloid, cortical anchor, {label}", float(np.corrcoef(table[column], mod.module_score(np.log2(cmye + 1), MYELOID))[0, 1]), n=n)
        if table.os_event.notna().any():
            c = cox_hr(table, column, covariates)
            add(f"AMEND HR corrected PT adjusted, cortical anchor, {label}", c["hr"], c["lo"], c["hi"], c["n"], c["events"])
    # Low-admixture subset and phenotype sensitivity.
    subsets = {"f_cons < 0.01": table.f_cons < 0.01,
               "phenotype flag excluded": ~table.flag_non_ccrcc_phenotype,
               "f_cons < 0.01 and phenotype flag excluded": (table.f_cons < 0.01) & ~table.flag_non_ccrcc_phenotype}
    for label, mask in subsets.items():
        part = table[mask]
        add(f"AMEND subset n, {label}", float(mask.sum()), n=n)
        add(f"AMEND SD PT, {label}", float(part.pt.std()), n=int(mask.sum()))
        add(f"AMEND Pearson PT vs FAO, {label}", float(np.corrcoef(part.pt, part.fao)[0, 1]), n=int(mask.sum()))
        add(f"AMEND Pearson PT vs myeloid, {label}", float(np.corrcoef(part.pt, part.myeloid)[0, 1]), n=int(mask.sum()))
        if table.os_event.notna().any():
            try:
                c = cox_hr(part, "pt", covariates)
                add(f"AMEND HR PT adjusted, {label}", c["hr"], c["lo"], c["hi"], c["n"], c["events"])
            except Exception as exc:
                add(f"AMEND HR PT adjusted, {label}", np.nan, note=str(exc)[:100])
        if image is not None:
            m = part.join(image[["img_pt_identity_no_fbp1", "tss"]], how="inner")
            a_, b_, s_ = m.pt.to_numpy(float), m.img_pt_identity_no_fbp1.to_numpy(float), m.tss.to_numpy()
            add(f"AMEND Spearman image vs RNA PT, {label}", float(stats.spearmanr(a_, b_).statistic),
                *boot_ci(lambda i: stats.spearmanr(a_[i], b_[i]).statistic, len(m), groups=s_, seed=SEED + 21), n=len(m))
    # Gene-level attribution under the cortical anchor.
    fc = table.f_cons.clip(upper=0.95)
    gene_rows = []
    low_f = table.f_cons < 0.01
    for gene in PT:
        benign_term = fc * pt_ctx[gene]
        gene_rows.append(dict(cohort=name, gene=gene, cortical_normal_tpm=float(pt_ctx[gene]), all_normal_median_tpm=float(n_pt[gene]),
                              tumor_median_tpm=float(tt[gene].median()), tumor_over_cortical=float(tt[gene].median() / pt_ctx[gene]),
                              tumor_median_low_f=float(tt.loc[low_f, gene].median()),
                              low_f_over_cortical=float(tt.loc[low_f, gene].median() / pt_ctx[gene]),
                              spearman_with_I_log=float(stats.spearmanr(tt[gene], I_log).statistic),
                              spearman_with_f_cons=float(stats.spearmanr(tt[gene], logcons).statistic),
                              median_share_attributable=float(np.median(np.minimum(benign_term / tt[gene].clip(lower=1e-3), 1))),
                              p90_share_attributable=float(np.quantile(np.minimum(benign_term / tt[gene].clip(lower=1e-3), 1), .9)),
                              f_if_all_sd_admixture_cortical=float(tt[gene].std() / pt_ctx[gene])))
    gene_table = pd.DataFrame(gene_rows)
    needed_ctx = tt[PT].div(pt_ctx).median(axis=1)
    upper_ctx = tt[genes].div(n_ctx).quantile(0.25, axis=1)
    add("AMEND Non-negativity: f needed for PT, cortical anchor, median tumor", float(needed_ctx.median()), n=n)
    add("AMEND Non-negativity: f upper bound nephron 25th pct, cortical anchor, median tumor", float(upper_ctx.median()), n=n)
    add("AMEND Non-negativity: share of tumors where PT exceeds nephron upper bound, cortical anchor", float((needed_ctx > upper_ctx).mean()), n=n)
    pt_normal_ctx = ((nl.loc[cortical, PT] - tl[PT].mean(0)) / tl[PT].std(0)).mean(axis=1)
    add("AMEND PT score: cortical normals above tumors, tumor-score SD units", float((pt_normal_ctx.mean() - pt_tumor_log.mean()) / pt_tumor_log.std()), n=len(cortical))
    add("AMEND share of tumors with PT score above median cortical normal", float((pt_tumor_log > pt_normal_ctx.median()).mean()), n=n)

    # Admixture-world simulation.
    pt_arr = tl[PT].to_numpy()
    observed_s = pt_arr.mean(1)
    low_pt_ref = pt_arr[observed_s <= np.quantile(observed_s, .25)].mean(0)
    deviations = pt_arr - pt_arr.mean(0)
    low_neph = tt.loc[table.f_cons < 0.01, genes].to_numpy()
    N_pt = nt.loc[cortical, PT].to_numpy()
    N_neph = nt.loc[cortical, genes].to_numpy()
    neph_mean, neph_sd = tl[genes].mean(0).to_numpy(), tl[genes].std(0).to_numpy() + 1e-9
    world = []
    for lam in (0.0, 0.25, 0.5, 0.75, 0.9, 1.0):
        for sigma in (0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.11, 0.15, 0.2, 0.3, 0.4):
            sd_s, share, spear, spear_f = [], [], [], []
            for _ in range(60):
                i = rng.integers(0, len(pt_arr), n)
                k = rng.integers(0, len(low_neph), n)
                j = rng.integers(0, len(N_pt), n)
                f = np.minimum(np.abs(rng.normal(0, sigma, n)), 0.7)
                intrinsic = np.maximum(2 ** (low_pt_ref + lam * (pt_arr[i] - low_pt_ref)) - 1, 0)
                mixed_pt = f[:, None] * N_pt[j] + (1 - f[:, None]) * intrinsic
                mixed_neph = f[:, None] * N_neph[j] + (1 - f[:, None]) * low_neph[k]
                s = np.log2(mixed_pt + 1).mean(1)
                index = ((np.log2(mixed_neph + 1) - neph_mean) / neph_sd).mean(1)
                sd_s.append(s.std())
                share.append(np.corrcoef(s, f)[0, 1] ** 2)
                spear.append(stats.spearmanr(s, index).statistic)
            world.append(dict(cohort=name, lam=lam, sigma=sigma, sd_score=float(np.mean(sd_s)),
                              share_of_pt_variance_from_f=float(np.mean(share)), spearman_pt_index=float(np.mean(spear))))
    world = pd.DataFrame(world)
    world["observed_sd_score"] = float(observed_s.std())
    world.to_csv(OUT / f"admixture_world_{name}.csv", index=False)
    matched = world.assign(gap=(world.sd_score - world.observed_sd_score).abs()).sort_values("gap").groupby("lam").head(1).sort_values("lam")
    matched.to_csv(OUT / f"admixture_world_matched_{name}.csv", index=False)
    gene_table.to_csv(OUT / f"pt_gene_attribution_{name}.csv", index=False)
    return table, pd.DataFrame(rows), pd.DataFrame(semi), bound


def main():
    rng = np.random.default_rng(SEED)
    image = pd.read_csv(XPS / "oof_abmil.csv", index_col=0)
    all_rows, all_semi, all_bound = [], [], []
    tables = {}
    for name, assemble, covariates, img in (("TCGA", assemble_tcga, TCGA_COV, image), ("CPTAC", assemble_cptac, CPTAC_COV, None)):
        cohort, table = assemble()
        result, rows, semi, bound = run_cohort(name, cohort, table, covariates, rng, image=img)
        tables[name] = result
        result.to_csv(OUT / f"tumor_table_{name}.csv")
        all_rows.append(rows); all_semi.append(semi); all_bound.append(bound)
    rows = pd.concat(all_rows)
    rows.to_csv(RESULTS, index=False)
    semi = pd.concat(all_semi)
    semi.to_csv(OUT / "d02a_semisynthetic_detectability.csv", index=False)
    bound = pd.concat(all_bound)
    bound.to_csv(OUT / "d02d_linear_bound_per_gene.csv", index=False)
    write_readme(OUT, ".venv/bin/python ccrcc_analysis/remediation/d02a_select_nephron_genes.py; d02a_validate_index.py; d02a_conditional.py", SEED,
                 [NI.FROZEN, OUT / "SPEC_2026-11-05_D02.md", OUT / "AMENDMENT_2026-11-05_D02.md", OUT_ROOT / "d02_scrna_tables" / "pseudobulk_cp10k.npz", ART / "samples.csv", ART / "survival_full_table.csv",
                  XPS / "oof_abmil.csv", XPS.parents[1] / "pt_morphology_labels.csv", CPTAC / "transcriptomics.csv", CPTAC / "clinical.csv"],
                 purpose="Non-PT nephron index: selection on GSE159115 only, frozen list, validity gates, conditional analyses, linear mixing, bounds, post hoc amendment.",
                 notes=f"Frozen list SHA-256 {NI.FROZEN_SHA256}. SPEC written before any TCGA or CPTAC expression was read for this test; the amendment is post hoc and labelled so in the results (rows prefixed AMEND).")
    pd.set_option("display.width", 220, "display.max_colwidth", 90, "display.max_rows", 400)
    print(rows.drop(columns=["note"]).round(4).to_string())
    print(semi.round(3).to_string())
    print(bound.round(3).to_string())


if __name__ == "__main__":
    main()
