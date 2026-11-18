"""S2B: random-effects heterogeneity across TCGA tissue source sites. Spec: SPEC_2026-11-05_S2B.md.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2b_site_heterogeneity.py
"""
from __future__ import annotations

import json
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, OUT_ROOT, XPS, outdir, sha256, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from scipy import stats  # noqa: E402

import firth_cox as FC  # noqa: E402
import meta_re as MR  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
OUT = outdir("s2b_site_heterogeneity")
SPEC_SHA256 = "eff1c02f6166c403183c190d9208fd1a276e429dac146b71a118457799d746e3"
COV = ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"]


def i2_label(value):
    return "low" if value < 0.25 else ("moderate" if value <= 0.75 else "high")


def meta_row(label, y, v, sites, transform):
    out = []
    for method in ("REML", "DL"):
        r = MR.random_effects(y, v, method=method)
        out.append(dict(analysis=label, method=method, k=r["k"], sites=" ".join(sites), estimate=float(transform(r["mu"])), lo_hk=float(transform(r["ci_hk"][0])), hi_hk=float(transform(r["ci_hk"][1])),
                        lo_wald=float(transform(r["ci_wald"][0])), hi_wald=float(transform(r["ci_wald"][1])), pi_lo=float(transform(r["pi"][0])), pi_hi=float(transform(r["pi"][1])),
                        tau2=r["tau2"], tau2_lo=r["tau2_ci"][0], tau2_hi=r["tau2_ci"][1], I2=r["I2"], Q=r["Q"], Q_df=r["Q_df"], Q_p=r["Q_p"], I2_label=i2_label(r["I2"])))
    return out


def spearman_site_table(frame, score, minimum, boot=2000):
    rng = np.random.default_rng(SEED)
    rows = []
    for site, part in frame.groupby("tss"):
        if len(part) < minimum:
            continue
        rho = stats.spearmanr(part[score], part.rna).statistic
        n = len(part)
        values = []
        for _ in range(boot):
            i = rng.integers(0, n, n)
            value = stats.spearmanr(part[score].to_numpy()[i], part.rna.to_numpy()[i]).statistic
            if np.isfinite(value) and abs(value) < 1:
                values.append(np.arctanh(value))
        rows.append(dict(site=site, n=n, spearman=float(rho), z=float(np.arctanh(rho)), var_fhp=float(MR.spearman_z_var(n)), var_boot=float(np.var(values, ddof=1)), rna_sd=float(part.rna.std(ddof=1))))
    return pd.DataFrame(rows).sort_values("n", ascending=False)


def part_a():
    mil = pd.read_csv(XPS / "oof_abmil.csv", index_col=0)
    ridge = pd.read_csv(OUT_ROOT / "d09_d11_ridge" / "fast_ridge_oof.csv", index_col=0)
    frame = pd.DataFrame(dict(tss=mil.tss.astype(str), rna=mil.rna_pt_identity_no_fbp1, mil=mil.img_pt_identity_no_fbp1, ridge=ridge.fast_ridge_ensemble.reindex(mil.index)))
    meta_rows, site_tables = [], []
    for score in ("mil", "ridge"):
        table = spearman_site_table(frame, score, 20)
        table.insert(0, "predictor", score)
        site_tables.append(table)
        meta_rows += meta_row(f"{score} rho, sites with at least 20 patients", table.z.to_numpy(), table.var_fhp.to_numpy(), table.site.tolist(), np.tanh)
        meta_rows += meta_row(f"{score} rho, bootstrap variance", table.z.to_numpy(), table.var_boot.to_numpy(), table.site.tolist(), np.tanh)
        for minimum in (10, 30):
            other = spearman_site_table(frame, score, minimum, boot=1)
            meta_rows += meta_row(f"{score} rho, sites with at least {minimum} patients", other.z.to_numpy(), other.var_fhp.to_numpy(), other.site.tolist(), np.tanh)
    # Stage 1 leave-one-site-out, same seven sites.
    loso_ridge = pd.read_csv(OUT_ROOT / "d09_d11_ridge" / "leave_one_site_out.csv")
    loso_mil = pd.read_csv(OUT_ROOT / "d09_d11_mil_refits" / "leave_one_site_out_mil.csv").rename(columns={"rho_mean_prediction": "spearman"})
    for label, table in (("ridge leave-one-site-out", loso_ridge), ("MIL leave-one-site-out", loso_mil)):
        meta_rows += meta_row(label, np.arctanh(table.spearman.to_numpy()), MR.spearman_z_var(table.n.to_numpy()), table.site.tolist(), np.tanh)
    sites = pd.concat(site_tables)
    sites.to_csv(OUT / "site_spearman.csv", index=False)
    pooled = {score: float(stats.spearmanr(frame[score], frame.rna).statistic) for score in ("mil", "ridge")}
    return pd.DataFrame(meta_rows), sites, pooled


def site_design():
    surv = pd.read_csv(ART / "survival_full_table.csv", index_col=0)
    surv["tss"] = [p.split("-")[1] for p in surv.index]
    d = surv[["pt_no_fbp1"] + COV + ["os_time", "os_event", "tss"]].dropna()
    d = d[d.os_time > 0].copy()
    for column in ("pt_no_fbp1", "age", "purity_absolute"):
        d[column] = (d[column] - d[column].mean()) / d[column].std(ddof=0)
    return d.rename(columns={"pt_no_fbp1": "pt"})


def cox_terms(frame, terms):
    model = CoxPHFitter().fit(frame[terms + ["os_time", "os_event"]], "os_time", "os_event")
    return model


def firth_log_hr(frame, terms):
    X = frame[terms].to_numpy(float)
    time, event = frame.os_time.to_numpy(float), frame.os_event.to_numpy(float)
    beta, _ = FC.fit(X, time, event)
    _, info = FC._score_info(beta, X, time, event)
    return float(beta[0]), float(np.sqrt(np.linalg.inv(info)[0, 0]))


def part_b():
    d = site_design()
    counts = d.groupby("tss").agg(n=("os_event", "size"), deaths=("os_event", "sum")).sort_values("n", ascending=False)
    eligible = counts[(counts.n >= 20) & (counts.deaths >= 5)].index.tolist()
    strong = counts[(counts.n >= 20) & (counts.deaths >= 15)].index.tolist()
    # Whole-cohort, site-stratified covariate effects.
    stratified = CoxPHFitter().fit(d[["pt"] + COV + ["os_time", "os_event", "tss"]], "os_time", "os_event", strata=["tss"])
    d["lp"] = (d[COV].to_numpy(float) * stratified.params_[COV].to_numpy()).sum(axis=1)
    common = stratified.summary.loc["pt"]
    rows = []
    for site in eligible:
        part = d[d.tss == site]
        s = cox_terms(part, ["pt", "lp"]).summary.loc["pt"]
        u = cox_terms(part, ["pt"]).summary.loc["pt"]
        rows.append(dict(site=site, n=len(part), deaths=int(part.os_event.sum()), log_hr=float(s["coef"]), se=float(s["se(coef)"]), HR=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"])),
                         log_hr_pt_only=float(u["coef"]), se_pt_only=float(u["se(coef)"]), pt_sd_in_site=float(part.pt.std(ddof=1))))
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "site_hr_lp.csv", index=False)
    full_rows = []
    for site in strong:
        part = d[d.tss == site]
        s = cox_terms(part, ["pt"] + COV).summary.loc["pt"]
        beta, se = firth_log_hr(part, ["pt"] + COV)
        full_rows.append(dict(site=site, n=len(part), deaths=int(part.os_event.sum()), log_hr=float(s["coef"]), se=float(s["se(coef)"]), HR=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"])), log_hr_firth=beta, se_firth=se, HR_firth=float(np.exp(beta))))
    full = pd.DataFrame(full_rows)
    full.to_csv(OUT / "site_hr_full_covariates.csv", index=False)
    meta_rows = []
    meta_rows += meta_row("PT HR with fixed clinical linear predictor (primary)", table.log_hr.to_numpy(), table.se.to_numpy() ** 2, table.site.tolist(), np.exp)
    meta_rows += meta_row("PT HR, PT alone in each site", table.log_hr_pt_only.to_numpy(), table.se_pt_only.to_numpy() ** 2, table.site.tolist(), np.exp)
    meta_rows += meta_row("PT HR, all covariates free, at least 15 deaths", full.log_hr.to_numpy(), full.se.to_numpy() ** 2, full.site.tolist(), np.exp)
    meta_rows += meta_row("PT HR, all covariates free, Firth, at least 15 deaths", full.log_hr_firth.to_numpy(), full.se_firth.to_numpy() ** 2, full.site.tolist(), np.exp)
    # One-stage interaction test among the eligible sites.
    sub = d[d.tss.isin(eligible)].copy()
    sites = sorted(eligible)
    for site in sites[1:]:
        sub[f"pt_x_{site}"] = sub.pt * (sub.tss == site).astype(float)
    base_terms = ["pt"] + COV + ["os_time", "os_event", "tss"]
    reduced = CoxPHFitter().fit(sub[base_terms], "os_time", "os_event", strata=["tss"])
    full_interaction = CoxPHFitter().fit(sub[base_terms + [f"pt_x_{s}" for s in sites[1:]]], "os_time", "os_event", strata=["tss"])
    lr = 2 * (full_interaction.log_likelihood_ - reduced.log_likelihood_)
    p = float(stats.chi2.sf(max(lr, 0), len(sites) - 1))
    one_stage = dict(n_all=len(d), events_all=int(d.os_event.sum()), hr_common_all_sites=float(np.exp(common["coef"])), lo=float(np.exp(common["coef lower 95%"])), hi=float(np.exp(common["coef upper 95%"])), sites_all=int(d.tss.nunique()),
                     n_eligible=len(sub), events_eligible=int(sub.os_event.sum()), hr_common_eligible=float(np.exp(reduced.summary.loc["pt", "coef"])), lr_interaction=float(lr), lr_df=len(sites) - 1, lr_p=p)
    return pd.DataFrame(meta_rows), table, full, counts, one_stage


def main():
    spec = OUT / "SPEC_2026-11-05_S2B.md"
    if sha256(spec) != SPEC_SHA256:
        raise SystemExit("Specification changed; write an amendment instead.")
    meta_a, sites, pooled = part_a()
    meta_b, hr_table, full, counts, one_stage = part_b()
    meta_all = pd.concat([meta_a.assign(part="image rho"), meta_b.assign(part="PT HR")], ignore_index=True)
    meta_all.to_csv(OUT / "meta_results.csv", index=False)
    counts.to_csv(OUT / "site_counts.csv")
    primary_a = {s: meta_a[(meta_a.analysis == f"{s} rho, sites with at least 20 patients") & (meta_a.method == "REML")].iloc[0] for s in ("mil", "ridge")}
    primary_b = meta_b[(meta_b.analysis.str.contains("primary")) & (meta_b.method == "REML")].iloc[0]
    labels = dict(pooled_cross_site_rho=pooled, mil_generalization="recovery expected at a new site" if primary_a["mil"].pi_lo > 0 else "not established at a new site", ridge_generalization="recovery expected at a new site" if primary_a["ridge"].pi_lo > 0 else "not established at a new site",
                  mil_i2_label=primary_a["mil"].I2_label, ridge_i2_label=primary_a["ridge"].I2_label, hr_generalization="direction expected at a new site" if primary_b.pi_hi < 1 else "prediction interval includes 1", hr_i2_label=primary_b.I2_label, one_stage=one_stage, spec_sha256=SPEC_SHA256)
    (OUT / "labels.json").write_text(json.dumps(labels, indent=1))
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2b_site_heterogeneity.py", SEED,
                 [XPS / "oof_abmil.csv", OUT_ROOT / "d09_d11_ridge" / "fast_ridge_oof.csv", OUT_ROOT / "d09_d11_ridge" / "leave_one_site_out.csv", OUT_ROOT / "d09_d11_mil_refits" / "leave_one_site_out_mil.csv", ART / "survival_full_table.csv", spec],
                 purpose="Heterogeneity of image recovery and of the adjusted PT HR across tissue source sites. Spec: SPEC_2026-11-05_S2B.md.")
    pd.set_option("display.width", 240, "display.max_columns", 40, "display.max_colwidth", 60)
    print(sites.round(3).to_string()); print(meta_a.round(3).drop(columns=["sites"]).to_string()); print(counts.head(12).T.to_string()); print(hr_table.round(3).to_string()); print(full.round(3).to_string()); print(meta_b.round(3).drop(columns=["sites"]).to_string()); print(json.dumps(labels, indent=1))


if __name__ == "__main__":
    main()
