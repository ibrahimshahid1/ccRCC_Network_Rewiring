"""S4 M1: recompute every stage 2 meta-analysis with the Q-based I squared and the Hartung-Knapp interval floored at q = 1 (defects D1, D2).
Spec: results/remediation_2026-11-05/s4_adjudication/SPEC_2026-11-05_S4.md. Originals are read and never overwritten.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s4a_meta_recompute.py
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, XPS, outdir, sha256, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import meta_re as MR  # noqa: E402

OUT = outdir("s4_adjudication")
SPEC = OUT / "SPEC_2026-11-05_S4.md"
SPEC_SHA256 = "2a4d614257f6d5b93713efad8e5375a9460fa7d643e1e5a566f975bab9c3fd53"
S2B = OUT_ROOT / "s2b_site_heterogeneity"
S2A = OUT_ROOT / "s2a_third_cohort"
SEED = 20261105
TOLERANCE = 1e-9


def i2_label(value):
    """The S2B reading rule, unchanged: below 0.25 low, 0.25 to 0.75 moderate, above 0.75 high."""
    return "low" if value < 0.25 else ("moderate" if value <= 0.75 else "high")


def row_for(label, y, v, sites, transform, method):
    r = MR.random_effects(y, v, method=method)
    return dict(analysis=label, method=method, k=r["k"], sites=" ".join(sites), estimate=float(transform(r["mu"])),
                lo_hk=float(transform(r["ci_hk"][0])), hi_hk=float(transform(r["ci_hk"][1])),
                lo_hk_trunc=float(transform(r["ci_hk_trunc"][0])), hi_hk_trunc=float(transform(r["ci_hk_trunc"][1])), hk_multiplier=r["hk_multiplier"],
                lo_wald=float(transform(r["ci_wald"][0])), hi_wald=float(transform(r["ci_wald"][1])),
                pi_lo=float(transform(r["pi"][0])), pi_hi=float(transform(r["pi"][1])),
                tau2=r["tau2"], tau2_lo=r["tau2_ci"][0], tau2_hi=r["tau2_ci"][1], I2_tau2=r["I2"], I2_q=r["I2_q"], Q=r["Q"], Q_df=r["Q_df"], Q_p=r["Q_p"],
                I2_tau2_label=i2_label(r["I2"]), I2_q_label=i2_label(r["I2_q"]), truncation_changed_interval=bool(r["hk_multiplier"] < 1))


def meta_inputs():
    """Per-site effects behind each saved row of meta_results.csv. Same order and same selection as s2b_site_heterogeneity.py, from saved tables."""
    import s2b_site_heterogeneity as S
    from scipy import stats  # noqa: F401
    mil = pd.read_csv(XPS / "oof_abmil.csv", index_col=0)
    ridge = pd.read_csv(OUT_ROOT / "d09_d11_ridge" / "fast_ridge_oof.csv", index_col=0)
    frame = pd.DataFrame(dict(tss=mil.tss.astype(str), rna=mil.rna_pt_identity_no_fbp1, mil=mil.img_pt_identity_no_fbp1, ridge=ridge.fast_ridge_ensemble.reindex(mil.index)))
    items = []
    for score in ("mil", "ridge"):
        table = S.spearman_site_table(frame, score, 20)
        items.append((f"{score} rho, sites with at least 20 patients", table.z.to_numpy(), table.var_fhp.to_numpy(), table.site.tolist(), np.tanh, "image rho"))
        items.append((f"{score} rho, bootstrap variance", table.z.to_numpy(), table.var_boot.to_numpy(), table.site.tolist(), np.tanh, "image rho"))
        for minimum in (10, 30):
            other = S.spearman_site_table(frame, score, minimum, boot=1)
            items.append((f"{score} rho, sites with at least {minimum} patients", other.z.to_numpy(), other.var_fhp.to_numpy(), other.site.tolist(), np.tanh, "image rho"))
    loso_ridge = pd.read_csv(OUT_ROOT / "d09_d11_ridge" / "leave_one_site_out.csv")
    loso_mil = pd.read_csv(OUT_ROOT / "d09_d11_mil_refits" / "leave_one_site_out_mil.csv").rename(columns={"rho_mean_prediction": "spearman"})
    for label, table in (("ridge leave-one-site-out", loso_ridge), ("MIL leave-one-site-out", loso_mil)):
        items.append((label, np.arctanh(table.spearman.to_numpy()), MR.spearman_z_var(table.n.to_numpy()), table.site.tolist(), np.tanh, "image rho"))
    hr = pd.read_csv(S2B / "site_hr_lp.csv", float_precision="round_trip")
    full = pd.read_csv(S2B / "site_hr_full_covariates.csv", float_precision="round_trip")
    items.append(("PT HR with fixed clinical linear predictor (primary)", hr.log_hr.to_numpy(), hr.se.to_numpy() ** 2, hr.site.tolist(), np.exp, "PT HR"))
    items.append(("PT HR, PT alone in each site", hr.log_hr_pt_only.to_numpy(), hr.se_pt_only.to_numpy() ** 2, hr.site.tolist(), np.exp, "PT HR"))
    items.append(("PT HR, all covariates free, at least 15 deaths", full.log_hr.to_numpy(), full.se.to_numpy() ** 2, full.site.tolist(), np.exp, "PT HR"))
    items.append(("PT HR, all covariates free, Firth, at least 15 deaths", full.log_hr_firth.to_numpy(), full.se_firth.to_numpy() ** 2, full.site.tolist(), np.exp, "PT HR"))
    return items


def assert_reproduces(new, saved, keys, columns, what):
    merged = new.merge(saved, on=keys, suffixes=("", "_saved"), validate="one_to_one")
    if len(merged) != len(saved):
        raise SystemExit(f"{what}: {len(merged)} rows matched of {len(saved)}")
    worst = 0.0
    for column in columns:
        difference = float(np.nanmax(np.abs(merged[column] - merged[f"{column}_saved"])))
        worst = max(worst, difference)
        if difference > TOLERANCE:
            raise SystemExit(f"{what}: column {column} differs by {difference} from the saved output")
    return worst


def main():
    if sha256(SPEC) != SPEC_SHA256:
        raise SystemExit("Specification changed; write an amendment instead.")
    rows = []
    for label, y, v, sites, transform, part in meta_inputs():
        for method in ("REML", "DL"):
            rows.append(dict(row_for(label, y, v, sites, transform, method), part=part))
    meta = pd.DataFrame(rows)
    saved = pd.read_csv(S2B / "meta_results.csv", float_precision="round_trip")
    check_columns = ["estimate", "lo_hk", "hi_hk", "lo_wald", "hi_wald", "pi_lo", "pi_hi", "tau2", "Q"]
    worst_meta = assert_reproduces(meta, saved, ["analysis", "method"], check_columns, "meta_results")
    meta.to_csv(OUT / "meta_recomputed.csv", index=False)

    # Leave-one-site-out, as in s2b_post_hoc.py, which read these tables with the default CSV parser. The REML bounded search is sensitive to the last bit of its input.
    hr = pd.read_csv(S2B / "site_hr_lp.csv")
    full = pd.read_csv(S2B / "site_hr_full_covariates.csv")
    sites = pd.read_csv(S2B / "site_spearman.csv")
    groups = [("PT HR with fixed clinical linear predictor", hr.site.tolist(), hr.log_hr.to_numpy(), hr.se.to_numpy() ** 2, np.exp),
              ("PT HR, all covariates free", full.site.tolist(), full.log_hr.to_numpy(), full.se.to_numpy() ** 2, np.exp)]
    for predictor in ("mil", "ridge"):
        part = sites[sites.predictor == predictor]
        groups.append((f"{predictor} rho", part.site.tolist(), part.z.to_numpy(), part.var_fhp.to_numpy(), np.tanh))
    loo_rows = []
    for label, names, y, v, transform in groups:
        for k, site in enumerate(names):
            keep = np.arange(len(names)) != k
            row = row_for(label, y[keep], v[keep], [n for j, n in enumerate(names) if j != k], transform, "REML")
            row["left_out"] = site
            loo_rows.append(row)
    loo = pd.DataFrame(loo_rows)
    worst_loo = assert_reproduces(loo, pd.read_csv(S2B / "post_hoc_leave_one_site_out.csv", float_precision="round_trip"), ["analysis", "left_out"], ["estimate", "lo_hk", "hi_hk", "lo_wald", "hi_wald", "tau2"], "post_hoc_leave_one_site_out")
    loo.to_csv(OUT / "loo_recomputed.csv", index=False)

    # Pooled three cohorts, as in s2a_third_cohort.py.
    results = pd.read_csv(S2A / "survival_estimates.csv", float_precision="round_trip")
    pool_rows = []
    for score in ("PT 10 genes", "Distal comparator"):
        part = results[(results.score == score) & (results.method == "Cox unpenalized") & results.cohort.isin(["E-MTAB-1980", "TCGA", "CPTAC"])]
        y, v = part.log_hr.to_numpy(), part.se.to_numpy() ** 2
        for method in ("REML", "DL", "FE"):
            row = row_for(score, y, v, part.cohort.tolist(), np.exp, method)
            row["score"] = score
            row["HR"] = row["estimate"]
            pool_rows.append(row)
    pooled = pd.DataFrame(pool_rows)
    worst_pool = assert_reproduces(pooled, pd.read_csv(S2A / "pooled_exploratory.csv", float_precision="round_trip"), ["score", "method"], ["HR", "lo_hk", "hi_hk", "lo_wald", "hi_wald", "pi_lo", "pi_hi", "tau2", "Q"], "pooled_exploratory")
    pooled.to_csv(OUT / "pooled_recomputed.csv", index=False)

    # Labels from the S2B rule, on the corrected I squared.
    primary = lambda text: meta[(meta.analysis == text) & (meta.method == "REML")].iloc[0]  # noqa: E731
    mil, ridge, hr_primary, free, firth = (primary("mil rho, sites with at least 20 patients"), primary("ridge rho, sites with at least 20 patients"), primary("PT HR with fixed clinical linear predictor (primary)"),
                                           primary("PT HR, all covariates free, at least 15 deaths"), primary("PT HR, all covariates free, Firth, at least 15 deaths"))
    changes = meta[meta.I2_tau2_label != meta.I2_q_label][["analysis", "method", "I2_tau2", "I2_tau2_label", "I2_q", "I2_q_label"]]
    labels = dict(spec_sha256=SPEC_SHA256,
                  rule="SPEC_S2B: I squared below 0.25 low, 0.25 to 0.75 moderate, above 0.75 high; I squared is now the Q-based value the rule cites",
                  mil_i2_label=mil.I2_q_label, ridge_i2_label=ridge.I2_q_label, hr_i2_label=hr_primary.I2_q_label, free_covariates_i2_label=free.I2_q_label, free_covariates_firth_i2_label=firth.I2_q_label,
                  mil_generalization="recovery expected at a new site" if mil.pi_lo > 0 else "not established at a new site", ridge_generalization="recovery expected at a new site" if ridge.pi_lo > 0 else "not established at a new site",
                  hr_generalization="direction expected at a new site" if hr_primary.pi_hi < 1 else "prediction interval includes 1",
                  labels_changed_by_q_based_i2=changes.to_dict("records"),
                  rows_changed_by_truncation=meta[meta.truncation_changed_interval][["analysis", "method", "hk_multiplier"]].to_dict("records"),
                  max_abs_difference_from_saved=dict(meta_results=worst_meta, post_hoc_leave_one_site_out=worst_loo, pooled_exploratory=worst_pool))
    (OUT / "labels_recomputed.json").write_text(json.dumps(labels, indent=1, default=float))
    write_readme(OUT, "see each script named in SPEC_2026-11-05_S4.md; this README is rewritten by the last script run", SEED, [SPEC, S2B / "meta_results.csv", S2B / "site_hr_lp.csv", S2B / "site_hr_full_covariates.csv", S2A / "survival_estimates.csv"],
                 purpose="Adjudication of the independent check of stages 2 and 3. Post hoc throughout. Nothing here overwrites an earlier output.")
    pd.set_option("display.width", 240, "display.max_columns", 30, "display.max_colwidth", 54)
    print(meta[meta.method == "REML"][["analysis", "k", "estimate", "lo_hk", "hi_hk", "lo_hk_trunc", "hi_hk_trunc", "lo_wald", "hi_wald", "hk_multiplier", "I2_tau2", "I2_q", "I2_tau2_label", "I2_q_label"]].round(4).to_string())
    print(pooled[["score", "method", "HR", "lo_hk", "hi_hk", "lo_hk_trunc", "hi_hk_trunc", "lo_wald", "hi_wald", "I2_q"]].round(4).to_string())
    print(json.dumps({k: labels[k] for k in ("mil_i2_label", "ridge_i2_label", "hr_i2_label", "free_covariates_i2_label", "free_covariates_firth_i2_label", "mil_generalization", "ridge_generalization", "hr_generalization", "max_abs_difference_from_saved")}, indent=1))
    print("loo rows changed by truncation", int(loo.truncation_changed_interval.sum()), "of", len(loo))
    print(changes.round(4).to_string())


if __name__ == "__main__":
    main()
