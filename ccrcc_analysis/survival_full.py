"""Aim-4 survival model ladder with PH diagnostics + network head-to-head.

Addresses concern 9a (proportional-hazards diagnostics) and the user-approved
LIONESS coordination head-to-head, and reconciles the stale legacy survival
script: the canonical prognostic test now uses the a-priori PT-identity module
(mean-expression) and asks whether (a) it adds prognostic value beyond clinical
+ purity + FBP1 + generic HIF/glycolysis, and (b) a per-patient network
COORDINATION score adds anything beyond the mean-expression module.

Every Cox model is checked with a Schoenfeld proportional-hazards test.
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
sys.path.insert(0, str(HERE))
import modules as mod  # noqa: E402

from lifelines import CoxPHFitter  # noqa: E402
from lifelines.statistics import proportional_hazard_test  # noqa: E402
from lifelines.utils import concordance_index  # noqa: E402
from scipy import stats  # noqa: E402


def zscore(s):
    return (s - s.mean()) / s.std()


def fit_cox(*args, **kwargs):
    from lifelines.exceptions import ConvergenceWarning
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        return CoxPHFitter().fit(*args, **kwargs)


def build_table() -> pd.DataFrame:
    expr = mod.build_tcga_cache()
    df = pd.DataFrame(index=expr.index)
    df["pt_identity"] = mod.module_score(expr, mod.PT_IDENTITY)
    sys.path.insert(0, str(HERE.parent / "hne_pipeline"))
    from contracts import verify_labels
    frozen_path = HERE.parent / "results/hne_pt_morphology/pt_morphology_labels.csv"
    verify_labels(frozen_path)
    frozen = pd.read_csv(frozen_path, index_col=0)
    if set(expr.index) != set(frozen.index):
        raise ValueError("Expression cohort differs from frozen primary RNA endpoint")
    df["pt_no_fbp1"] = frozen["pt_identity_no_fbp1"].reindex(expr.index)
    df["hypoxia_glycolysis"] = mod.module_score(expr, mod.HYPOXIA_GLYCOLYSIS)
    df["fbp1"] = mod.module_score(expr, ["FBP1"])
    df["pt_coord"] = mod.lioness_module_coordination(expr, mod.PT_IDENTITY)
    imm = mod.module_score(expr, mod.IMMUNE)
    strom = mod.module_score(expr, mod.STROMAL)
    df["immune_stromal_infiltration_score"] = (zscore(imm) + zscore(strom)) / 2
    from purity import build_table as build_purity
    purity = build_purity(HERE.parent / "results/hne_pt_morphology/inputs_v2")
    df = df.join(purity.filter(regex="^purity_"), validate="one_to_one")

    surv = pd.read_csv(ART / "survival_table.csv", index_col=0)
    for c in ["os_time", "os_event", "age", "sex_male", "grade_high", "stage_high"]:
        df[c] = surv[c].reindex(df.index)
    df = df[df["os_time"] > 0].copy()
    for c in ["pt_identity", "pt_no_fbp1", "hypoxia_glycolysis", "fbp1",
              "pt_coord", "immune_stromal_infiltration_score"]:
        df[c] = zscore(df[c])
    return df


def fit(df, cols):
    d = df[cols + ["os_time", "os_event"]].dropna().copy()
    for column in ("pt_identity", "pt_no_fbp1", "hypoxia_glycolysis", "fbp1", "pt_coord"):
        if column in d:
            d[column] = (d[column] - d[column].mean()) / d[column].std(ddof=0)
    m = fit_cox(d, "os_time", "os_event")
    return m, d


def ph_global_p(m, d):
    try:
        r = proportional_hazard_test(m, d, time_transform="rank")
        return float(r.summary["p"].min()), r.summary["p"].to_dict()
    except Exception as e:
        return float("nan"), {"error": str(e)}


def lr_test(m_full, m_red):
    stat = 2 * (m_full.log_likelihood_ - m_red.log_likelihood_)
    if stat < -1e-6:
        raise ValueError("Nested Cox likelihood decreased; refusing an invalid LR test")
    stat = max(0.,stat)
    ddf = len(m_full.params_) - len(m_red.params_)
    return stat, ddf, stats.chi2.sf(stat, ddf)


def boot_gain(df, base_cov, add_col, n_boot=300, seed=0):
    if add_col in base_cov:
        raise ValueError("Added score is already present in the reduced model")
    rng = np.random.default_rng(seed)
    d = df[base_cov + [add_col, "os_time", "os_event"]].dropna().reset_index(drop=True)
    n = len(d); gains = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        oob = np.setdiff1d(np.arange(n), idx)
        tr, te = d.iloc[idx], d.iloc[oob]
        if len(te) < 25 or tr["os_event"].sum() < 5 or te["os_event"].sum() < 5:
            continue
        try:
            mc = fit_cox(tr[base_cov + ["os_time", "os_event"]], "os_time", "os_event")
            mf = fit_cox(tr[base_cov + [add_col, "os_time", "os_event"]], "os_time", "os_event")
            if mf.log_likelihood_ < mc.log_likelihood_ - 1e-6:
                continue
            cc = concordance_index(te["os_time"], -mc.predict_partial_hazard(te), te["os_event"])
            cf = concordance_index(te["os_time"], -mf.predict_partial_hazard(te), te["os_event"])
            gains.append(cf - cc)
        except Exception:
            continue
    g = np.array(gains)
    return (g.mean(), np.percentile(g, 2.5), np.percentile(g, 97.5), g.size) if g.size else (np.nan,)*3 + (0,)


def main():
    df = build_table()
    rep = ["# Aim-4 survival ladder + PH diagnostics + network head-to-head (TCGA KIRC)", "",
           f"patients: {len(df)}   events: {int(df['os_event'].sum())}", ""]
    cov2 = ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"]

    ladder = {
        "M1 age+sex": ["age", "sex_male"],
        "M2 +grade+stage+ABSOLUTE": cov2,
        "M3 +PT without FBP1 (primary)": cov2 + ["pt_no_fbp1"],
        "M3b +full PT (sensitivity)": cov2 + ["pt_identity"],
        "M4 +HIF/glycolysis": cov2 + ["hypoxia_glycolysis"],
        "M5 +PT+HIF+FBP1": cov2 + ["pt_identity", "hypoxia_glycolysis", "fbp1"],
        "M6 +PT-coordination(LIONESS)": cov2 + ["pt_coord"],
        "M7 +PT-mean+PT-coord": cov2 + ["pt_identity", "pt_coord"],
    }
    rep.append("## Model ladder (Cox; HR per SD for scores)")
    rep.append("Scores are scaled per SD within each model's complete-case cohort; LR comparisons refit the reduced model on those exact cases.")
    rep.append("| model | n | events | key term(s) HR [95% CI] p | C-index | matched LR vs M2 p | PH min-p |")
    rep.append("|---|--:|--:|---|--:|--:|--:|")
    fits = {}
    m2 = None
    for name, cols in ladder.items():
        m, d = fit(df, cols)
        fits[name] = (m, d)
        if name.startswith("M2"):
            m2 = m
        keys = [c for c in cols if c not in cov2 or name == "M2 +grade+stage+infiltration"]
        score_terms = [c for c in cols if c in ("pt_identity", "pt_no_fbp1",
                       "hypoxia_glycolysis", "fbp1", "pt_coord")]
        terms = score_terms if score_terms else (["grade_high"] if name.startswith("M2") else cols[:1])
        cell = "; ".join(
            f"{t}: {np.exp(m.summary.loc[t,'coef']):.3f} "
            f"[{np.exp(m.summary.loc[t,'coef lower 95%']):.3f},"
            f"{np.exp(m.summary.loc[t,'coef upper 95%']):.3f}] p={m.summary.loc[t,'p']:.2g}"
            for t in terms if t in m.summary.index)
        reduced = fit(df.loc[d.index], cov2)[0] if not name.startswith(("M1", "M2")) else None
        lrp = "-" if reduced is None else f"{lr_test(m, reduced)[2]:.2g}"
        phmin, _ = ph_global_p(m, d)
        rep.append(f"| {name} | {len(d)} | {int(d.os_event.sum())} | {cell} | {m.concordance_index_:.3f} | {lrp} | {phmin:.3f} |")

    # Decisive incremental tests
    rep.append("")
    rep.append("## Decisive incremental tests")
    mg, lo, hi, k = boot_gain(df, cov2, "pt_no_fbp1")
    rep.append(f"- No-FBP1 PT (primary) over clinical+ABSOLUTE: bootstrap OOB C-index gain "
               f"mean {mg:+.4f} [{lo:+.4f},{hi:+.4f}] ({k} resamples)")
    mg2, lo2, hi2, k2 = boot_gain(df, cov2 + ["pt_identity"], "pt_coord")
    rep.append(f"- PT-coordination over clinical+ABSOLUTE+PT-mean: bootstrap OOB C-index gain "
               f"mean {mg2:+.4f} [{lo2:+.4f},{hi2:+.4f}] ({k2} resamples)")
    # PT after also adjusting for HIF/glyco + FBP1 (does PT survive?) -- refit explicit
    m5b, d5b = fit(df, cov2 + ["pt_identity", "hypoxia_glycolysis", "fbp1"])
    r = m5b.summary.loc["pt_identity"]
    rep.append(f"- PT-identity adjusted for clinical+ABSOLUTE+HIF/glycolysis+FBP1: "
               f"HR {np.exp(r['coef']):.3f} [{np.exp(r['coef lower 95%']):.3f},"
               f"{np.exp(r['coef upper 95%']):.3f}] p={r['p']:.2g}  (does PT survive the known markers?)")

    # PH detail for the headline model
    rep.append("")
    rep.append("## Proportional-hazards detail (primary no-FBP1 PT)")
    m3, d3 = fits["M3 +PT without FBP1 (primary)"]
    _, phdict = ph_global_p(m3, d3)
    for cov, p in phdict.items():
        flag = "  <-- PH violation" if isinstance(p, float) and p < 0.05 else ""
        rep.append(f"- {cov}: PH p = {p:.3f}{flag}" if isinstance(p, float) else f"- {cov}: {p}")

    # Stage violates PH -> stratified sensitivity model (stratify on stage).
    rep.append("")
    rep.append("## PH-violation remedy: Cox stratified by stage (sensitivity)")
    d = df[["age", "sex_male", "grade_high", "purity_absolute", "pt_no_fbp1",
            "stage_high", "os_time", "os_event"]].dropna()
    d["pt_no_fbp1"] = (d["pt_no_fbp1"] - d["pt_no_fbp1"].mean()) / d["pt_no_fbp1"].std(ddof=0)
    ms = fit_cox(d, "os_time", "os_event", strata=["stage_high"])
    r = ms.summary.loc["pt_no_fbp1"]
    rep.append(f"- No-FBP1 PT (stratified by stage): HR {np.exp(r['coef']):.3f} "
               f"[{np.exp(r['coef lower 95%']):.3f},{np.exp(r['coef upper 95%']):.3f}] "
               f"p={r['p']:.2g}  C={ms.concordance_index_:.3f}  "
               f"(stage-stratified sensitivity).")

    (ART / "survival_full_report.md").write_text("\n".join(rep) + "\n")
    df.to_csv(ART / "survival_full_table.csv")
    print("\n".join(rep))
    print(f"\n[wrote] {ART/'survival_full_report.md'}")


if __name__ == "__main__":
    main()
