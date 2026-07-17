"""Stage 05 — the science. H1 recovery, H2 beat-grade (primary), H3 coupling/disagreement.

Pure functions (no torch / no WSIs) so they are unit-testable on synthetic data.
Input: an out-of-fold prediction table from 04_train_mil.py joined to the frozen labels +
clinical + survival. Columns expected:
  index = patient
  rna_<label>   : frozen RNA score (truth)        for label in config.LABELS
  img_<label>   : out-of-fold model prediction    for label in config.LABELS
  age, sex_male, grade_high, stage_high, os_time, os_event
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import config as C  # noqa: E402


def _z(x):
    x = np.asarray(x, float)
    return (x - np.nanmean(x)) / (np.nanstd(x) + 1e-9)


# ------------------------------- H1: recovery -------------------------------
def h1_recovery(df, labels=C.LABELS, B=1000, seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    for lab in labels:
        a, b = df[f"rna_{lab}"].to_numpy(float), df[f"img_{lab}"].to_numpy(float)
        m = np.isfinite(a) & np.isfinite(b)
        a, b = a[m], b[m]
        rho = stats.spearmanr(a, b).statistic
        boot = [stats.spearmanr(a[i], b[i]).statistic
                for i in (rng.integers(0, len(a), len(a)) for _ in range(B))]
        lo, hi = np.percentile(boot, [2.5, 97.5])
        rows.append(dict(label=lab, spearman=rho, ci_lo=lo, ci_hi=hi, n=len(a)))
    return pd.DataFrame(rows)


# ------------------------- H2: prognostic beyond grade ----------------------
def h2_beat_grade(df, image_label=C.PRIMARY_LABEL, covariates=C.SURV_COVARIATES,
                  B=C.BOOTSTRAP, seed=0):
    """Does the OOF image-PT add survival information after age+sex+grade+stage?"""
    from lifelines import CoxPHFitter
    from lifelines.utils import concordance_index
    from lifelines.statistics import proportional_hazard_test

    d = df.copy()
    d = d[d["os_time"] > 0].dropna(subset=["os_time", "os_event", f"img_{image_label}"] + covariates)
    d["image_pt"] = _z(d[f"img_{image_label}"])
    base_cols = covariates + ["os_time", "os_event"]
    full_cols = covariates + ["image_pt", "os_time", "os_event"]

    base = CoxPHFitter().fit(d[base_cols], "os_time", "os_event")
    full = CoxPHFitter().fit(d[full_cols], "os_time", "os_event")
    lr = 2 * (full.log_likelihood_ - base.log_likelihood_)
    lr_p = stats.chi2.sf(lr, 1)

    hr = float(np.exp(full.params_["image_pt"]))
    hr_ci = tuple(np.exp(full.confidence_intervals_.loc["image_pt"]).round(3))
    # Schoenfeld PH test for the image term
    try:
        ph = proportional_hazard_test(full, d[full_cols], time_transform="rank")
        ph_p = float(ph.summary.loc["image_pt", "p"])
    except Exception:
        ph_p = np.nan

    # bootstrap out-of-bag delta C-index (fit on resample, score on OOB) — mirrors survival_full.py
    rng = np.random.default_rng(seed)
    n = len(d); idx = np.arange(n); gains = []
    for _ in range(B):
        s = rng.integers(0, n, n); oob = np.setdiff1d(idx, np.unique(s))
        if len(oob) < 15 or d.iloc[oob]["os_event"].sum() < 3:
            continue
        tr, te = d.iloc[s], d.iloc[oob]
        try:
            b = CoxPHFitter(penalizer=0.1).fit(tr[base_cols], "os_time", "os_event")
            f = CoxPHFitter(penalizer=0.1).fit(tr[full_cols], "os_time", "os_event")
        except Exception:
            continue
        cb = concordance_index(te["os_time"], -b.predict_partial_hazard(te), te["os_event"])
        cf = concordance_index(te["os_time"], -f.predict_partial_hazard(te), te["os_event"])
        gains.append(cf - cb)
    gains = np.array(gains)
    dc_mean = float(gains.mean()) if len(gains) else np.nan
    dc_ci = tuple(np.percentile(gains, [2.5, 97.5]).round(4)) if len(gains) else (np.nan, np.nan)

    # context: how much of RNA-PT is explainable by grade alone vs by the image
    rna_col = f"rna_{image_label}"
    if rna_col in d.columns:
        rna = _z(d[rna_col])
        r2_grade = stats.pearsonr(rna, _z(d["grade_high"]))[0] ** 2
        r2_image = stats.pearsonr(rna, d["image_pt"])[0] ** 2
    else:
        r2_grade = r2_image = float("nan")

    return dict(n=n, events=int(d["os_event"].sum()), image_HR=hr, image_HR_ci=hr_ci,
                lr_stat=float(lr), lr_p=float(lr_p), ph_p=ph_p,
                c_base=float(base.concordance_index_), c_full=float(full.concordance_index_),
                dC_oob_mean=dc_mean, dC_oob_ci=dc_ci,
                rna_pt_R2_from_grade=float(r2_grade), rna_pt_R2_from_image=float(r2_image))


# --------------------- H3: coupling reproduction + disagreement -------------
def h3_coupling(df, anchor=C.PRIMARY_LABEL, partners=("fatty_acid_oxidation",
                                                      "myeloid_inflammation", "emt")):
    out = {"coupling": [], "disagreement": {}}
    for p in partners:
        rna_r = stats.pearsonr(df[f"rna_{anchor}"], df[f"rna_{p}"])[0]
        img_r = stats.pearsonr(df[f"img_{anchor}"], df[f"img_{p}"])[0]
        out["coupling"].append(dict(pair=f"{anchor}~{p}", rna_r=rna_r, img_r=img_r,
                                     sign_preserved=bool(np.sign(rna_r) == np.sign(img_r))))
    out["coupling"] = pd.DataFrame(out["coupling"])
    # disagreement residual: standardized image-PT minus standardized RNA-PT
    resid = _z(df[f"img_{anchor}"]) - _z(df[f"rna_{anchor}"])
    for cov in ["grade_high", "stage_high"]:
        if cov in df:
            out["disagreement"][f"|resid|~{cov}"] = float(
                stats.spearmanr(np.abs(resid), df[cov], nan_policy="omit").statistic)
    return out


def main(oof_csv=None):
    C.RUNS_DIR.mkdir(parents=True, exist_ok=True)
    oof_csv = Path(oof_csv) if oof_csv else C.RUNS_DIR / "oof_predictions.csv"
    df = pd.read_csv(oof_csv, index_col=0)
    h1 = h1_recovery(df)
    h2 = h2_beat_grade(df)
    h3 = h3_coupling(df)
    h2b = h2_beat_grade(df, image_label="pt_resid") if "img_pt_resid" in df.columns else None
    lines = ["# H&E morphology study — results", "",
             "## H1 — recovery (OOF Spearman)", h1.round(3).to_markdown(index=False), "",
             "## H2 — beat grade (PRIMARY: image-PT prognostic beyond age+sex+grade+stage)",
             f"- n={h2['n']}, events={h2['events']}; image-PT HR {h2['image_HR']:.2f} "
             f"{h2['image_HR_ci']}, LR-test p={h2['lr_p']:.3g}, PH p={h2['ph_p']:.3g}",
             f"- C-index base {h2['c_base']:.3f} -> full {h2['c_full']:.3f}; "
             f"bootstrap OOB dC {h2['dC_oob_mean']:+.4f} CI {h2['dC_oob_ci']}",
             f"- context: RNA-PT R2 from grade alone {h2['rna_pt_R2_from_grade']:.2f} vs "
             f"from image {h2['rna_pt_R2_from_image']:.2f}",
             f"- VERDICT H2: {'image-PT ADDS beyond grade' if (h2['lr_p']<0.05 and h2['dC_oob_ci'][0]>0) else 'no added value beyond grade (honest negative)'}",
             "", "## H3 — coupling reproduction", h3["coupling"].round(3).to_markdown(index=False),
             f"\nDisagreement: {h3['disagreement']}"]
    if h2b:
        lines += ["", "## H2b — grade-residual head (PT trained orthogonal to grade)",
                  f"- image-PTresid HR {h2b['image_HR']:.2f}, LR p={h2b['lr_p']:.3g}, "
                  f"C {h2b['c_base']:.3f}->{h2b['c_full']:.3f}, dC_oob {h2b['dC_oob_mean']:+.4f} "
                  f"{h2b['dC_oob_ci']}"]
    (C.RUNS_DIR / "results_report.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
