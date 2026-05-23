"""
survival_analysis.py  --  does the silent-shifter network state predict outcome?
================================================================================

The decisive test of the silent shifters of ccRCC aggressiveness. A frozen
60-gene set (silent shifters in 3/3 TCGA aggressiveness contrasts) defines a
per-patient network score; we ask whether that score predicts survival in
TCGA KIRC, on top of grade and stage.

FROZEN-SCORE GUARANTEE
----------------------
* The 60 genes were fixed by the grade/stage/concordant contrasts BEFORE any
  survival data was touched. They are not reselected here.
* The score is a fixed computation: per-patient LIONESS-style node strength
  over the 60 genes (mean of per-gene z-scores). No survival-driven tuning,
  no sign flipping, no threshold search.
* Survival is only ever the OUTCOME, never an input to the score.

Score definition
-----------------
Per patient i, single-sample network node strength is the fast LIONESS
estimate |z_i[g]| * sum_{h in skeleton(g)} |z_i[h]|, on the shared top-k
skeleton built from tumour samples. The patient score is the mean, over the
60 silent-shifter genes, of that node strength z-scored across patients.

Analyses (overall survival; new-tumour-event-free survival as secondary):
  * Kaplan-Meier, high vs low score by median split, log-rank test
  * univariate Cox on the score
  * multivariable Cox: score + age + sex + grade + stage
  * nested model comparison: grade-only / stage-only / grade+stage /
    grade+stage+score  -- concordance index + likelihood-ratio test
  * bootstrap of the concordance-index gain from adding the score

Usage:  python survival_analysis.py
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
TCGA = HERE.parent / "ccrcc_data" / "tcga_kirc"
sys.path.insert(0, str(HERE.parent / "methodology_benchmark"))
import methodology as M  # noqa: E402

from lifelines import CoxPHFitter, KaplanMeierFitter  # noqa: E402
from lifelines.statistics import logrank_test  # noqa: E402
from lifelines.utils import concordance_index  # noqa: E402
from scipy import stats  # noqa: E402


def patient_of(barcode: str) -> str:
    return "-".join(str(barcode).split("-")[:3])


# ---------------------------------------------------------------------------
# 1. Frozen 60-gene silent-shifter network score
# ---------------------------------------------------------------------------

def compute_score():
    npz = np.load(ART / "panel.npz", allow_pickle=True)
    X = npz["X"]
    gene_ids = list(npz["gene_ids"])
    barcodes = np.array(npz["barcodes"])
    meta = pd.read_csv(ART / "samples.csv")

    tumor = (meta["sample_type"].to_numpy() == "tumor")
    Xt = X[tumor]
    bc_t = barcodes[tumor]

    ss = pd.read_csv(ART / "silent_shifters_aggressiveness.csv")
    core_ids = set(ss.loc[ss["recurrence"] == 3, "gene_id"])
    ss_idx = [i for i, g in enumerate(gene_ids) if g in core_ids]
    print(f"[score] frozen silent-shifter set: {len(ss_idx)} genes")

    # fast LIONESS-style per-sample node strength on the shared skeleton
    skel = M.build_skeleton(M.corr_matrix(Xt), M.TOPK)
    Z = np.abs(M.standardize(Xt))
    node_strength = Z * (Z @ skel.astype(float))          # samples x genes

    S = node_strength[:, ss_idx]                          # samples x 60
    S_z = (S - S.mean(0)) / S.std(0)
    score = S_z.mean(axis=1)                              # per-patient score

    return pd.DataFrame({"barcode": bc_t,
                         "patient": [patient_of(b) for b in bc_t],
                         "score": score})


# ---------------------------------------------------------------------------
# 2. Clinical / survival table
# ---------------------------------------------------------------------------

def build_table(score_df: pd.DataFrame) -> pd.DataFrame:
    meta = pd.read_csv(ART / "samples.csv")
    meta = meta[meta["sample_type"] == "tumor"].copy()
    meta["patient"] = meta["barcode"].map(patient_of)

    clin = pd.read_csv(TCGA / "TCGA-KIRC.clinical.tsv.gz", sep="\t", dtype=str)
    clin["patient"] = clin["sample"].map(patient_of)
    clin = clin.drop_duplicates("patient").set_index("patient")

    df = score_df.drop_duplicates("patient").set_index("patient")
    df["score"] = df["score"]

    # overall survival
    vital = clin["vital_status.demographic"]
    dead = (vital == "Dead")
    d2d = pd.to_numeric(clin["days_to_death.demographic"], errors="coerce")
    d2f = pd.to_numeric(clin["days_to_last_follow_up.diagnoses"], errors="coerce")
    df["os_event"] = dead.reindex(df.index).astype(float)
    os_time = np.where(dead.reindex(df.index), d2d.reindex(df.index),
                       d2f.reindex(df.index))
    df["os_time"] = os_time

    # covariates
    df["age"] = pd.to_numeric(clin["age_at_index.demographic"],
                              errors="coerce").reindex(df.index)
    df["sex_male"] = (clin["gender.demographic"] == "male").reindex(
        df.index).astype(float)

    gmeta = meta.drop_duplicates("patient").set_index("patient")
    grade = gmeta["grade"].astype(str).str.upper().str.strip()
    df["grade_high"] = grade.map(
        {"G1": 0, "G2": 0, "G3": 1, "G4": 1}).reindex(df.index)
    stage = gmeta["stage"].astype(str)
    df["stage_high"] = stage.map(
        {"Stage I": 0, "Stage II": 0, "Stage III": 1, "Stage IV": 1}
    ).reindex(df.index)

    df["score_z"] = (df["score"] - df["score"].mean()) / df["score"].std()
    df = df[(df["os_time"] > 0)]
    return df


# ---------------------------------------------------------------------------
# 3. Survival models
# ---------------------------------------------------------------------------

def cox(df, cols, dur="os_time", evt="os_event"):
    d = df[cols + [dur, evt]].dropna()
    m = CoxPHFitter()
    m.fit(d, duration_col=dur, event_col=evt)
    return m, d


def km_split(df, dur="os_time", evt="os_event"):
    d = df[["score_z", dur, evt]].dropna()
    med = d["score_z"].median()
    hi = d["score_z"] > med
    lr = logrank_test(d[dur][hi], d[dur][~hi],
                      d[evt][hi], d[evt][~hi])
    return d, hi, med, lr


def lr_test(m_full, m_red):
    stat = 2 * (m_full.log_likelihood_ - m_red.log_likelihood_)
    ddf = len(m_full.params_) - len(m_red.params_)
    return stat, ddf, stats.chi2.sf(stat, ddf)


def bootstrap_cindex_gain(df, n_boot=300, seed=0):
    """Out-of-bag bootstrap of the C-index gain from adding the score.

    Each replicate fits the clinical and clinical+score models on the in-bag
    sample and scores both on the held-out (OOB) patients -- so this is an
    honest, optimism-corrected estimate of the score's added value.
    """
    rng = np.random.default_rng(seed)
    cov = ["age", "sex_male", "grade_high", "stage_high"]
    d = df[cov + ["score_z", "os_time", "os_event"]].dropna().reset_index(
        drop=True)
    n = len(d)
    gains = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        oob = np.setdiff1d(np.arange(n), idx)
        tr, te = d.iloc[idx], d.iloc[oob]
        if len(te) < 25 or tr["os_event"].sum() < 5 or te["os_event"].sum() < 5:
            continue
        try:
            mc = CoxPHFitter().fit(tr[cov + ["os_time", "os_event"]],
                                   "os_time", "os_event")
            mf = CoxPHFitter().fit(tr[cov + ["score_z", "os_time", "os_event"]],
                                   "os_time", "os_event")
            cc = concordance_index(te["os_time"],
                                   -mc.predict_partial_hazard(te),
                                   te["os_event"])
            cf = concordance_index(te["os_time"],
                                   -mf.predict_partial_hazard(te),
                                   te["os_event"])
            gains.append(cf - cc)
        except Exception:
            continue
    g = np.array(gains)
    if g.size == 0:
        return float("nan"), float("nan"), float("nan"), 0
    return g.mean(), np.percentile(g, 2.5), np.percentile(g, 97.5), g.size


def run_endpoint(df, label, dur, evt, lines):
    lines.append(f"\n================  {label}  ================")
    n = int(df[[dur, evt]].dropna().shape[0])
    ev = int(df[evt].dropna().sum())
    lines.append(f"patients with outcome: {n}   events: {ev}")
    if ev < 15:
        lines.append("too few events -- endpoint skipped.")
        return

    # Kaplan-Meier median split
    d, hi, med, lr = km_split(df, dur, evt)
    lines.append(f"\nKaplan-Meier (median split of score):")
    lines.append(f"  high-score n={int(hi.sum())}  low-score n={int((~hi).sum())}")
    lines.append(f"  log-rank p = {lr.p_value:.4g}")

    # univariate Cox
    mu, _ = cox(df, ["score_z"], dur, evt)
    r = mu.summary.loc["score_z"]
    lines.append(f"\nunivariate Cox on score (per SD):")
    lines.append(f"  HR = {np.exp(r['coef']):.3f}  "
                 f"95% CI [{np.exp(r['coef lower 95%']):.3f}, "
                 f"{np.exp(r['coef upper 95%']):.3f}]  p = {r['p']:.4g}")
    lines.append(f"  concordance index = {mu.concordance_index_:.3f}")

    # multivariable Cox
    cov = ["age", "sex_male", "grade_high", "stage_high"]
    mm, dm = cox(df, cov + ["score_z"], dur, evt)
    r = mm.summary.loc["score_z"]
    lines.append(f"\nmultivariable Cox (score + age + sex + grade + stage), "
                 f"n={len(dm)}:")
    lines.append(f"  score HR = {np.exp(r['coef']):.3f}  "
                 f"95% CI [{np.exp(r['coef lower 95%']):.3f}, "
                 f"{np.exp(r['coef upper 95%']):.3f}]  p = {r['p']:.4g}")
    for cv in cov:
        rr = mm.summary.loc[cv]
        lines.append(f"  {cv:11s} HR = {np.exp(rr['coef']):.3f}  "
                     f"p = {rr['p']:.4g}")

    # nested model comparison
    lines.append(f"\nmodel comparison (concordance index):")
    models = {
        "grade only":          ["grade_high"],
        "stage only":          ["stage_high"],
        "grade + stage":       ["grade_high", "stage_high"],
        "grade + stage + age + sex": cov,
        "clinical + score":    cov + ["score_z"],
    }
    fits = {}
    for name, cols in models.items():
        m, dd = cox(df, cols, dur, evt)
        fits[name] = m
        lines.append(f"  {name:28s} C-index = {m.concordance_index_:.3f}")

    stat, ddf, p = lr_test(fits["clinical + score"],
                           fits["grade + stage + age + sex"])
    lines.append(f"\nlikelihood-ratio test, adding score to the clinical model:")
    lines.append(f"  LR chi2 = {stat:.3f}  df = {ddf}  p = {p:.4g}")

    if evt == "os_event":
        mg, lo, hi_, k = bootstrap_cindex_gain(df)
        lines.append(f"\nbootstrap ({k} resamples) C-index gain from the score:")
        lines.append(f"  mean = {mg:+.4f}  95% CI [{lo:+.4f}, {hi_:+.4f}]")
        return d, hi, med  # for the KM plot


def main() -> None:
    score_df = compute_score()
    df = build_table(score_df)
    print(f"[surv] survival table: {len(df)} patients "
          f"({int(df['os_event'].sum())} deaths)")

    lines = ["SILENT-SHIFTER NETWORK SCORE -- TCGA KIRC SURVIVAL ANALYSIS",
             "frozen 60-gene set; score computed before any survival data used"]

    km = run_endpoint(df, "OVERALL SURVIVAL", "os_time", "os_event", lines)

    report = "\n".join(lines)
    print(report)
    (ART / "survival_report.txt").write_text(report + "\n")
    df.to_csv(ART / "survival_table.csv")
    print(f"\n[surv] wrote {ART/'survival_report.txt'} and survival_table.csv")

    # Kaplan-Meier plot
    if km is not None:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        d, hi, med = km
        fig, ax = plt.subplots(figsize=(6.2, 4.6))
        for mask, lab, col in [(hi, "high score", "#c0392b"),
                               (~hi, "low score", "#2c7fb8")]:
            k = KaplanMeierFitter()
            k.fit(d["os_time"][mask], d["os_event"][mask], label=lab)
            k.plot_survival_function(ax=ax, ci_show=True, color=col)
        ax.set_title("TCGA KIRC overall survival\nby silent-shifter network score "
                     "(median split)")
        ax.set_xlabel("days")
        ax.set_ylabel("survival probability")
        fig.tight_layout()
        fig.savefig(ART / "km_overall_survival.png", dpi=130)
        print(f"[surv] wrote {ART/'km_overall_survival.png'}")


if __name__ == "__main__":
    main()
