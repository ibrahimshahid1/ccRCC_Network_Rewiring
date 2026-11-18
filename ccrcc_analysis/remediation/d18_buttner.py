"""D18: Buttner PT-similarity head-to-head with tie-aware ranks and an equivalence margin.
    OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d18_buttner.py
"""
from __future__ import annotations

import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, OUT_ROOT, TCGA, XPS, outdir, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from lifelines.utils import concordance_index  # noqa: E402
from scipy import stats  # noqa: E402

import buttner_headtohead as BH  # noqa: E402
import bulk_io as B  # noqa: E402
import modules as mod  # noqa: E402
import nephron_index as NI  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
OUT = outdir("d18_buttner")
MARGIN = 0.01
COV = ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"]


def double_argsort(Xtum, ref):
    rt = Xtum.argsort(1).argsort(1).astype(float)
    rr = ref.argsort().argsort().astype(float)
    a = rt - rt.mean(1, keepdims=True)
    b = rr - rr.mean()
    return (a @ b) / (np.sqrt((a**2).sum(1) * (b**2).sum()) + 1e-12)


def gain(d, base, add, n_boot=400, seed=SEED):
    rng = np.random.default_rng(seed)
    x = d[base + [add, "os_time", "os_event"]].dropna().reset_index(drop=True)
    n = len(x)
    values = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        oob = np.setdiff1d(np.arange(n), idx)
        tr, te = x.iloc[idx], x.iloc[oob]
        if len(te) < 25 or te.os_event.sum() < 5:
            continue
        mc = CoxPHFitter().fit(tr[base + ["os_time", "os_event"]], "os_time", "os_event")
        mf = CoxPHFitter().fit(tr[base + [add, "os_time", "os_event"]], "os_time", "os_event")
        values.append(concordance_index(te.os_time, -mf.predict_partial_hazard(te), te.os_event) - concordance_index(te.os_time, -mc.predict_partial_hazard(te), te.os_event))
    v = np.array(values)
    return dict(mean=float(v.mean()), ci95_lo=float(np.percentile(v, 2.5)), ci95_hi=float(np.percentile(v, 97.5)), ci90_lo=float(np.percentile(v, 5)), ci90_hi=float(np.percentile(v, 95)),
                inside_margin_90=bool(np.percentile(v, 5) > -MARGIN and np.percentile(v, 95) < MARGIN), resamples=len(v), n=n, events=int(x.os_event.sum()))


def main():
    tumor_log, normal_log = B.tcga_split()
    tumor_tpm = np.power(2.0, tumor_log.astype(np.float64)) - 1
    normal_tpm = np.power(2.0, normal_log.astype(np.float64)) - 1
    all_samples = pd.concat([tumor_log, normal_log])
    expressed = all_samples.columns[all_samples.mean(0) >= 1.0]
    print("expressed genes", len(expressed), flush=True)
    Xt = tumor_log[expressed].to_numpy(float)
    Xn = normal_log[expressed].to_numpy(float)
    ref_all = Xn.mean(0)
    cortical = NI.cortical_normals(normal_tpm)
    ref_ctx = normal_log.loc[cortical, expressed].to_numpy(float).mean(0)
    scores = pd.DataFrame(dict(buttner_old_ranks=double_argsort(Xt, ref_all), buttner=BH.spearman_to_ref(Xt, ref_all), buttner_cortical=BH.spearman_to_ref(Xt, ref_ctx)), index=tumor_log.index)
    ties = float((Xt == 0).mean())
    scores.to_csv(OUT / "buttner_scores.csv")
    saved = pd.read_csv(ART / "buttner_score.csv", index_col=0)
    tie_check = dict(share_of_zero_expression_values=ties, pearson_saved_vs_old_ranks=float(np.corrcoef(saved.buttner_pt_similarity.reindex(scores.index), scores.buttner_old_ranks)[0, 1]),
                     pearson_new_vs_old=float(np.corrcoef(scores.buttner, scores.buttner_old_ranks)[0, 1]), mean_abs_diff=float((scores.buttner - scores.buttner_old_ranks).abs().mean()))
    survival = pd.read_csv(ART / "survival_full_table.csv", index_col=0)
    frozen = pd.read_csv(XPS.parents[1] / "pt_morphology_labels.csv", index_col=0)
    tumor_table = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", index_col=0)
    d = survival[COV + ["os_time", "os_event"]].join(frozen.pt_identity_no_fbp1.rename("pt")).join(scores).join(tumor_table[["I_log", "f_cons"]])
    complete = d.dropna(subset=COV + ["pt", "buttner", "os_time", "os_event"]).copy()
    complete = complete[complete.os_time > 0]
    for c in ("pt", "buttner", "buttner_old_ranks", "buttner_cortical", "I_log"):
        complete[c] = (complete[c] - complete[c].mean()) / complete[c].std(ddof=0)
    rows = []
    for label, cols in (("Buttner only", ["buttner"]), ("Buttner old ranks only", ["buttner_old_ranks"]), ("Buttner cortical reference", ["buttner_cortical"]), ("PT only", ["pt"]), ("Both", ["pt", "buttner"]), ("Both, cortical reference", ["pt", "buttner_cortical"]), ("Buttner + nephron index", ["buttner", "I_log"])):
        m = CoxPHFitter().fit(complete[COV + cols + ["os_time", "os_event"]], "os_time", "os_event")
        for term in cols:
            s = m.summary.loc[term]
            rows.append(dict(model=label, term=term, n=len(complete), events=int(complete.os_event.sum()), HR=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"])), c=float(m.concordance_index_)))
    cox = pd.DataFrame(rows)
    cox.to_csv(OUT / "cox_models.csv", index=False)
    contrasts = []
    for label, base, add in (("PT over clinical+ABSOLUTE+Buttner", COV + ["buttner"], "pt"), ("Buttner over clinical+ABSOLUTE+PT", COV + ["pt"], "buttner"),
                             ("PT over clinical+ABSOLUTE+Buttner cortical", COV + ["buttner_cortical"], "pt"), ("Buttner cortical over clinical+ABSOLUTE+PT", COV + ["pt"], "buttner_cortical")):
        contrasts.append(dict(contrast=label, margin=MARGIN, **gain(complete, base, add)))
    contrasts = pd.DataFrame(contrasts)
    contrasts.to_csv(OUT / "equivalence_contrasts.csv", index=False)
    correlations = dict(pt_vs_buttner=float(complete[["pt", "buttner"]].corr().iloc[0, 1]), buttner_vs_index=float(stats.spearmanr(complete.buttner, complete.I_log).statistic),
                        buttner_cortical_vs_index=float(stats.spearmanr(complete.buttner_cortical, complete.I_log).statistic), pt_vs_buttner_cortical=float(complete[["pt", "buttner_cortical"]].corr().iloc[0, 1]))
    pd.Series({**tie_check, **correlations}).to_csv(OUT / "buttner_checks.csv", header=False)
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d18_buttner.py", SEED,
                 [ART / "buttner_score.csv", ART / "survival_full_table.csv", TCGA / "TCGA-KIRC.star_tpm.tsv.gz"],
                 purpose="Tie-aware Buttner similarity, head-to-head with PT, equivalence margin of 0.01 delta C. Spec: SPEC_2026-11-05_D18.md.")
    pd.set_option("display.width", 200)
    print(tie_check, correlations)
    print(cox.round(3).to_string())
    print(contrasts.round(4).to_string())


if __name__ == "__main__":
    main()
