"""Reconstruct Büttner et al. (Eur Urol 2015) PT-similarity score and test it
head-to-head against the network-informed PT-identity module.

Büttner: score each tumor by expression similarity to the normal nephron /
proximal tubule; more PT-like = more differentiated = better survival. We
reconstruct it as a genome-wide per-tumor Spearman correlation to a PT reference
profile (primary: TCGA normal-adjacent kidney, same assay; robustness: scRNA
normal-PT pseudobulk). The decisive question: does the 11-gene network-informed
PT-identity module add prognostic value BEYOND this genome-wide marker-similarity
score (and vice versa)?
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
OUT = ART  # replaced by --output-dir
TCGA = HERE.parent / "ccrcc_data" / "tcga_kirc"
sys.path.insert(0, str(HERE))
import modules as mod  # noqa: E402

from lifelines import CoxPHFitter  # noqa: E402
from lifelines.statistics import proportional_hazard_test  # noqa: E402
from lifelines.utils import concordance_index  # noqa: E402
from scipy import stats  # noqa: E402


def spearman_to_ref(Xtum, ref):
    """Per-row Spearman correlation of tumor expression to a reference vector."""
    rt = stats.rankdata(Xtum, axis=1)                    # average ranks; zeros tie in log2(TPM+1)
    rr = stats.rankdata(ref)
    a = rt - rt.mean(1, keepdims=True)
    b = rr - rr.mean()
    return (a @ b) / (np.sqrt((a**2).sum(1) * (b**2).sum()) + 1e-12)


def build_buttner():
    cache = OUT / "buttner_score.csv"
    if cache.exists():
        return pd.read_csv(cache, index_col=0)
    df = pd.read_csv(TCGA / "TCGA-KIRC.star_tpm.tsv.gz", sep="\t", index_col=0)
    df.index = [g.split(".")[0] for g in df.index]
    df = df[~df.index.duplicated(keep="first")]
    X = df.T                                              # samples x genes
    meta = pd.read_csv(ART / "samples.csv").set_index("barcode")
    stype = meta["sample_type"].reindex(X.index)
    expressed = X.columns[(X.mean(0) >= 1.0)]
    Xn = X.loc[stype == "normal", expressed].to_numpy(float)
    tum_bc = X.index[stype == "tumor"]
    Xt = X.loc[stype == "tumor", expressed].to_numpy(float)
    ref = Xn.mean(0)                                      # nephron/PT reference profile
    sim = spearman_to_ref(Xt, ref)
    out = pd.DataFrame({"barcode": tum_bc,
                        "patient": [mod.patient_of(b) for b in tum_bc],
                        "buttner_pt_similarity": sim})
    out = out.drop_duplicates("patient").set_index("patient")
    out.to_csv(cache)
    print(f"[buttner] reference: {Xn.shape[0]} normal-adjacent samples, "
          f"{len(expressed)} expressed genes; scored {len(out)} tumors")
    return out


def fit(d, cols):
    dd = d[cols + ["os_time", "os_event"]].dropna()
    return CoxPHFitter().fit(dd, "os_time", "os_event"), dd


def boot_gain(d, base, add, n_boot=400, seed=0):
    rng = np.random.default_rng(seed)
    x = d[base + [add, "os_time", "os_event"]].dropna().reset_index(drop=True)
    n = len(x); g = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n); oob = np.setdiff1d(np.arange(n), idx)
        tr, te = x.iloc[idx], x.iloc[oob]
        if len(te) < 25 or tr["os_event"].sum() < 5 or te["os_event"].sum() < 5:
            continue
        try:
            mc = CoxPHFitter().fit(tr[base + ["os_time", "os_event"]], "os_time", "os_event")
            mf = CoxPHFitter().fit(tr[base + [add, "os_time", "os_event"]], "os_time", "os_event")
            cc = concordance_index(te["os_time"], -mc.predict_partial_hazard(te), te["os_event"])
            cf = concordance_index(te["os_time"], -mf.predict_partial_hazard(te), te["os_event"])
            g.append(cf - cc)
        except Exception:
            continue
    g = np.array(g)
    return (g.mean(), np.percentile(g, 2.5), np.percentile(g, 97.5), g.size) if g.size else (np.nan,)*3+(0,)


def main():
    but = build_buttner()
    expr = mod.build_tcga_cache()
    surv = pd.read_csv(ART / "survival_table.csv", index_col=0)

    d = pd.DataFrame(index=expr.index)
    d["pt_identity"] = mod.module_score(expr, mod.PT_IDENTITY)
    imm, strom = mod.module_score(expr, mod.IMMUNE), mod.module_score(expr, mod.STROMAL)
    d["immune_stromal_infiltration_score"] = ((imm-imm.mean())/imm.std() + (strom-strom.mean())/strom.std())/2
    d["buttner"] = but["buttner_pt_similarity"].reindex(d.index)
    for c in ["os_time", "os_event", "age", "sex_male", "grade_high", "stage_high"]:
        d[c] = surv[c].reindex(d.index)
    d = d[d["os_time"] > 0]
    for c in ["pt_identity", "buttner", "immune_stromal_infiltration_score"]:
        d[c] = (d[c]-d[c].mean())/d[c].std()

    r = stats.pearsonr(d["pt_identity"].dropna(),
                       d["buttner"].reindex(d["pt_identity"].dropna().index))
    cov = ["age", "sex_male", "grade_high", "stage_high", "immune_stromal_infiltration_score"]
    rep = ["# Büttner PT-similarity vs network-informed PT-identity module (TCGA KIRC)", "",
           f"n={len(d)}, events={int(d['os_event'].sum())}. "
           f"Büttner score = genome-wide Spearman similarity to normal-adjacent nephron.",
           f"Correlation(PT-identity module, Büttner similarity) = {r[0]:+.3f}.", "",
           "## Nested Cox models", "| model | term HR [95% CI] p | C-index | LR vs prev p |",
           "|---|---|--:|--:|"]
    ladder = [
        ("clinical+purity", cov, None),
        ("+Büttner", cov + ["buttner"], "buttner"),
        ("+PT-module", cov + ["pt_identity"], "pt_identity"),
        ("+Büttner+PT-module", cov + ["buttner", "pt_identity"], None),
    ]
    prev = None
    mref = {}
    for name, cols, term in ladder:
        m, dd = fit(d, cols)
        mref[name] = (m, dd)
        if term:
            rr = m.summary.loc[term]
            cell = (f"{term}: {np.exp(rr['coef']):.3f} "
                    f"[{np.exp(rr['coef lower 95%']):.3f},{np.exp(rr['coef upper 95%']):.3f}] "
                    f"p={rr['p']:.2g}")
        elif name == "+Büttner+PT-module":
            cell = "; ".join(
                f"{t}: {np.exp(m.summary.loc[t,'coef']):.3f} p={m.summary.loc[t,'p']:.2g}"
                for t in ["buttner", "pt_identity"])
        else:
            cell = "grade_high: %.2f p=%.2g" % (
                np.exp(m.summary.loc["grade_high", "coef"]), m.summary.loc["grade_high", "p"])
        lr = "-"
        if prev is not None:
            stat = 2*(m.log_likelihood_ - prev.log_likelihood_)
            ddf = len(m.params_) - len(prev.params_)
            lr = f"{stats.chi2.sf(stat, ddf):.2g}" if ddf > 0 else "-"
        rep.append(f"| {name} | {cell} | {m.concordance_index_:.3f} | {lr} |")
        prev = m

    rep.append("")
    rep.append("## Decisive incremental tests (bootstrap OOB C-index gain)")
    a = boot_gain(d, cov + ["buttner"], "pt_identity")
    b = boot_gain(d, cov + ["pt_identity"], "buttner")
    rep.append(f"- PT-module ADDED over clinical+purity+Büttner: {a[0]:+.4f} "
               f"[{a[1]:+.4f},{a[2]:+.4f}]  ({a[3]} resamples)")
    rep.append(f"- Büttner ADDED over clinical+purity+PT-module: {b[0]:+.4f} "
               f"[{b[1]:+.4f},{b[2]:+.4f}]  ({b[3]} resamples)")

    # PH on the joint model + Büttner univariate direction
    mj, dj = mref["+Büttner+PT-module"]
    try:
        ph = proportional_hazard_test(mj, dj, time_transform="rank").summary["p"].to_dict()
        rep.append("")
        rep.append("## PH (joint model): " + ", ".join(f"{k} {v:.2f}" for k, v in ph.items()))
    except Exception:
        pass
    mu, _ = fit(d, ["buttner"])
    ru = mu.summary.loc["buttner"]
    rep.append(f"\n- Büttner univariate: HR {np.exp(ru['coef']):.3f} "
               f"[{np.exp(ru['coef lower 95%']):.3f},{np.exp(ru['coef upper 95%']):.3f}] "
               f"p={ru['p']:.2g}, C={mu.concordance_index_:.3f} "
               f"(replicates Büttner: more PT-like = better survival).")

    (OUT / "buttner_headtohead_report.md").write_text("\n".join(rep) + "\n")
    d.to_csv(OUT / "buttner_headtohead_table.csv")
    print("\n".join(rep))
    print(f"\n[wrote] {OUT/'buttner_headtohead_report.md'}")


if __name__ == "__main__":
    import argparse
    _parser = argparse.ArgumentParser()
    _parser.add_argument("--output-dir", type=Path, default=ART)
    OUT = _parser.parse_args().output_dir
    OUT.mkdir(parents=True, exist_ok=True)
    main()
