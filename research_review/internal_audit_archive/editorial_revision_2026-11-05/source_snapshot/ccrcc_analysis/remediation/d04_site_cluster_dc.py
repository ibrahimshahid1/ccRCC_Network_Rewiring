"""D04 sensitivity: delta C with whole sites out of bag, and index versus purity for D02.
    OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d04_site_cluster_dc.py
"""
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, XPS, outdir  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from lifelines.utils import concordance_index  # noqa: E402
from scipy import stats  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
OUT = outdir("d04_h2_nested")
COV = ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"]
MODELS = {"base": [], "rna": ["rna_pt"], "img": ["img_pt"], "both": ["rna_pt", "img_pt"]}
CONTRASTS = [("image PT beyond clinical+ABSOLUTE", "img", "base"), ("RNA PT beyond clinical+ABSOLUTE", "rna", "base"), ("image PT beyond RNA PT", "both", "rna"), ("RNA PT beyond image PT", "both", "img")]


def z(x):
    return (x - x.mean()) / x.std(ddof=0)


def main():
    oof = pd.read_csv(XPS / "oof_abmil.csv", index_col=0).rename(columns={"img_pt_identity_no_fbp1": "img_pt", "rna_pt_identity_no_fbp1": "rna_pt"})
    d = oof.dropna(subset=COV + ["os_time", "os_event", "rna_pt", "img_pt"])
    d = d[d.os_time > 0].copy()
    for column in ("rna_pt", "img_pt", "age", "purity_absolute"):
        d[column] = z(d[column])
    sites = d.tss.to_numpy()
    unique = np.unique(sites)
    index = {s: np.flatnonzero(sites == s) for s in unique}
    rng = np.random.default_rng(SEED)
    store = {label: [] for label, _, _ in CONTRASTS}
    used = 0
    for _ in range(400):
        drawn = rng.choice(unique, len(unique))
        out_sites = np.setdiff1d(unique, drawn)
        if len(out_sites) == 0:
            continue
        test_idx = np.concatenate([index[s] for s in out_sites])
        if d.iloc[test_idx].os_event.sum() < 10:
            continue
        train = d.iloc[np.concatenate([index[s] for s in drawn])]
        test = d.iloc[test_idx]
        c = {}
        try:
            for name, terms in MODELS.items():
                model = CoxPHFitter().fit(train[COV + terms + ["os_time", "os_event"]], "os_time", "os_event")
                c[name] = concordance_index(test.os_time, -model.predict_partial_hazard(test), test.os_event)
        except Exception:
            continue
        used += 1
        for label, full, reduced in CONTRASTS:
            store[label].append(c[full] - c[reduced])
    rows = [dict(contrast=label, resamples=used, delta_c_mean=float(np.mean(v)), ci_lo=float(np.percentile(v, 2.5)), ci_hi=float(np.percentile(v, 97.5)), n=len(d), events=int(d.os_event.sum())) for label, v in store.items()]
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "delta_c_site_cluster.csv", index=False)
    print(table.round(4).to_string())

    verdict = outdir("d02_verdict")
    tumor = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", index_col=0)
    frame = tumor.dropna(subset=["purity_absolute"])
    purity_rows = []
    for column in ("I_log", "f_cons", "pt"):
        a, b = frame[column].to_numpy(float), frame.purity_absolute.to_numpy(float)
        boot = [stats.spearmanr(a[i], b[i]).statistic for i in (rng.integers(0, len(a), len(a)) for _ in range(1000))]
        purity_rows.append(dict(variable=column, n=len(frame), spearman_with_absolute=float(stats.spearmanr(a, b).statistic), ci_lo=float(np.percentile(boot, 2.5)), ci_hi=float(np.percentile(boot, 97.5))))
    purity = pd.DataFrame(purity_rows)
    purity.to_csv(verdict / "index_vs_absolute.csv", index=False)
    print(purity.round(3).to_string())


if __name__ == "__main__":
    main()
