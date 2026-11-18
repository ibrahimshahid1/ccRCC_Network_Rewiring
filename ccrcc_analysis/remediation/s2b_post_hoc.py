"""S2B post hoc: leave-one-site-out influence on the random-effects summaries. See AMENDMENT_2026-11-05_S2B_post_hoc.md.
    .venv/bin/python -I ccrcc_analysis/remediation/s2b_post_hoc.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import outdir  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import meta_re as MR  # noqa: E402

OUT = outdir("s2b_site_heterogeneity")


def loo(label, sites, y, v, transform):
    rows = []
    for k, site in enumerate(sites):
        keep = np.arange(len(sites)) != k
        r = MR.random_effects(y[keep], v[keep], method="REML")
        rows.append(dict(analysis=label, left_out=site, k=int(keep.sum()), estimate=float(transform(r["mu"])), lo_hk=float(transform(r["ci_hk"][0])), hi_hk=float(transform(r["ci_hk"][1])), lo_wald=float(transform(r["ci_wald"][0])), hi_wald=float(transform(r["ci_wald"][1])), tau2=r["tau2"], I2=r["I2"], Q_p=r["Q_p"]))
    return rows


def main():
    rows = []
    hr = pd.read_csv(OUT / "site_hr_lp.csv")
    rows += loo("PT HR with fixed clinical linear predictor", hr.site.tolist(), hr.log_hr.to_numpy(), hr.se.to_numpy() ** 2, np.exp)
    full = pd.read_csv(OUT / "site_hr_full_covariates.csv")
    rows += loo("PT HR, all covariates free", full.site.tolist(), full.log_hr.to_numpy(), full.se.to_numpy() ** 2, np.exp)
    sites = pd.read_csv(OUT / "site_spearman.csv")
    for predictor in ("mil", "ridge"):
        part = sites[sites.predictor == predictor]
        rows += loo(f"{predictor} rho", part.site.tolist(), part.z.to_numpy(), part.var_fhp.to_numpy(), np.tanh)
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "post_hoc_leave_one_site_out.csv", index=False)
    pd.set_option("display.width", 200)
    print(table.round(3).to_string())


if __name__ == "__main__":
    main()
