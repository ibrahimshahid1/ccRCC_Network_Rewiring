"""S3: sample sizes for the analysis plan in report 12, by the Fisher z approximation. A calculation with no data.
    .venv/bin/python -I ccrcc_analysis/remediation/s3_power_plan.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import outdir, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

OUT = outdir("hypoxia")


def required_n(r, power=0.80, alpha=0.05, covariates=0):
    za, zb = stats.norm.ppf(1 - alpha / 2), stats.norm.ppf(power)
    return int(np.ceil(((za + zb) / np.arctanh(r)) ** 2 + 3 + covariates))


def events_for_hr(hr, power=0.80, alpha=0.05):
    za, zb = stats.norm.ppf(1 - alpha / 2), stats.norm.ppf(power)
    return int(np.ceil(((za + zb) / np.log(hr)) ** 2))


def power_at(r, n, alpha=0.05, covariates=0):
    za = stats.norm.ppf(1 - alpha / 2)
    return float(stats.norm.sf(za - np.arctanh(r) * np.sqrt(n - 3 - covariates)))


def main():
    rows = []
    for r, purpose in ((0.20, "minimal partial r in the spec"), (0.30, "tumor-region hypoxia with immune state"), (0.40, "tracer or pimonidazole with signature")):
        rows.append(dict(purpose=purpose, effect=f"partial r {r:.2f}", effect_value=r, required_n=required_n(r, covariates=8), power=0.80))
    for hr, purpose in ((0.65, "PT-sized effect per SD"), (1.25, "hypoxia term per SD"), (1.40, "hypoxia term per SD, larger")):
        rows.append(dict(purpose=purpose, effect=f"HR {hr:.2f}", effect_value=hr, required_n=events_for_hr(hr), power=0.80))
    for n, name in ((110, "CPTAC"), (101, "E-MTAB-1980"), (483, "TCGA complete cases")):
        for r in (0.20, 0.30):
            rows.append(dict(purpose=f"available power, {name}", effect=f"partial r {r:.2f}", effect_value=r, required_n=n, power=power_at(r, n, covariates=8)))
    pd.DataFrame(rows).to_csv(OUT / "power_plan.csv", index=False)
    curve = pd.DataFrame([dict(n=n, r=r, power=power_at(r, n, covariates=8)) for n in range(30, 1001, 10) for r in (0.15, 0.20, 0.30, 0.40)])
    curve.to_csv(OUT / "power_curve.csv", index=False)
    print(pd.DataFrame(rows).round(3).to_string())


if __name__ == "__main__":
    main()
