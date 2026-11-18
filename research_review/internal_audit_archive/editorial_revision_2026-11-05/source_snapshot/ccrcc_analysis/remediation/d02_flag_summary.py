"""D02 post hoc: describe the tumor-labelled samples lacking CA9 and NDUFA4L2. Flag only; no pathology was reviewed.
    .venv/bin/python ccrcc_analysis/remediation/d02_flag_summary.py
"""
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, OUT_ROOT, TCGA, XPS, outdir  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402

import nephron_index as NI  # noqa: E402

warnings.filterwarnings("ignore")
OUT = outdir("d02_verdict")


def main():
    t = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", index_col=0)
    flag = t.flag_non_ccrcc_phenotype.astype(bool)
    rows = [dict(metric="n", flagged=int(flag.sum()), unflagged=int((~flag).sum())),
            dict(metric="mean PT", flagged=float(t.pt[flag].mean()), unflagged=float(t.pt[~flag].mean())),
            dict(metric="event rate", flagged=float(t.os_event[flag].mean()), unflagged=float(t.os_event[~flag].mean())),
            dict(metric="high grade share", flagged=float(t.grade_high[flag].mean()), unflagged=float(t.grade_high[~flag].mean())),
            dict(metric="high stage share", flagged=float(t.stage_high[flag].mean()), unflagged=float(t.stage_high[~flag].mean())),
            dict(metric="median f_cons", flagged=float(t.f_cons[flag].median()), unflagged=float(t.f_cons[~flag].median())),
            dict(metric="median ABSOLUTE", flagged=float(t.purity_absolute[flag].median()), unflagged=float(t.purity_absolute[~flag].median()))]
    d = t[["os_time", "os_event", "age", "sex_male", "grade_high", "stage_high"]].assign(flag=flag.astype(float)).dropna()
    d = d[d.os_time > 0]
    s = CoxPHFitter().fit(d, "os_time", "os_event").summary.loc["flag"]
    rows.append(dict(metric="adjusted HR flagged vs unflagged", flagged=float(np.exp(s["coef"])), unflagged=np.nan, lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"])), n=len(d), events=int(d.os_event.sum())))
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "phenotype_flag_summary.csv", index=False)
    clinical = pd.read_csv(TCGA / "KIRC_clinicalMatrix", sep="\t", low_memory=False)
    columns = [c for c in clinical.columns if "histolog" in c.lower()]
    print(columns)
    id_col = clinical.columns[0]
    clinical["patient"] = clinical[id_col].astype(str).str[:12]
    clinical = clinical.drop_duplicates("patient").set_index("patient")
    for c in columns[:3]:
        print(pd.crosstab(clinical[c].reindex(t.index).fillna("missing"), flag).to_string())
    pd.set_option("display.width", 200)
    print(table.round(3).to_string())


if __name__ == "__main__":
    main()
