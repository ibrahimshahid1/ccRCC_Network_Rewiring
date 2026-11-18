"""D02 post hoc sensitivity: index without intercalated-cell genes, UMOD alone, and per-gene benign tracking.
    OMP_NUM_THREADS=1 .venv/bin/python ccrcc_analysis/remediation/d02_index_sensitivity.py
"""
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, outdir  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from scipy import stats  # noqa: E402

import modules as mod  # noqa: E402
import nephron_index as NI  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
OUT = outdir("d02_verdict")
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
COV = {"TCGA": ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"], "CPTAC": ["age", "sex_male", "grade_high", "stage_high"]}


def main():
    segments = NI.frozen_genes()
    no_ic = sorted({g for name, genes in segments.items() if name != "IC" for g in genes})
    rows, gene_rows = [], []
    rng = np.random.default_rng(SEED)
    for cohort in ("TCGA", "CPTAC"):
        data = NI.load_cohort(cohort)
        table = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / f"tumor_table_{cohort}.csv", index_col=0)
        tl = data["tumor_log"].loc[table.index]
        indices = {"index without IC genes": NI.z_index(tl, no_ic), "UMOD alone": tl["UMOD"]}
        pt = table.pt.to_numpy(float)
        for name, values in indices.items():
            v = values.to_numpy(float)
            boot = [stats.spearmanr(pt[i], v[i]).statistic for i in (rng.integers(0, len(v), len(v)) for _ in range(1000))]
            frame = table[["pt", "os_time", "os_event"] + COV[cohort]].copy()
            frame["extra"] = values
            frame = frame.dropna()
            frame = frame[frame.os_time > 0]
            frame["pt"] = (frame.pt - frame.pt.mean()) / frame.pt.std(ddof=0)
            frame["extra"] = (frame.extra - frame.extra.mean()) / frame.extra.std(ddof=0)
            s = CoxPHFitter().fit(frame, "os_time", "os_event").summary.loc["pt"]
            rows.append(dict(cohort=cohort, index=name, n=len(v), spearman_pt=float(stats.spearmanr(pt, v).statistic), ci_lo=float(np.percentile(boot, 2.5)), ci_hi=float(np.percentile(boot, 97.5)),
                             hr_pt_adjusted=float(np.exp(s["coef"])), hr_lo=float(np.exp(s["coef lower 95%"])), hr_hi=float(np.exp(s["coef upper 95%"])), cox_n=len(frame), cox_events=int(frame.os_event.sum())))
        for gene in PT:
            gene_rows.append(dict(cohort=cohort, gene=gene, spearman_with_umod=float(stats.spearmanr(tl[gene], tl["UMOD"]).statistic), spearman_with_index_no_ic=float(stats.spearmanr(tl[gene], indices["index without IC genes"]).statistic)))
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "index_sensitivity.csv", index=False)
    genes = pd.DataFrame(gene_rows)
    genes.to_csv(OUT / "pt_gene_vs_umod.csv", index=False)
    pd.set_option("display.width", 200)
    print(table.round(3).to_string())
    print(genes.pivot(index="gene", columns="cohort", values=["spearman_with_umod", "spearman_with_index_no_ic"]).round(3).to_string())


if __name__ == "__main__":
    main()
