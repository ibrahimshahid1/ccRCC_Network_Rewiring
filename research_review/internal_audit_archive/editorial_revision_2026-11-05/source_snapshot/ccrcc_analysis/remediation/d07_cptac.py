"""D07 and D30: CPTAC survival, penalized checks for 21 events, RNA scale defect.
    .venv/bin/python ccrcc_analysis/remediation/d07_cptac.py
"""
from __future__ import annotations

import json
import subprocess
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, CPTAC, OUT_ROOT, REPO, outdir, upsert_claims, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from scipy import stats  # noqa: E402

import cptac_external as CE  # noqa: E402
import firth_cox as FC  # noqa: E402
import modules as mod  # noqa: E402
import nephron_index as NI  # noqa: E402
from cptac_io import load_omic  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
OUT = outdir("d07_cptac")
SCRIPT = Path(__file__)
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
COV = ["age", "sex_male", "grade_high", "stage_high"]


def z(s):
    return (s - s.mean()) / s.std(ddof=0)


def fit_row(frame, score, label, penalizers=(0.0, 0.05, 0.2)):
    d = frame[[score] + COV + ["os_time", "os_event"]].dropna()
    d = d[d.os_time > 0].copy()
    d[score] = z(d[score])
    d["age"] = z(d.age)
    rows = []
    for penalizer in penalizers:
        model = CoxPHFitter(penalizer=penalizer, l1_ratio=0.0).fit(d, "os_time", "os_event")
        s = model.summary.loc[score]
        rows.append(dict(score=label, method=f"Cox ridge penalizer {penalizer}" if penalizer else "Cox unpenalized", n=len(d), events=int(d.os_event.sum()),
                         events_per_parameter=float(d.os_event.sum() / 5), HR=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"])), c=float(model.concordance_index_)))
    Xmat = d[[score] + COV].to_numpy(float)
    beta, lo, hi, _ = FC.profile_interval(Xmat, d.os_time.to_numpy(float), d.os_event.to_numpy(float), 0)
    rows.append(dict(score=label, method="Firth penalized, profile likelihood", n=len(d), events=int(d.os_event.sum()), events_per_parameter=float(d.os_event.sum() / 5),
                     HR=float(np.exp(beta)), lo=float(np.exp(lo)), hi=float(np.exp(hi))))
    # Univariate unpenalized, for reference.
    u = d[[score, "os_time", "os_event"]]
    m = CoxPHFitter().fit(u, "os_time", "os_event")
    s = m.summary.loc[score]
    rows.append(dict(score=label, method="Cox unpenalized, univariate", n=len(u), events=int(u.os_event.sum()), events_per_parameter=float(u.os_event.sum()),
                     HR=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"])), c=float(m.concordance_index_)))
    return rows


def main():
    clin = CE.clinical()
    linear, _ = load_omic("transcriptomics.csv", mod.GENE_UNIVERSE, rna_scale="linear")
    protein, _ = load_omic("proteomics.csv", mod.GENE_UNIVERSE)
    cohort = NI.load_cohort("CPTAC")
    tumor_log = cohort["tumor_log"]
    table = clin.copy()
    table["pt_repo_linear"] = CE.score(linear, PT).reindex(table.index)
    table["pt_log2_fpkm"] = mod.module_score(np.log2(linear[PT] + 1), PT).reindex(table.index)
    table["pt_log2_tpm"] = mod.module_score(tumor_log, PT).reindex(table.index)
    table["pt_full_repo_linear"] = CE.score(linear, mod.PT_IDENTITY).reindex(table.index)
    table["pt_full_log2_tpm"] = mod.module_score(tumor_log, mod.PT_IDENTITY).reindex(table.index)
    table["pt_protein"] = CE.score(protein, PT).reindex(table.index)
    table["hif_repo_linear"] = CE.score(linear, mod.HYPOXIA_GLYCOLYSIS).reindex(table.index)
    table["hif_log2_tpm"] = mod.module_score(tumor_log, mod.HYPOXIA_GLYCOLYSIS).reindex(table.index)
    rows = []
    for score, label in (("pt_repo_linear", "PT no-FBP1, linear FPKM (repository)"), ("pt_log2_fpkm", "PT no-FBP1, log2(FPKM+1)"),
                         ("pt_log2_tpm", "PT no-FBP1, log2(TPM+1), TCGA definition"), ("pt_full_repo_linear", "PT full, linear FPKM (repository)"),
                         ("pt_full_log2_tpm", "PT full, log2(TPM+1)"), ("pt_protein", "PT no-FBP1, protein"),
                         ("hif_repo_linear", "HIF/glycolysis, linear FPKM (repository)"), ("hif_log2_tpm", "HIF/glycolysis, log2(TPM+1)")):
        rows += fit_row(table, score, label)
    result = pd.DataFrame(rows)
    # Linear-versus-log contrast for the same score.
    agreement = dict(pearson_linear_vs_log=float(table[["pt_repo_linear", "pt_log2_tpm"]].corr().iloc[0, 1]),
                     spearman_linear_vs_log=float(table[["pt_repo_linear", "pt_log2_tpm"]].corr(method="spearman").iloc[0, 1]))
    # What drives the linear score: gene share of score variance.
    z_linear = (linear[PT] - linear[PT].mean(0)) / linear[PT].std(0)
    gene_variation = pd.DataFrame(dict(gene=PT, cv_linear=(linear[PT].std(0) / linear[PT].mean(0)).values,
                                       r_gene_with_linear_score=[float(np.corrcoef(z_linear[g], z_linear.mean(axis=1))[0, 1]) for g in PT],
                                       skew_linear=[float(stats.skew(linear[g])) for g in PT]))
    gene_variation.to_csv(OUT / "linear_score_gene_structure.csv", index=False)
    # Influence: leave-one-event-out range for the two PT scales.
    influence_rows = []
    for score in ("pt_repo_linear", "pt_log2_tpm"):
        d = table[[score] + COV + ["os_time", "os_event"]].dropna()
        d = d[d.os_time > 0].copy()
        values = []
        for patient in d.index:
            part = d.drop(index=patient).copy()
            part[score] = z(part[score])
            part["age"] = z(part.age)
            values.append(float(np.exp(CoxPHFitter().fit(part, "os_time", "os_event").params_[score])))
        influence_rows.append(dict(score=score, loo_hr_min=min(values), loo_hr_max=max(values)))
    # Phenotype flag and nephron index sensitivities on the TCGA-definition score.
    tumor_table = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "tumor_table_CPTAC.csv", index_col=0)
    extra = table.join(tumor_table[["I_log", "f_cons", "flag_non_ccrcc_phenotype"]])
    sensitivities = []
    for label, frame in (("all", extra), ("phenotype flag excluded", extra[~extra.flag_non_ccrcc_phenotype.fillna(False).astype(bool)])):
        for score in ("pt_repo_linear", "pt_log2_tpm"):
            d = frame[[score] + COV + ["os_time", "os_event"]].dropna()
            d = d[d.os_time > 0].copy()
            d[score] = z(d[score])
            d["age"] = z(d.age)
            model = CoxPHFitter().fit(d, "os_time", "os_event")
            s = model.summary.loc[score]
            sensitivities.append(dict(subset=label, score=score, n=len(d), events=int(d.os_event.sum()), HR=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"]))))
    pd.DataFrame(sensitivities).to_csv(OUT / "phenotype_sensitivity.csv", index=False)
    # Axis correlations on both scales, as used in therapeutic and alignment reports.
    axes = {**mod.THERAPEUTIC, **mod.PUBLISHED, "hif_target": mod.HIF_TARGET, "glycolysis": mod.GLYCOLYSIS, "emt": mod.EMT, "immune": mod.IMMUNE, "stromal": mod.STROMAL}
    axis_rows = []
    for name, genes in axes.items():
        present = [g for g in genes if g in linear.columns]
        a = CE.score(linear, present)
        b = mod.module_score(tumor_log, present)
        r_lin = stats.pearsonr(table.pt_repo_linear.reindex(a.index), a)
        r_log = stats.pearsonr(table.pt_log2_tpm.reindex(b.index), b)
        axis_rows.append(dict(axis=name, r_linear_repo=float(r_lin.statistic), p_linear=float(r_lin.pvalue), r_log2=float(r_log.statistic), p_log2=float(r_log.pvalue), n=len(a)))
    axis_table = pd.DataFrame(axis_rows)
    axis_table.to_csv(OUT / "axis_correlations_linear_vs_log.csv", index=False)
    # Pre-fix artifact, on the record.
    previous = subprocess.check_output(["git", "-C", str(REPO), "show", "HEAD~1:ccrcc_analysis/artifacts/cptac_external_report.md"], text=True)
    (OUT / "pre_head_cptac_external_report.md").write_text(previous)
    result.to_csv(OUT / "cptac_survival_estimates.csv", index=False)
    pd.DataFrame(influence_rows).to_csv(OUT / "leave_one_out_range.csv", index=False)
    (OUT / "scale_agreement.json").write_text(json.dumps(agreement, indent=1))
    write_readme(OUT, ".venv/bin/python ccrcc_analysis/remediation/d07_cptac.py", SEED,
                 [CPTAC / "transcriptomics.csv", CPTAC / "proteomics.csv", CPTAC / "clinical.csv", OUT_ROOT / "d02a_nephron_index" / "tumor_table_CPTAC.csv"],
                 purpose="D07 penalized Cox for sparse events and D30 RNA scale. Estimates and intervals are the result.",
                 notes="The CPTAC transcriptomics file is linear (per-sample totals near 5e5); the repository z-scores it unlogged. TCGA scores are built from log2(TPM+1).")
    pd.set_option("display.width", 200, "display.max_colwidth", 60, "display.max_rows", 100)
    print(result.round(3).to_string())
    print(agreement)
    print(gene_variation.round(3).to_string())
    print(pd.DataFrame(influence_rows).round(3).to_string())
    print(pd.DataFrame(sensitivities).round(3).to_string())
    print(axis_table.round(3).to_string())
    print("\n".join(line for line in previous.splitlines() if "age/sex" in line or line.startswith("###"))[:900])


if __name__ == "__main__":
    main()
