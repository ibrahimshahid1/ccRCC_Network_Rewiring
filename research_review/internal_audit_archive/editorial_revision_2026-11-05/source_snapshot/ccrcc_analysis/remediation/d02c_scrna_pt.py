"""D02(c): do malignant cells express the PT genes? Patient is the unit (n=7 tumors, 3 PT-A donors).
    .venv/bin/python ccrcc_analysis/remediation/d02c_scrna_pt.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, outdir, upsert_claims, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import modules as mod  # noqa: E402
import sc_raw  # noqa: E402

SEED = 20261105
OUT = outdir("d02c_scrna_pt")
SCRIPT = Path(__file__)
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
TABLE = OUT_ROOT / "d02_scrna_tables" / "pseudobulk_cp10k.npz"
META = OUT_ROOT / "d02_scrna_tables" / "pseudobulk_meta.csv"
AMBIENT_TYPES = ["Tcell", "Tcell_CD8", "Macro"]   # same-sample cells that do not make PT transcripts


def main():
    rng = np.random.default_rng(SEED)
    data = np.load(TABLE, allow_pickle=True)
    genes = np.array([str(g) for g in data["genes"]])
    index = {g: i for i, g in enumerate(genes)}
    means, detect = data["mean_cp10k"], data["detect_frac"]
    meta = pd.read_csv(META).set_index("group").loc[[str(g) for g in data["groups"]]].reset_index()

    # Gene-level table per patient.
    rows = []
    tumor = meta[(meta.dataset == "ccRCC") & (meta.anno == "Tumor")]
    normal = meta[(meta.dataset == "normal") & (meta.anno == "PT-A") & (meta.cells >= 100)]
    pooled_normal = meta[(meta.dataset == "normal") & meta.anno.isin(["PT-A", "PT-B", "PT-C"]) & (meta.cells >= 20)]
    for gene in PT:
        g = index[gene]
        normal_mean = float(np.mean(means[normal.index, g]))
        normal_values = means[normal.index, g]
        for _, row in tumor.iterrows():
            ambient_rows = meta[(meta.dataset == "ccRCC") & (meta.patient == row.patient) & meta.anno.isin(AMBIENT_TYPES) & (meta.cells >= 20)]
            ambient_mean = float(np.average(means[ambient_rows.index, g], weights=ambient_rows.cells)) if len(ambient_rows) else np.nan
            tumor_mean = float(means[row.name, g])
            rows.append(dict(gene=gene, patient=row.patient, cells=int(row.cells), median_umi=row.median_umi,
                             malignant_cp10k=tumor_mean, malignant_detect=float(detect[row.name, g]),
                             ambient_proxy_cp10k=ambient_mean, ambient_proxy_cells=int(ambient_rows.cells.sum()),
                             malignant_over_ambient=tumor_mean / max(ambient_mean, 1e-3), benign_pt_a_mean_cp10k=normal_mean,
                             malignant_over_benign=tumor_mean / max(normal_mean, 1e-3)))
    per_patient = pd.DataFrame(rows)
    per_patient.to_csv(OUT / "pt_gene_per_patient.csv", index=False)

    # Paired comparisons in the donors with both compartments.
    paired = []
    for donor in ("SS_2017", "SS_2022"):
        t = meta[(meta.dataset == "ccRCC") & (meta.anno == "Tumor") & (meta.patient == donor)]
        n = meta[(meta.dataset == "normal") & (meta.anno == "PT-A") & (meta.patient == donor)]
        for gene in PT:
            paired.append(dict(donor=donor, gene=gene, malignant=float(means[t.index[0], index[gene]]), benign=float(means[n.index[0], index[gene]])))
    pd.DataFrame(paired).to_csv(OUT / "pt_gene_paired_donors.csv", index=False)

    summary = per_patient.groupby("gene").agg(
        malignant_cp10k_median=("malignant_cp10k", "median"), malignant_cp10k_min=("malignant_cp10k", "min"),
        malignant_cp10k_max=("malignant_cp10k", "max"), detect_median=("malignant_detect", "median"),
        ambient_median=("ambient_proxy_cp10k", "median"), ratio_ambient_median=("malignant_over_ambient", "median"),
        benign=("benign_pt_a_mean_cp10k", "first"), ratio_benign_median=("malignant_over_benign", "median"),
        patients_over_3fold_ambient=("malignant_over_ambient", lambda s: int((s >= 3).sum()))).reindex(PT)
    summary.to_csv(OUT / "pt_gene_summary.csv")
    genes_passing = int((summary.patients_over_3fold_ambient >= 5).sum())

    # Patient-level malignant PT score with a cell-level bootstrap.
    annotation = sc_raw.load_annotations()
    keep = (annotation.dataset == "ccRCC") & (annotation.anno == "Tumor") | (annotation.dataset == "normal") & (annotation.anno == "PT-A")
    counts, aligned, symbols = sc_raw.load_counts(annotation[keep].reset_index(drop=True))
    norm = sc_raw.cp10k(counts)
    first = {}
    for i, s in enumerate(symbols):
        first.setdefault(s, i)
    cols = [first[g] for g in PT]
    X = np.log1p(norm[:, cols].toarray())
    is_t = (aligned.dataset == "ccRCC").to_numpy()
    patient = aligned.patient.to_numpy().astype(str)
    mu, sd = X[is_t].mean(0), X[is_t].std(0) + 1e-9
    score = ((X - mu) / sd).mean(1)
    score_rows = []
    for p in sorted(set(patient[is_t])):
        values = score[is_t & (patient == p)]
        boot = [values[rng.integers(0, len(values), len(values))].mean() for _ in range(2000)]
        score_rows.append(dict(unit=p, group="malignant", cells=len(values), score=float(values.mean()),
                               ci_lo=float(np.percentile(boot, 2.5)), ci_hi=float(np.percentile(boot, 97.5)),
                               share_cells_score_above_0=float((values > 0).mean())))
    for p in sorted(set(patient[~is_t])):
        values = score[~is_t & (patient == p)]
        if len(values) < 100:
            continue
        boot = [values[rng.integers(0, len(values), len(values))].mean() for _ in range(2000)]
        score_rows.append(dict(unit=p, group="benign PT-A", cells=len(values), score=float(values.mean()),
                               ci_lo=float(np.percentile(boot, 2.5)), ci_hi=float(np.percentile(boot, 97.5)),
                               share_cells_score_above_0=float((values > 0).mean())))
    scores = pd.DataFrame(score_rows)
    scores.to_csv(OUT / "patient_pt_score.csv", index=False)
    malignant = scores[scores.group == "malignant"]
    # Variance decomposition, patient as the unit: between-patient variance vs sampling variance of the mean.
    between = malignant.score.var(ddof=1)
    sampling = np.mean(((malignant.ci_hi - malignant.ci_lo) / (2 * 1.96)) ** 2)
    icc_cells = []
    t_scores = score[is_t]
    groups = patient[is_t]
    grand = t_scores.mean()
    ssb = sum(((t_scores[groups == p].mean() - grand) ** 2) * (groups == p).sum() for p in set(groups))
    sst = ((t_scores - grand) ** 2).sum()
    share_between = float(ssb / sst)
    # Paired test of malignant vs benign score in the two paired donors.
    result = dict(genes_passing_ambient_rule=genes_passing, between_patient_var=float(between), sampling_var=float(sampling),
                  share_cell_variance_between_patients=share_between,
                  malignant_score_min=float(malignant.score.min()), malignant_score_max=float(malignant.score.max()),
                  benign_score_min=float(scores[scores.group != "malignant"].score.min()),
                  benign_score_max=float(scores[scores.group != "malignant"].score.max()))
    pd.Series(result).to_csv(OUT / "d02c_summary.csv", header=False)
    write_readme(OUT, ".venv/bin/python ccrcc_analysis/remediation/d02c_scrna_pt.py", SEED, [TABLE, META],
                 purpose="Malignant-cell expression of the 10 PT genes, same-sample ambient proxy, patient-level scores.",
                 notes="Score z-values use malignant cells as the reference, so benign values are on the malignant scale. Inference is limited to these seven patients.")
    upsert_claims([
        dict(claim_id="D02c.genes_passing_ambient_rule", description="PT genes (of 10) with malignant mean at least 3-fold over same-sample T and macrophage proxy in at least 5 of 7 patients",
             value=float(genes_passing), n=7, unit_of_analysis="patient", method="pseudobulk CP10K", status="exploratory", output_path=OUT / "pt_gene_summary.csv", script=SCRIPT),
        dict(claim_id="D02c.malignant_score_range_low", description="Lowest malignant-cell PT score among 7 patients (malignant-cell z scale)", value=result["malignant_score_min"],
             n=7, unit_of_analysis="patient", method="mean of per-cell z-scores", status="descriptive", output_path=OUT / "patient_pt_score.csv", script=SCRIPT),
        dict(claim_id="D02c.malignant_score_range_high", description="Highest malignant-cell PT score among 7 patients (malignant-cell z scale)", value=result["malignant_score_max"],
             n=7, unit_of_analysis="patient", method="mean of per-cell z-scores", status="descriptive", output_path=OUT / "patient_pt_score.csv", script=SCRIPT),
        dict(claim_id="D02c.share_cell_variance_between_patients", description="Share of malignant-cell PT score variance between patients", value=share_between,
             n=9139, unit_of_analysis="cell, grouped by 7 patients", method="sum of squares decomposition", status="descriptive", output_path=OUT / "d02c_summary.csv", script=SCRIPT),
    ])
    pd.set_option("display.width", 220)
    print(summary.round(3).to_string())
    print(per_patient.pivot(index="gene", columns="patient", values="malignant_cp10k").reindex(PT).round(2).to_string())
    print(per_patient.pivot(index="gene", columns="patient", values="ambient_proxy_cp10k").reindex(PT).round(3).to_string())
    print(pd.DataFrame(paired).pivot(index="gene", columns="donor", values=["malignant", "benign"]).reindex(PT).round(2).to_string())
    print(scores.round(3).to_string())
    print(result)


if __name__ == "__main__":
    main()
