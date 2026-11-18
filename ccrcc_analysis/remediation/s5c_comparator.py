"""S5-C: comparator with PT-dominant genes removed by a filter fixed from normal donor means. Spec: SPEC_2026-11-06_S5.md.
Stated before the run: deaths of 21 and 23 cannot separate two correlated scores, so an unchanged label is likely either way.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5c_comparator.py
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s5_common as S  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from scipy import stats  # noqa: E402

import cptac_external as CE  # noqa: E402
import modules as mod  # noqa: E402
import nephron_index as NI  # noqa: E402
import s2a_third_cohort as A  # noqa: E402
from common import ART, OUT_ROOT  # noqa: E402

OUT = S.subdir("s5c_comparator")
SAVED = OUT_ROOT / "s2a_third_cohort"
GATE_COMPOSITION = {"DCT or CNT": 37, "PT state": 34, "thin limb or TAL": 22, "principal or intercalated": 21, "elsewhere": 19, "absent": 4, "reach_1cp10k": 74, "reach_1cp10k_pt": 16, "total": 137}
SCORES = {"unfiltered": "distal", "filtered": "filtered", "filtered, DCT and CNT only": "strict"}


def joint(frame, comparator):
    """Joint block of s2a_third_cohort.py with the comparator column named."""
    j = frame[["pt", comparator] + S.COV4 + ["os_time", "os_event"]].dropna()
    j = j[j.os_time > 0].copy()
    for column in ("pt", comparator, "age"):
        j[column] = A.z(j[column])
    s = CoxPHFitter().fit(j, "os_time", "os_event").summary
    out = dict(n=len(j), events=int(j.os_event.sum()), r_pt_comparator=float(j[["pt", comparator]].corr().iloc[0, 1]), rho_pt_comparator=float(j[["pt", comparator]].corr(method="spearman").iloc[0, 1]))
    for term, name in (("pt", "pt"), (comparator, "comparator")):
        out.update({f"{name}_hr": float(np.exp(s.loc[term, "coef"])), f"{name}_lo": float(np.exp(s.loc[term, "coef lower 95%"])), f"{name}_hi": float(np.exp(s.loc[term, "coef upper 95%"]))})
    out["specificity_label"] = S.specificity_label(out["pt_lo"], out["pt_hi"], out["comparator_lo"], out["comparator_hi"])
    return out


def main():
    S.check_spec()
    S.check_disk()
    started = time.time()
    distal = A.distal_set()
    matrix, meta = S.load_pseudobulk()
    table = S.donor_type_means(matrix, meta)
    # Gate on the printed composition, which is the same table.
    composition = S.composition_counts(distal, table)
    for key, expected in GATE_COMPOSITION.items():
        if composition.get(key) != expected:
            raise SystemExit(f"Composition gate failed: {key} {composition.get(key)} against {expected}")
    filtered = S.distal_filter(distal, table, S.PT)
    strict = S.distal_filter(distal, table, S.PT, keep_types=S.STRICT_TYPES)
    nephron = NI.all_frozen_genes()
    top = S.highest_type(table, distal)
    podo_rows = meta[(meta.dataset == "normal") & (meta.anno == "Podo")]
    podo = matrix.loc[podo_rows.group].mean(0)
    gene_rows = []
    for gene in distal:
        in_table = gene in table.columns
        largest = float(table[gene].max()) if in_table else np.nan
        gene_rows.append(dict(gene=gene, highest_type=top[gene], largest_donor_type_mean_cp10k=largest, reaches_1cp10k=bool(in_table and largest >= 1), in_pt_panel=gene in S.PT, in_nonpt_index=gene in nephron, kept_filtered=gene in filtered, kept_dct_cnt_only=gene in strict,
                              podo_mean_cp10k_below_threshold=float(podo[gene]) if gene in podo.index else np.nan, podo_above_table_value=bool(gene in podo.index and in_table and float(podo[gene]) > largest)))
    gene_table = pd.DataFrame(gene_rows)
    gene_table.to_csv(OUT / "comparator_gene_filter.csv", index=False)
    summary = dict(composition=composition, unfiltered=len(distal), filtered=len(filtered), filtered_dct_cnt_only=len(strict), kept_by_type=gene_table[gene_table.kept_filtered].highest_type.value_counts().to_dict(), kept_reach_1cp10k=int(gene_table[gene_table.kept_filtered].reaches_1cp10k.sum()),
                   shared_with_index=sorted(set(filtered) & set(nephron)), shared_with_index_strict=sorted(set(strict) & set(nephron)), unfiltered_shared_with_index=sorted(set(distal) & set(nephron)), shared_with_pt=sorted(set(filtered) & set(S.PT)), fbp1_kept="FBP1" in filtered, removed_pck1="PCK1" not in filtered,
                   kept_podo_above_table_value=gene_table[gene_table.kept_filtered & gene_table.podo_above_table_value].gene.tolist(), podo_cells=int(podo_rows.cells.sum()), podo_donors=int(podo_rows.patient.nunique()),
                   types_absent_at_20_cells=[t for t in ("Podo", "Mesangial", "IC-B") if t not in table.index], types_in_table=table.index.tolist())
    print(summary, flush=True)

    # Cohorts, in the forms of s2a_third_cohort.py.
    tcga_tumor = NI.load_cohort("TCGA")["tumor_log"]
    cptac_tumor = NI.load_cohort("CPTAC")["tumor_log"]
    surv = pd.read_csv(ART / "survival_full_table.csv", index_col=0)
    clin_e = A.load_clinical()
    best, _, _, chosen, _ = A.load_expression()
    clin_e = clin_e.reindex(best.index)
    tcga_frame = surv[S.COV4 + ["os_time", "os_event"]].reindex(tcga_tumor.index).copy()
    cptac_frame = CE.clinical()[S.COV4 + ["os_time", "os_event"]].reindex(cptac_tumor.index).copy()
    emtab_frame = clin_e[S.COV4 + ["os_time", "os_event"]].copy()
    cohorts = {"TCGA": (tcga_tumor, tcga_frame), "CPTAC": (cptac_tumor, cptac_frame), "E-MTAB-1980": (best, emtab_frame)}
    marginal_rows, joint_rows, measured_rows, relation_rows = [], [], [], []
    for cohort, (expr, frame) in cohorts.items():
        frame["pt"] = mod.module_score(expr, S.PT)
        frame["distal"] = mod.module_score(expr, [g for g in distal if g in expr.columns])
        frame["filtered"] = mod.module_score(expr, [g for g in filtered if g in expr.columns])
        frame["strict"] = mod.module_score(expr, [g for g in strict if g in expr.columns])
        frame["index_score"] = mod.module_score(expr, [g for g in nephron if g in expr.columns])
        for label, column in (("PT 10 genes", "pt"), ("Distal comparator, unfiltered", "distal"), ("Distal comparator, filtered", "filtered"), ("Distal comparator, DCT and CNT only", "strict"), ("Non-PT nephron index", "index_score")):
            marginal_rows.append(A.cox_row(frame, cohort, column, label))
        for label, column in SCORES.items():
            joint_rows.append(dict(cohort=cohort, comparator=label, **joint(frame, column)))
        present = [g for g in filtered if g in expr.columns]
        present_strict = [g for g in strict if g in expr.columns]
        measured_rows.append(dict(cohort=cohort, filtered_total=len(filtered), filtered_measured=len(present), filtered_nonzero_sd=int((expr[present].std(0) > 0).sum()), strict_total=len(strict), strict_measured=len(present_strict), unfiltered_total=len(distal), unfiltered_measured=sum(g in expr.columns for g in distal), filtered_missing=" ".join(g for g in filtered if g not in expr.columns), shared_with_index_measured=len(set(present) & set(nephron))))
        columns = sorted(set(S.PT + present) & set(expr.columns))
        b = A.boot_pearson(expr[columns].astype(float), S.PT, present)
        rho_index = float(stats.spearmanr(frame.filtered, frame.index_score).statistic)
        rho_index_unfiltered = float(stats.spearmanr(frame.distal, frame.index_score).statistic)
        rho_pt_index = float(stats.spearmanr(frame.pt, frame.index_score).statistic)
        relation_rows.append(dict(cohort=cohort, n=b["n"], r_pt_filtered=b["r"], r_lo=b["lo"], r_hi=b["hi"], rho_pt_filtered=float(stats.spearmanr(frame.pt, frame.filtered).statistic), r_pt_unfiltered=float(np.corrcoef(frame.pt, frame.distal)[0, 1]), rho_filtered_index=rho_index, rho_unfiltered_index=rho_index_unfiltered, rho_pt_index=rho_pt_index, r_filtered_unfiltered=float(np.corrcoef(frame.filtered, frame.distal)[0, 1])))
        print(cohort, "models done", round(time.time() - started), "rss", round(S.max_rss_gb(), 2), flush=True)
    marginal = pd.DataFrame(marginal_rows)
    marginal.to_csv(OUT / "marginal_models.csv", index=False)
    joints = pd.DataFrame(joint_rows)
    joints.to_csv(OUT / "joint_models.csv", index=False)
    pd.DataFrame(measured_rows).to_csv(OUT / "genes_measured.csv", index=False)
    relations = pd.DataFrame(relation_rows)
    relations.to_csv(OUT / "score_relations.csv", index=False)

    # Gates against saved marginal and joint rows.
    saved_marginal = pd.read_csv(SAVED / "survival_estimates.csv")
    saved_joint = pd.read_csv(SAVED / "joint_pt_distal.csv")
    worst = 0.0
    for cohort in cohorts:
        for new, old in (("PT 10 genes", "PT 10 genes"), ("Distal comparator, unfiltered", "Distal comparator")):
            a = marginal[(marginal.cohort == cohort) & (marginal.score == new)].iloc[0]
            b = saved_marginal[(saved_marginal.cohort == cohort) & (saved_marginal.score == old) & (saved_marginal.method == "Cox unpenalized")].iloc[0]
            for column in ("HR", "lo", "hi"):
                worst = max(worst, abs(a[column] - b[column]))
        a = joints[(joints.cohort == cohort) & (joints.comparator == "unfiltered")].iloc[0]
        for term, name in (("pt", "pt"), ("distal", "comparator")):
            b = saved_joint[(saved_joint.cohort == cohort) & (saved_joint.term == term)].iloc[0]
            for x, y in ((f"{name}_hr", "HR"), (f"{name}_lo", "lo"), (f"{name}_hi", "hi")):
                worst = max(worst, abs(a[x] - b[y]))
    if worst > 1e-9:
        raise SystemExit(f"Reproduction gate failed: largest difference {worst}")
    print("marginal and joint gate", worst, flush=True)

    # Random 10-gene percentile, by the unchanged function.
    percentile_rows = []
    gate_random = None
    for cohort, (expr, frame) in cohorts.items():
        path = OUT / f"random_set_hr_{cohort}.npy"
        if path.exists():
            hrs = np.load(path)
            eligible = int(np.load(OUT / f"random_set_eligible_{cohort}.npy"))
        else:
            if cohort == "E-MTAB-1980":
                pool = chosen
            else:
                means = expr.mean(0)
                pool = pd.DataFrame(dict(gene=expr.columns.to_numpy(str), mean_log2=means.to_numpy(float)))
            hrs, eligible = A.random_sets(expr.astype(float) if cohort != "E-MTAB-1980" else expr, frame, pool)
            np.save(path, hrs)
            np.save(OUT / f"random_set_eligible_{cohort}.npy", np.array(eligible))
        if cohort == "E-MTAB-1980":
            stored = np.load(SAVED / "random_set_hr.npy")
            gate_random = float(np.nanmax(np.abs(hrs - stored)))
            if gate_random > 1e-9:
                raise SystemExit(f"Random-set gate failed: largest difference {gate_random}")
        finite = hrs[np.isfinite(hrs)]
        for score in ("PT 10 genes", "Distal comparator, unfiltered", "Distal comparator, filtered", "Distal comparator, DCT and CNT only", "Non-PT nephron index"):
            hr = float(marginal[(marginal.cohort == cohort) & (marginal.score == score)].HR.iloc[0])
            percentile_rows.append(dict(cohort=cohort, score=score, HR=hr, percentile=float((finite <= hr).mean() * 100), random_median=float(np.median(finite)), random_q025=float(np.percentile(finite, 2.5)), random_q975=float(np.percentile(finite, 97.5)), reps=int(finite.size), eligible_genes=eligible, model="no purity"))
        print(cohort, "random sets done", round(time.time() - started), "rss", round(S.max_rss_gb(), 2), flush=True)
    percentiles = pd.DataFrame(percentile_rows)
    percentiles.to_csv(OUT / "random_10_gene_percentiles.csv", index=False)
    summary.update(gate_marginal_joint_largest_difference=worst, gate_random_largest_difference=gate_random, stated_before_run="Deaths of 21 and 23 cannot separate two correlated scores, so an unchanged label is likely either way.", seconds=round(time.time() - started), max_rss_gb=round(S.max_rss_gb(), 3))
    S.write_json(OUT / "run_summary.json", summary)
    pd.set_option("display.width", 240, "display.max_columns", 40, "display.max_rows", 200, "display.max_colwidth", 50)
    print(marginal[["cohort", "score", "n", "events", "HR", "lo", "hi", "ph_p_score"]].round(3).to_string())
    print(joints.round(3).T.to_string())
    print(pd.DataFrame(measured_rows).to_string())
    print(relations.round(3).to_string())
    print(percentiles.round(3).to_string())
    print(gene_table[gene_table.kept_filtered][["gene", "highest_type", "largest_donor_type_mean_cp10k", "in_nonpt_index", "podo_above_table_value"]].round(2).to_string())
    print("total", round(time.time() - started), "rss", round(S.max_rss_gb(), 2), flush=True)


if __name__ == "__main__":
    main()
