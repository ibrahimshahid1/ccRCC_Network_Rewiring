"""S5-B, CPTAC part: estimates on the 103 tumors the source study labeled clear-cell, under both named standardizations.
Spec: results/remediation_2026-11-06/s5_population_controls/SPEC_2026-11-06_S5.md.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5b_cptac.py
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
from common import CPTAC, OUT_ROOT  # noqa: E402
from cptac_io import load_omic  # noqa: E402
from d02a_conditional import boot_ci  # noqa: E402
from s2a_third_cohort import boot_pearson, distal_set, firth_row, z  # noqa: E402
from s2d_flag_swap import cox_set  # noqa: E402

OUT = S.subdir("s5b_cptac")
ALL = "all tumors (the two standardizations coincide)"
AXES = {"FAO": S.FAO, "myeloid inflammation": S.MYELOID, "HIF targets": mod.HIF_TARGET, "glycolysis": mod.GLYCOLYSIS, "angiogenesis": mod.ANGIOGENESIS}
TOLERANCE = 1e-9
SET_A, SET_B, SET_R, SET_RF = "A all tumors", "B flagged excluded", "R labeled clear-cell", "RF labeled clear-cell, flagged excluded"


def gate(name, value, expected, tolerance=TOLERANCE):
    if abs(float(value) - float(expected)) > tolerance:
        raise SystemExit(f"Reproduction gate failed: {name}: {value} against {expected}")
    return dict(check=name, value=float(value), expected=float(expected), difference=abs(float(value) - float(expected)))


def bootstrap_fixed_pearson(a, b, seed=S.SEED, reps=2000):
    """Fixed gene z-scores, patients resampled."""
    rng = np.random.default_rng(seed)
    n = len(a)
    values = [np.corrcoef(a[i], b[i])[0, 1] for i in (rng.integers(0, n, n) for _ in range(reps))]
    lo, hi = np.percentile(values, [2.5, 97.5])
    return float(np.corrcoef(a, b)[0, 1]), float(lo), float(hi)


def joint(frame):
    """Same block as s2a_third_cohort.py."""
    j = frame[["pt", "distal"] + S.COV4 + ["os_time", "os_event"]].dropna()
    j = j[j.os_time > 0].copy()
    for column in ("pt", "distal", "age"):
        j[column] = z(j[column])
    s = CoxPHFitter().fit(j, "os_time", "os_event").summary
    out = {}
    for term in ("pt", "distal"):
        out[term] = dict(n=len(j), events=int(j.os_event.sum()), estimate=float(np.exp(s.loc[term, "coef"])), lo=float(np.exp(s.loc[term, "coef lower 95%"])), hi=float(np.exp(s.loc[term, "coef upper 95%"])))
    out["r_pt_distal"] = float(j[["pt", "distal"]].corr().iloc[0, 1])
    return out


def run_set(set_name, standardization, patients, tumor, protein, clin, distal, nephron):
    """Every result in one set under one standardization. `scorer` carries the standardization, by name."""
    scorer = S.score_rebuilt if standardization != S.ALL_TUMOR else S.score_all_tumor
    rows = []

    def add(result, null, **values):
        rows.append(dict(result=result, set=set_name, standardization=standardization, null=null, **values))
    frame = clin.reindex(patients)[S.COV4 + ["os_time", "os_event"]].copy()
    frame["pt"] = scorer(tumor, S.PT, patients)
    add("PT HR, four covariates", 1.0, **cox_set(frame, "pt", S.COV4))
    f = firth_row(frame, "CPTAC", "pt", "PT")
    add("PT HR, Firth", 1.0, n=f["n"], events=f["events"], estimate=f["HR"], lo=f["lo"], hi=f["hi"])
    # Protein. CE.score is the repository score, with the same gene-level z-score logic.
    present = [p for p in patients if p in protein.index]
    p_score = CE.score(protein.loc[present], S.PT) if standardization != S.ALL_TUMOR else CE.score(protein, S.PT).loc[present]
    p_frame = clin.reindex(present)[S.COV4 + ["os_time", "os_event"]].copy()
    p_frame["pt_protein"] = p_score
    add("Protein PT HR, four covariates", 1.0, **cox_set(p_frame, "pt_protein", S.COV4))
    for axis, genes in AXES.items():
        columns = sorted({g for g in S.PT + list(genes) if g in tumor.columns})
        if standardization != S.ALL_TUMOR:
            b = boot_pearson(tumor.loc[patients, columns], S.PT, list(genes))
            add(f"PT with {axis}, Pearson", 0.0, n=b["n"], events=np.nan, estimate=b["r"], lo=b["lo"], hi=b["hi"])
        else:
            r, lo, hi = bootstrap_fixed_pearson(S.score_all_tumor(tumor, S.PT, patients).to_numpy(float), S.score_all_tumor(tumor, list(genes), patients).to_numpy(float))
            add(f"PT with {axis}, Pearson", 0.0, n=len(patients), events=np.nan, estimate=r, lo=lo, hi=hi)
    # Index, as in d02a_conditional.py: fixed scores, 1,000 patient resamples, seed SEED + 1.
    pt_values = frame["pt"].to_numpy(float)
    index_values = NI.z_index(tumor.loc[patients], nephron).to_numpy(float) if standardization != S.ALL_TUMOR else NI.z_index(tumor, nephron).loc[patients].to_numpy(float)
    rho = float(stats.spearmanr(pt_values, index_values).statistic)
    lo, hi = boot_ci(lambda i: stats.spearmanr(pt_values[i], index_values[i]).statistic, len(pt_values), seed=S.SEED + 1)
    add("Spearman PT with non-PT index", 0.0, n=len(pt_values), events=np.nan, estimate=rho, lo=lo, hi=hi)
    # Comparator, unfiltered.
    frame["distal"] = scorer(tumor, distal, patients)
    add("Comparator HR, marginal", 1.0, **cox_set(frame, "distal", S.COV4))
    j = joint(frame)
    add("Joint model, PT term", 1.0, **j["pt"])
    add("Joint model, comparator term", 1.0, **j["distal"])
    label = S.specificity_label(j["pt"]["lo"], j["pt"]["hi"], j["distal"]["lo"], j["distal"]["hi"])
    return rows, dict(set=set_name, standardization=standardization, n=j["pt"]["n"], events=j["pt"]["events"], r_pt_distal=j["r_pt_distal"], pt_hr=j["pt"]["estimate"], pt_lo=j["pt"]["lo"], pt_hi=j["pt"]["hi"], comparator_hr=j["distal"]["estimate"], comparator_lo=j["distal"]["lo"], comparator_hi=j["distal"]["hi"], specificity_label=label)


def main():
    S.check_spec()
    S.check_disk()
    started = time.time()
    raw = pd.read_csv(CPTAC / "clinical.csv").set_index("Patient_ID")
    clin = CE.clinical()
    cohort = NI.load_cohort("CPTAC")
    tumor = cohort["tumor_log"].astype(float)
    protein, _ = load_omic("proteomics.csv", mod.GENE_UNIVERSE)
    saved_table = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "tumor_table_CPTAC.csv", index_col=0)
    flag = saved_table.flag_non_ccrcc_phenotype.astype(bool)
    flagged = flag[flag].index
    nephron = NI.all_frozen_genes()
    distal = [g for g in distal_set() if g in tumor.columns]

    # Counts first.
    labels = raw.histologic_type
    clear = S.clear_cell_patients(labels)
    annotated = labels.index.difference(clear)
    if len(clear) != 103 or len(annotated) != 7:
        raise SystemExit(f"Label counts are {len(clear)} and {len(annotated)}, not 103 and 7.")
    missing = [p for p in clear if p not in tumor.index]
    if missing:
        raise SystemExit(f"Labeled tumors absent from the RNA table: {missing}")
    sets = {SET_A: tumor.index, SET_B: S.without(tumor.index, flagged), SET_R: pd.Index([p for p in tumor.index if p in set(clear)]), SET_RF: S.without([p for p in tumor.index if p in set(clear)], flagged)}
    complete = clin.dropna(subset=S.COV4 + ["os_time", "os_event"])
    complete = complete[complete.os_time > 0]
    all_tumor_pt = mod.module_score(tumor, S.PT)
    counts = dict(labels=labels.value_counts().to_dict(), tumors_in_rna_table=len(tumor), clear_cell_in_rna_table=len(sets[SET_R]), annotated_non_clear_cell=sorted(annotated), flagged=sorted(flagged),
                  flagged_and_annotated=sorted(set(flagged) & set(annotated)), flagged_and_clear_cell=sorted(set(flagged) & set(clear)), annotated_and_unflagged=sorted(set(annotated) - set(flagged)),
                  cox_complete_cases={k: dict(n=int(len(complete.index.intersection(v))), deaths=int(complete.loc[complete.index.intersection(v), "os_event"].sum())) for k, v in sets.items()},
                  tumors_per_set={k: len(v) for k, v in sets.items()},
                  annotated_in_cox_model=sorted(set(annotated) & set(complete.index)), deaths_among_annotated=sorted(p for p in annotated if p in complete.index and complete.loc[p, "os_event"] == 1), deaths_among_flagged=sorted(p for p in flagged if p in complete.index and complete.loc[p, "os_event"] == 1),
                  flagged_and_clear_cell_in_cox_model=sorted(set(flagged) & set(clear) & set(complete.index)),
                  mean_pt_all_tumor_score=dict(annotated=float(all_tumor_pt.loc[annotated].mean()), clear_cell=float(all_tumor_pt.loc[sets[SET_R]].mean())), protein_tumors=len(protein), protein_clear_cell=int(sum(p in protein.index for p in sets[SET_R])))
    S.write_json(OUT / "counts_verified.json", counts)
    print(counts, flush=True)

    # Normals: only what the local tables can show.
    normal_tpm = cohort["normal_tpm"]
    normal_patients = [s[:-2] for s in normal_tpm.index.astype(str)]
    paired = sorted(set(normal_patients) & set(annotated))
    high_ca9 = normal_tpm["CA9"][normal_tpm["CA9"] >= 20]
    normals = dict(normals_in_rna_table=len(normal_patients), paired_with_annotated_tumors=paired, count_paired_with_annotated=len(paired), type_of_analyzed_samples_for_annotated=raw.loc[sorted(annotated), "type_of_analyzed_samples"].to_dict(),
                   normals_with_ca9_at_least_20_tpm={str(k): float(v) for k, v in high_ca9.items()}, largest_normal_ca9_tpm=float(normal_tpm["CA9"].max()),
                   source_statement_as_quoted_in_supplement="one adjacent normal with histological evidence of tumor and three normals paired with non-ccRCC tumors",
                   checked="Which of our 75 normals are paired with the 7 annotated tumors, from local tables.",
                   not_checked="No local table lists the source study's excluded normals by identifier, so whether any of our 75 is the normal with histological evidence of tumor was not checked. The CA9 list is descriptive and identifies no source exclusion. Anchors were not changed in this stage.")
    S.write_json(OUT / "normals_check.json", normals)
    print(normals, flush=True)

    rows, labels_rows = [], []
    a_rows, a_label = run_set(SET_A, ALL, sets[SET_A], tumor, protein, clin, distal, nephron)
    rows += a_rows
    labels_rows.append(a_label)
    for name in (SET_B, SET_R, SET_RF):
        for standardization in (S.REBUILT, S.ALL_TUMOR):
            r, l = run_set(name, standardization, sets[name], tumor, protein, clin, distal, nephron)
            rows += r
            labels_rows.append(l)
            print(name, standardization, round(time.time() - started), "rss", round(S.max_rss_gb(), 2), flush=True)
    results = pd.DataFrame(rows)

    # Reading rule against set A of the same result; RF also against R under the same standardization.
    reads = []
    for _, row in results.iterrows():
        reference = results[(results.result == row.result) & (results.set == SET_A)].iloc[0]
        read = dict(reference_estimate=reference.estimate, reference_lo=reference.lo, reference_hi=reference.hi)
        read.update({"read_vs_all_tumor": "reference"} if row.set == SET_A else {("read_vs_all_tumor" if k == "read" else k): v for k, v in S.robustness_read(row.estimate, row.lo, row.hi, reference.lo, reference.hi, row.null).items()})
        read["interval_excludes_null"] = S.excludes_null(row.lo, row.hi, row.null)
        if row.set == SET_RF:
            restricted = results[(results.result == row.result) & (results.set == SET_R) & (results.standardization == row.standardization)].iloc[0]
            read["read_vs_R_same_standardization"] = S.robustness_read(row.estimate, row.lo, row.hi, restricted.lo, restricted.hi, row.null)["read"]
        reads.append(read)
    results = pd.concat([results, pd.DataFrame(reads)], axis=1)
    results["status"] = "post hoc; does not replace the estimate on all 104 patients, which stays on record; the user decides which is primary"
    results.to_csv(OUT / "cptac_results.csv", index=False)
    joint_labels = pd.DataFrame(labels_rows)
    joint_labels.to_csv(OUT / "cptac_joint_labels.csv", index=False)

    # Reproduction gates against saved outputs.
    s2d = pd.read_csv(OUT_ROOT / "s2d_flag_swap" / "sensitivity_results.csv")
    d07 = pd.read_csv(OUT_ROOT / "d07_cptac" / "cptac_survival_estimates.csv")
    d07_flag = pd.read_csv(OUT_ROOT / "d07_cptac" / "phenotype_sensitivity.csv")
    d02a = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "d02a_conditional_results.csv")
    s2a = pd.read_csv(OUT_ROOT / "s2a_third_cohort" / "survival_estimates.csv")
    s2a_joint = pd.read_csv(OUT_ROOT / "s2a_third_cohort" / "joint_pt_distal.csv")

    def mine(result, set_name, standardization):
        return results[(results.result == result) & (results.set == set_name) & (results.standardization == standardization)].iloc[0]

    def saved(result, set_name):
        return s2d[(s2d.result == result) & (s2d.set == set_name)].iloc[0]
    checks = []
    pairs = (("PT HR, four covariates", "CPTAC PT HR, 4 covariates"), ("PT HR, Firth", "CPTAC PT HR, Firth"), ("PT with FAO, Pearson", "CPTAC PT with FAO, Pearson"), ("PT with myeloid inflammation, Pearson", "CPTAC PT with myeloid inflammation, Pearson"))
    for new, old in pairs:
        for column in ("estimate", "lo", "hi"):
            checks.append(gate(f"{new}, set A, {column}", mine(new, SET_A, ALL)[column], saved(old, "A all tumors")[column]))
            checks.append(gate(f"{new}, set B rebuilt, {column}", mine(new, SET_B, S.REBUILT)[column], saved(old, "B flagged excluded")[column]))
    row = d07_flag[(d07_flag.subset == "phenotype flag excluded") & (d07_flag.score == "pt_log2_tpm")].iloc[0]
    for column, other in (("estimate", "HR"), ("lo", "lo"), ("hi", "hi")):
        checks.append(gate(f"PT HR, set B all-tumor, {column}", mine("PT HR, four covariates", SET_B, S.ALL_TUMOR)[column], row[other]))
    row = d07[(d07.score == "PT no-FBP1, protein") & (d07.method == "Cox unpenalized")].iloc[0]
    for column, other in (("estimate", "HR"), ("lo", "lo"), ("hi", "hi")):
        checks.append(gate(f"Protein HR, set A, {column}", mine("Protein PT HR, four covariates", SET_A, ALL)[column], row[other]))
    row = d02a[(d02a.cohort == "CPTAC") & (d02a.analysis == "Spearman PT vs I_log")].iloc[0]
    for column, other in (("estimate", "estimate"), ("lo", "ci_lo"), ("hi", "ci_hi")):
        checks.append(gate(f"Index Spearman, set A, {column}", mine("Spearman PT with non-PT index", SET_A, ALL)[column], row[other]))
    row = s2a[(s2a.cohort == "CPTAC") & (s2a.score == "Distal comparator")].iloc[0]
    for column, other in (("estimate", "HR"), ("lo", "lo"), ("hi", "hi")):
        checks.append(gate(f"Comparator marginal, set A, {column}", mine("Comparator HR, marginal", SET_A, ALL)[column], row[other]))
    for term, result in (("pt", "Joint model, PT term"), ("distal", "Joint model, comparator term")):
        row = s2a_joint[(s2a_joint.cohort == "CPTAC") & (s2a_joint.term == term)].iloc[0]
        for column, other in (("estimate", "HR"), ("lo", "lo"), ("hi", "hi")):
            checks.append(gate(f"{result}, set A, {column}", mine(result, SET_A, ALL)[column], row[other]))
    row = pd.read_csv(OUT_ROOT / "s2c_module_axes" / "axes_intervals.csv")
    for axis, key in (("HIF targets", "hif_target"), ("glycolysis", "glycolysis"), ("angiogenesis", "angiogenesis")):
        expected = row[(row.cohort == "CPTAC") & (row.axis == key) & (row.version == "U")].iloc[0].r
        checks.append(gate(f"PT with {axis}, set A, r", mine(f"PT with {axis}, Pearson", SET_A, ALL)["estimate"], expected, tolerance=1e-6))
    pd.DataFrame(checks).to_csv(OUT / "reproduction_gates.csv", index=False)
    S.write_json(OUT / "run_summary.json", dict(gates=len(checks), largest_difference=float(max(c["difference"] for c in checks)), seconds=round(time.time() - started), max_rss_gb=round(S.max_rss_gb(), 3)))
    pd.set_option("display.width", 240, "display.max_columns", 30, "display.max_rows", 300, "display.max_colwidth", 44)
    print(results[["result", "set", "standardization", "n", "events", "estimate", "lo", "hi", "inside_reference_interval", "null_status_changed", "read_vs_all_tumor", "read_vs_R_same_standardization"]].round(3).to_string())
    print(joint_labels.round(3).to_string())
    print("gates", len(checks), "total", round(time.time() - started), "rss", round(S.max_rss_gb(), 2), flush=True)


if __name__ == "__main__":
    main()
