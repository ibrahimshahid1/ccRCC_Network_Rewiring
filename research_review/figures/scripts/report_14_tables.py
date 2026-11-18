"""Assemble report 14 from report_14_template.tex. Every number comes from an output file in results/remediation_2026-11-06/s5_population_controls/.
    .venv/bin/python -I research_review/figures/scripts/report_14_tables.py
"""
import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
R = ROOT / "results" / "remediation_2026-11-06" / "s5_population_controls"
TEMPLATE = Path(__file__).with_name("report_14_template.tex")
TARGET = ROOT / "research_review" / "14_population_controls_addendum.tex"
REBUILT, ALL_TUMOR, ALL = "gene z-scores rebuilt in the subset", "all-tumor gene z-scores", "all tumors (the two standardizations coincide)"
A, B, CC, RF = "A all tumors", "B flagged excluded", "R labeled clear-cell", "RF labeled clear-cell, flagged excluded"
SPEC_TIME = "03:39 EST on 6 November 2026"


def num(x, d=3):
    x = float(x)
    text = f"{abs(x):.{d}f}"
    return f"$-${text}" if x < 0 and float(text) != 0 else text


def span(lo, hi, d=3):
    if float(lo) < 0 or float(hi) < 0:
        return f"{num(lo, d)} to {num(hi, d)}"
    return f"{num(lo, d)}--{num(hi, d)}"


def est(row, d=3, columns=("estimate", "lo", "hi")):
    return f"{num(row[columns[0]], d)} ({span(row[columns[1]], row[columns[2]], d)})"


def long_hr(row, columns=("estimate", "lo", "hi")):
    return f"HR, {num(row[columns[0]])}; 95\\% CI, {span(row[columns[1]], row[columns[2]])}; {int(row.n)} patients, {int(row.events)} deaths"


def short_hr(row, columns=("estimate", "lo", "hi")):
    return f"HR, {num(row[columns[0]])}; 95\\% CI, {span(row[columns[1]], row[columns[2]])}"


def main():
    T = {}
    spec_hash = re.search(r"SHA-256 ([0-9a-f]{64})", (ROOT / "research_review" / "opus_f_ledger.md").read_text().split("## S5 spec")[1]).group(1)
    T["spec_time"], T["spec_sha"] = SPEC_TIME, spec_hash[:12]

    # S5-A.
    a = pd.read_csv(R / "s5a_reference" / "calibration_fao_myeloid.csv").set_index(["cohort", "score"])
    summary_a = json.loads((R / "s5a_reference" / "run_summary.json").read_text())
    T["gate_a_rows"], T["gate_a_cells"] = str(summary_a["gate"]["saved_rows"]), str(summary_a["gate"]["cells_compared"])
    T["gate_a_diff"] = "below $10^{-13}$" if summary_a["gate"]["largest_difference"] < 1e-13 else f"{summary_a['gate']['largest_difference']:.1e}"
    cohorts = {"t": "TCGA", "c": "CPTAC", "e": "E-MTAB-1980"}
    for key, cohort in cohorts.items():
        fao, my = a.loc[(cohort, "fatty_acid_oxidation")], a.loc[(cohort, "myeloid_inflammation")]
        T[f"fao_r_{key}"], T[f"my_r_{key}"] = num(fao.r), num(my.r)
        T[f"fao_q_{key}"], T[f"my_q_{key}"] = num(fao.RE_q975), num(my.RE_q025)
        T[f"fao_pct_{key}"], T[f"my_pct_{key}"] = num(fao.percentile_RE, 2), num(my.percentile_RE, 2)
        T[f"fao_res_{key}"], T[f"my_res_{key}"] = num(fao.percentile_RES, 2), num(my.percentile_RES, 2)
        T[f"fao_pctg_{key}"], T[f"my_pctg_{key}"] = num(fao.percentile_partial_G, 2), num(my.percentile_partial_G, 2)
        T[f"my_med_{key}"], T[f"my_g_{key}"] = num(my.RE_median), num(my.partial_r_given_G)

    saved = pd.read_csv(ROOT / "results" / "remediation_2026-11-05" / "hypoxia" / "a_axes" / "calibration_pt_with_scores.csv")
    both = saved[saved.cohort.isin(["TCGA", "CPTAC"])]
    above = both[both.r > both.RE_q975].groupby("score").size()
    below = both[both.r < both.RE_q025].groupby("score").size()
    if len(above[above == 2]) != 0 or sorted(below[below == 2].index) != ["buffa_metagene", "hallmark_hypoxia", "ragnum32", "winter_up"]:
        raise SystemExit("Prose on the other calibrated scores does not match the saved table.")

    # S5-B, CPTAC.
    b = pd.read_csv(R / "s5b_cptac" / "cptac_results.csv")
    counts = json.loads((R / "s5b_cptac" / "counts_verified.json").read_text())
    normals = json.loads((R / "s5b_cptac" / "normals_check.json").read_text())
    joint_labels = pd.read_csv(R / "s5b_cptac" / "cptac_joint_labels.csv")

    def get(result, set_name, standardization=REBUILT):
        return b[(b.result == result) & (b.set == set_name) & (b.standardization == (ALL if set_name == A else standardization))].iloc[0]
    PT = "PT HR, four covariates"
    T["cc_tumors"] = str(counts["clear_cell_in_rna_table"])
    T["cc_hr_long"], T["all_hr_long"] = long_hr(get(PT, CC)), long_hr(get(PT, A))
    T["cc_hr_all"], T["all_hr_short"], T["cc_hr_short"] = short_hr(get(PT, CC, ALL_TUMOR)), long_hr(get(PT, A)), long_hr(get(PT, CC))
    T["cc_firth"], T["cc_firth_all"] = est(get("PT HR, Firth", CC)), est(get("PT HR, Firth", CC, ALL_TUMOR))
    T["prot_all"], T["prot_cc"] = est(get("Protein PT HR, four covariates", A)), est(get("Protein PT HR, four covariates", CC))
    T["rf_hr"] = long_hr(get(PT, RF))
    T["mean_pt_ann"], T["mean_pt_cc"] = num(counts["mean_pt_all_tumor_score"]["annotated"]), num(counts["mean_pt_all_tumor_score"]["clear_cell"])
    T["cc_comp"] = short_hr(get("Comparator HR, marginal", CC))
    T["cc_joint_pt"], T["cc_joint_comp"] = est(get("Joint model, PT term", CC)), est(get("Joint model, comparator term", CC))
    T["rf_joint_hi"], T["rf_joint_hi_all"] = num(get("Joint model, PT term", RF).hi, 4), num(get("Joint model, PT term", RF, ALL_TUMOR).hi, 4)
    T["max_ca9"] = num(normals["largest_normal_ca9_tpm"], 2)
    T["gate_b"] = str(json.loads((R / "s5b_cptac" / "run_summary.json").read_text())["gates"])
    names = [(PT, "PT HR, Cox", 3), ("PT HR, Firth", "PT HR, Firth", 3), ("Protein PT HR, four covariates", "Protein PT HR", 3), ("PT with FAO, Pearson", "PT with FAO", 3), ("PT with myeloid inflammation, Pearson", "PT with myeloid", 3), ("PT with HIF targets, Pearson", "PT with HIF targets", 3),
             ("PT with glycolysis, Pearson", "PT with glycolysis", 3), ("PT with angiogenesis, Pearson", "PT with angiogenesis", 3), ("Spearman PT with non-PT index", "PT with non-PT index, $\\rho$", 3), ("Comparator HR, marginal", "Comparator, marginal", 3), ("Joint model, PT term", "Joint, PT", 3), ("Joint model, comparator term", "Joint, comparator", 3)]
    columns = [(A, ALL), (CC, REBUILT), (CC, ALL_TUMOR), (RF, REBUILT), (RF, ALL_TUMOR)]
    lines = ["    Patients, deaths in Cox & " + " & ".join(f"{int(get(PT, s, st).n)}, {int(get(PT, s, st).events)}" for s, st in columns) + r" \\", "    Tumors in correlations & " + " & ".join(str(int(get("PT with FAO, Pearson", s, st).n)) for s, st in columns) + r" \\", r"    \midrule"]
    for result, label, d in names:
        cells = []
        for s, st in columns:
            row = get(result, s, st)
            mark = r"\textsuperscript{s}" if row.read_vs_all_tumor == "sensitive" else ""
            cells.append(est(row, d) + mark)
        lines.append("    " + label + " & " + " & ".join(cells) + r" \\")
    T["table_cptac"] = "\n".join(lines)

    # S5-B, TCGA.
    t = pd.read_csv(R / "s5b_tcga" / "tcga_results.csv")
    join = json.loads((R / "s5b_tcga" / "join_counts.json").read_text())
    cross = pd.read_csv(R / "s5b_tcga" / "status_by_flag.csv", index_col=0)
    F1, F2 = "adjusted, with purity (483-patient form)", "no purity (518-patient form)"

    def tc(form, standardization=None):
        part = t[t.form == form]
        return part[part.set == "all tumors"].iloc[0] if standardization is None else part[(part.set != "all tumors") & (part.standardization == standardization)].iloc[0]
    T["list_table"] = str(join["table_rows"])
    T["list_n"], T["list_ch"], T["list_abs"] = str(join["our_status_counts"]["ccRCC"]), str(join["our_status_counts"]["ChRCC"]), str(join["our_status_counts"]["not in Table S1"])
    T["tcga_list_long"], T["tcga_list_all"] = long_hr(tc(F1, REBUILT)), short_hr(tc(F1, ALL_TUMOR))
    T["tcga_ref_long"] = long_hr(tc(F1))
    T["tcga_np_long"], T["tcga_np_ref"] = long_hr(tc(F2, REBUILT)), long_hr(tc(F2))
    if not (t[t.set != "all tumors"].read_vs_all_tumor == "robust").all():
        raise SystemExit("Prose says all four TCGA rows read robust; they do not.")
    T["flag_cc"], T["flag_ch"], T["flag_abs"] = str(cross.loc["ccRCC", "flagged"]), str(cross.loc["ChRCC", "flagged"]), str(cross.loc["not in Table S1", "flagged"])
    T["unflag_cc"], T["unflag_ch"], T["unflag_abs"] = str(cross.loc["ccRCC", "unflagged"]), str(cross.loc["ChRCC", "unflagged"]), str(cross.loc["not in Table S1", "unflagged"])
    if int(cross.loc["ChRCC", "flagged"] + cross.loc["not in Table S1", "flagged"]) != 20 or int(cross.drop(index="ccRCC").to_numpy().sum()) != 48 or int(cross.flagged.sum()) != 30 or int(cross.unflagged.sum()) != 503:
        raise SystemExit("Flag counts in the prose do not match the table.")

    # S5-C.
    c = json.loads((R / "s5c_comparator" / "run_summary.json").read_text())
    marginal = pd.read_csv(R / "s5c_comparator" / "marginal_models.csv")
    joint = pd.read_csv(R / "s5c_comparator" / "joint_models.csv")
    relations = pd.read_csv(R / "s5c_comparator" / "score_relations.csv").set_index("cohort")
    percentile = pd.read_csv(R / "s5c_comparator" / "random_10_gene_percentiles.csv")
    measured = pd.read_csv(R / "s5c_comparator" / "genes_measured.csv").set_index("cohort")
    gene_table = pd.read_csv(R / "s5c_comparator" / "comparator_gene_filter.csv").set_index("gene")
    if gene_table.loc["PCK1", "highest_type"] not in ("PT-A", "PT-B", "PT-C") or bool(gene_table.loc["PCK1", "kept_filtered"]) or int(gene_table[gene_table.highest_type.isin(["PT-A", "PT-B", "PT-C"])].kept_filtered.sum()) != 0 or len(gene_table[gene_table.highest_type.isin(["PT-A", "PT-B", "PT-C"])]) != 34:
        raise SystemExit("Prose on the 34 PT genes does not match the filter table.")
    if float(relations.loc["CPTAC", "r_lo"]) > 0 or float(relations.loc["TCGA", "r_lo"]) <= 0 or float(relations.loc["E-MTAB-1980", "r_lo"]) <= 0:
        raise SystemExit("Prose on the Pearson intervals does not match the table.")
    T["filtered_n"], T["strict_n"], T["kept_1cp"] = str(c["filtered"]), str(c["filtered_dct_cnt_only"]), str(c["kept_reach_1cp10k"])
    order = ["DCT", "CNT", "IC-A", "PC", "TAL", "IC-PC"]
    T["kept_types"] = ", ".join(f"{c['kept_by_type'][k]} {k}" for k in order)
    T["podo_n"] = {1: "one"}.get(len(c["kept_podo_above_table_value"]), str(len(c["kept_podo_above_table_value"])))
    T["podo_gene"] = r"\textit{" + ", ".join(c["kept_podo_above_table_value"]) + "}"

    def mg(cohort, score):
        return marginal[(marginal.cohort == cohort) & (marginal.score == score)].iloc[0]
    FILT, UNF, STRICT, IDX, PTS = "Distal comparator, filtered", "Distal comparator, unfiltered", "Distal comparator, DCT and CNT only", "Non-PT nephron index", "PT 10 genes"
    hrc = ("HR", "lo", "hi")
    for key, cohort in cohorts.items():
        T[f"meas_{key}"] = str(int(measured.loc[cohort, "filtered_measured"]))
        T[f"f_long_{key}"] = long_hr(mg(cohort, FILT), hrc)
        T[f"f_hr_{key}"] = num(mg(cohort, FILT).HR)
        T[f"r_pt_{key}"], T[f"rho_pt_{key}"] = num(relations.loc[cohort, "r_pt_filtered"]), num(relations.loc[cohort, "rho_pt_filtered"])
        T[f"r_ci_{key}"] = span(relations.loc[cohort, "r_lo"], relations.loc[cohort, "r_hi"])
    names_c = list(cohorts.values())
    label_short = {"specific to PT over the distal set": "PT favored", "not separable from the distal set in this cohort": "not separable"}

    def jn(cohort, comparator):
        return joint[(joint.cohort == cohort) & (joint.comparator == comparator)].iloc[0]

    def line(label, cells):
        return "    " + label + " & " + " & ".join(cells) + r" \\"
    lines = [line("Filtered genes measured, of " + T["filtered_n"], [str(int(measured.loc[x, "filtered_measured"])) for x in names_c]),
             line("Patients, deaths", [f"{int(mg(x, PTS).n)}, {int(mg(x, PTS).events)}" for x in names_c]), r"    \midrule",
             line("PT score, marginal", [est(mg(x, PTS), 3, hrc) for x in names_c]), line("Comparator, 137 genes, marginal", [est(mg(x, UNF), 3, hrc) for x in names_c]),
             line("Comparator, filtered, marginal", [est(mg(x, FILT), 3, hrc) for x in names_c]), line("DCT and CNT only, marginal", [est(mg(x, STRICT), 3, hrc) for x in names_c]), line("Non-PT index, marginal", [est(mg(x, IDX), 3, hrc) for x in names_c]), r"    \midrule"]
    for comparator, label in (("filtered", "Joint, filtered"), ("filtered, DCT and CNT only", "Joint, DCT and CNT only")):
        lines.append(line(f"{label}: PT", [est(jn(x, comparator), 3, ("pt_hr", "pt_lo", "pt_hi")) for x in names_c]))
        lines.append(line(f"{label}: comparator", [est(jn(x, comparator), 3, ("comparator_hr", "comparator_lo", "comparator_hi")) for x in names_c]))
        lines.append(line(f"{label}: rule label", [label_short[jn(x, comparator).specificity_label] for x in names_c]))
    lines.append(r"    \midrule")

    def pc(cohort, score):
        return num(percentile[(percentile.cohort == cohort) & (percentile.score == score)].iloc[0].percentile, 2)
    lines += [line("Percentile, PT", [pc(x, PTS) for x in names_c]), line("Percentile, comparator, 137 genes", [pc(x, UNF) for x in names_c]), line("Percentile, comparator, filtered", [pc(x, FILT) for x in names_c]), r"    \midrule",
              line("PT with filtered score, r", [f"{num(relations.loc[x, 'r_pt_filtered'])} ({span(relations.loc[x, 'r_lo'], relations.loc[x, 'r_hi'])})" for x in names_c]), line("PT with filtered score, $\\rho$", [num(relations.loc[x, "rho_pt_filtered"]) for x in names_c]),
              line("Index with filtered score, $\\rho$", [num(relations.loc[x, "rho_filtered_index"]) for x in names_c]), line("Index with 137-gene score, $\\rho$", [num(relations.loc[x, "rho_unfiltered_index"]) for x in names_c])]
    T["table_comparator"] = "\n".join(lines)

    # S5-D.
    d = pd.read_csv(R / "s5d_admixture" / "elements_by_set.csv")
    rules = pd.read_csv(R / "s5d_admixture" / "rule_element_rows.csv")
    not_rebuilt = pd.read_csv(R / "s5d_admixture" / "background_not_rebuilt_for_comparison.csv").set_index("cohort")
    T["gate_d"] = str(json.loads((R / "s5d_admixture" / "run_summary.json").read_text())["gate_values_compared"])
    changed = d[d.met_changed]
    if sorted(zip(changed.cohort, changed.set, changed.element)) != [("TCGA", "flagged excluded", "A3"), ("TCGA", "flagged excluded", "Subset")]:
        raise SystemExit("Prose names A3 and Subset in TCGA only; the table differs.")
    if not d[d.element.isin(["G1", "G2", "G3"])].met.all() or d[d.element.isin(["E1", "E2", "E3", "E4"])].met.any():
        raise SystemExit("Prose says all gates pass and no E element is met; the table differs.")
    pairs = pd.read_csv(R / "s5d_admixture" / "elements_two_cohort.csv")
    if sorted(pairs[pairs.met_changed].element) != ["A3", "Subset"] or set(pairs[pairs.met_changed].pairing) != {"flagged excluded in both cohorts"}:
        raise SystemExit("Prose on the pairings does not match the table.")

    def rule(cohort, set_name, analysis, column="estimate"):
        return float(rules[(rules.cohort == cohort) & (rules.set == set_name) & (rules.analysis == analysis)].iloc[0][column])
    M = "Attributable PT share, mean of genes, cortex_rich anchor, median tumor"
    P = "Attributable PT share, mean of genes, cortex_rich anchor, p90 tumor"
    SH = "Share of tumors with attributable PT above 0.5, cortex_rich anchor"
    R2 = "OOB spline R2 PT on I_log"
    T["a3_all"] = f"{num(rule('TCGA', 'all tumors', M))} and {num(rule('TCGA', 'all tumors', P))}"
    T["a3_sub"] = f"{num(rule('TCGA', 'flagged excluded', M))} and {num(rule('TCGA', 'flagged excluded', P))}"
    T["sub_all"], T["sub_sub"] = num(rule("TCGA", "all tumors", SH)), num(rule("TCGA", "flagged excluded", SH))
    T["sub_count"] = str(int(rule("TCGA", "flagged excluded", "tumors above 0.5, cortex-rich anchor, count")))
    T["p90_not"], T["p90_rebuilt"] = num(not_rebuilt.loc["TCGA", "p90"], 4), num(rule("TCGA", "flagged excluded", P), 4)
    if int(not_rebuilt.loc["TCGA", "count_above_half"]) != int(T["sub_count"]):
        raise SystemExit("Prose says the count above one half is the same; it is not.")
    T["r2_all"], T["r2_flag"], T["r2_cc"] = num(rule("CPTAC", "all tumors", R2)), num(rule("CPTAC", "flagged excluded", R2)), num(rule("CPTAC", "labeled clear-cell", R2))
    sets = [("TCGA", None), ("TCGA", "flagged excluded"), ("CPTAC", None), ("CPTAC", "flagged excluded"), ("CPTAC", "labeled clear-cell")]
    limits = {"E1": "E1: $R^2$ at least 0.30", "E3": "E3: median share at least 0.50", "E4": "E4: cosine at least 0.95", "A1": "A1: $R^2$ at most 0.10, upper at most 0.20", "A2": "A2: attenuation at most 0.20", "E2": "E2: attenuation at least 0.50", "A3": "A3: median at most 0.20, p90 at most 0.50", "A4": "A4: SD ratio at least 0.8, HR below 1", "A5": "A5: fold spread at least 3", "Subset": "Subset: share above 0.5 at least 0.10"}
    lines = []
    for element, label in limits.items():
        cells = []
        for cohort, name in sets:
            if element in ("E2", "A2") and cohort == "CPTAC":
                cells.append("--")
                continue
            part = d[(d.cohort == cohort) & (d.element == element)]
            if name is None:
                row = part.iloc[0]
                value, met = row.all_tumor_value, bool(row.all_tumor_met)
            else:
                row = part[part.set == name].iloc[0]
                value, met = row.value, bool(row.met)
            value = value.split(";")[0].replace("cortex-rich ", "").replace("cosine ", "").replace(", HR", "; HR") if element in ("Subset", "E4", "A4") else value
            value = re.sub(r"(?<![\d.])-(\d)", r"$-$\1", value)
            cells.append(f"{value}; {'met' if met else 'no'}")
        lines.append(line(label, cells))
    T["table_elements"] = "\n".join(lines)

    text = TEMPLATE.read_text()
    for key, value in T.items():
        text = text.replace(f"<<{key}>>", value)
    missing = sorted(set(re.findall(r"<<(\w+)>>", text)))
    if missing:
        raise SystemExit(f"Unfilled tokens: {missing}")
    TARGET.write_text(text)
    print("written", TARGET, len(T), "tokens")


if __name__ == "__main__":
    main()
