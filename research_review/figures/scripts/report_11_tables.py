"""Build LaTeX tables for report 11 from output files and assemble the report from its template.
    .venv/bin/python -I research_review/figures/scripts/report_11_tables.py
"""
import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
R = ROOT / "results" / "remediation_2026-11-05" / "hypoxia"
TEMPLATE = Path(__file__).with_name("report_11_template.tex")
TARGET = ROOT / "research_review" / "11_hypoxia_feasibility.tex"
SEVEN = ["hallmark_hypoxia", "hif_target", "vegf_ligand_hypoxia", "buffa_metagene", "winter_up", "ragnum32", "immotion_angio"]
NAMES = dict(hallmark_hypoxia="Hallmark Hypoxia", hif_target="HIF targets", vegf_ligand_hypoxia="VEGF ligand, hypoxia", buffa_metagene="Buffa metagene", winter_up="Winter metagene", ragnum32="Ragnum signature", immotion_angio="IMmotion150 angiogenesis", glycolysis="Glycolysis", angiogenesis="Angiogenesis", hypoxia_glycolysis="Hypoxia-glycolysis", endothelial_angio="Endothelial")


def tex(text):
    text = str(text)
    for a, b in (("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("_", r"\_"), ("#", r"\#")):
        text = text.replace(a, b)
    return text


def m(value, digits=3):
    return f"{value:.{digits}f}".replace("-", "$-$")


def iv(lo, hi, digits=3):
    return f"{m(lo, digits)} to {m(hi, digits)}"


def sets_table():
    data = json.loads((R / "gene_sets.json").read_text())["sets"]
    gate = pd.read_csv(R / "a_axes" / "gate_scores.csv")
    gate = gate[gate.set == "all tumors"]
    rows = [("hallmark_hypoxia", "Hallmark Hypoxia", "MSigDB Hallmark 2020 through Enrichr", "Mixed cell types; 200 genes, ALDOB, FBP1 and PCK1 removed"),
            ("hif_target", "HIF targets", "This repository", "Curated here; contains CA9, VEGFA, EGLN3"),
            ("vegf_ligand_hypoxia", "VEGF ligand, hypoxia", "This repository", "Curated here; 7 of 9 genes shared with HIF targets"),
            ("buffa_metagene", "Buffa metagene", "MSigDB card (Table S5) and Table 2 of the paper", "Head and neck, breast; ALDOA restored from Table 2, giving the stated 51"),
            ("winter_up", "Winter metagene", "MSigDB card WINTER\\_HYPOXIA\\_UP", "Head and neck; the card named METAGENE is the literature seed list and was not used"),
            ("ragnum32", "Ragnum signature", "Table 2 of the paper", "Prostate, pimonidazole; 17 proliferation, 3 DNA repair, 12 hypoxia genes"),
            ("immotion_angio", "IMmotion150 angiogenesis", "Methods of the paper", "Metastatic RCC trial specimens; matches the repository list")]
    lines = [r"\begin{table}[tbp]", r"\centering\footnotesize",
             r"\caption{\textbf{Scores, with where each list came from.} Used: genes with cohort mean $\log_2(\mathrm{TPM}+1)$ at least 1 and nonzero SD in TCGA and CPTAC; all annotated genes with nonzero SD in E-MTAB-1980. None of the published lists was derived in kidney, except IMmotion150, which was chosen in advance for renal trial specimens. Source: \code{gene_sets.json} and \code{gate_scores.csv}.}\label{tab:sets}",
             r"\begin{tabularx}{\linewidth}{L{2.75cm} r r r r L{3.4cm} Y}", r"\toprule", r"Score & Genes & TCGA & CPTAC & E-MTAB & Source & Derived in, and notes \\", r"\midrule"]
    for key, name, source, note in rows:
        used = gate[gate.score == key].set_index("cohort").genes_used
        lines.append(f"{name} & {len(data[key]['genes_after_removal'])} & {int(used['TCGA'])} & {int(used['CPTAC'])} & {int(used['E-MTAB-1980'])} & {source} & {note} \\\\")
    lines += [r"\bottomrule", r"\end{tabularx}", r"\end{table}"]
    return "\n".join(lines)


def isoform_table():
    evidence = json.loads((R / "gene_sets.json").read_text())["isoform_evidence"]
    cite = {"raval2005_PMC1157001.xml": r"\autocite{raval2005}", "gordan2008_PMC2621440.xml": r"\autocite{gordan2008}", "hu2003_PMC309606.xml": r"\autocite{hu2003hif}", "gordan2007_PMC3145406.xml": r"\autocite{gordan2007}"}
    lines = [r"\begin{table}[tbp]", r"\centering\footnotesize",
             r"\caption{\textbf{What the retrieved text supports on HIF-1 and HIF-2 preference.} Each phrase was checked by the build script against the retrieved file. Abstract only for Raval 2005, Gordan 2007 and Hu 2003, whose retrievable records have no body text. Source: \code{gene_sets.json}.}\label{tab:isoform}",
             r"\begin{tabularx}{\linewidth}{L{1.6cm} Y L{2.2cm} L{3.2cm}}", r"\toprule", r"Source & Retrieved phrase & Genes named & Direction and system \\", r"\midrule"]
    for item in evidence:
        phrase = tex(item["phrase"]).replace("α", r"$\alpha$").replace("–", "--")
        lines.append(f"{cite[item['source']]} & {phrase} & {' '.join(item['genes']) if item['genes'] else 'none'} & {tex(item['direction'])}; {tex(item['system'])} \\\\")
    lines += [r"\bottomrule", r"\end{tabularx}", r"\end{table}"]
    return "\n".join(lines)


def gate_table():
    g = pd.read_csv(R / "a_axes" / "gate_scores.csv")
    lines = [r"\begin{table}[tbp]", r"\centering\footnotesize",
             r"\caption{\textbf{Separability of each score from the PT score.} A1: $R^2$ on a restricted cubic spline of PT. A2: mean SD within PT deciles over overall SD. A3: Spearman-Brown reliability of the residual on PT and G. A4: percentile of A3 in 200 R-P sets. A5: $R^2$ of the residual on composition. The gate applies to Hallmark Hypoxia; the others are reported. TCGA n = 533, CPTAC n = 110, E-MTAB-1980 n = 101. Source: \code{gate_scores.csv}.}\label{tab:gate}",
             r"\setlength{\tabcolsep}{3pt}", r"\begin{tabularx}{\linewidth}{Y r r r r r r r r r r}", r"\toprule",
             r" & \multicolumn{5}{c}{TCGA} & \multicolumn{5}{c}{CPTAC} \\ \cmidrule(lr){2-6}\cmidrule(lr){7-11}", r"Score & A1 & A2 & A3 & A4 & A5 & A1 & A2 & A3 & A4 & A5 \\", r"\midrule"]
    a = g[(g.set == "all tumors") & (g.cohort == "TCGA")].set_index("score")
    b = g[(g.set == "all tumors") & (g.cohort == "CPTAC")].set_index("score")
    for key in SEVEN:
        x, y = a.loc[key], b.loc[key]
        lines.append(f"{NAMES[key]} & {x.A1_r2_on_pt:.3f} & {x.A2_decile_sd_ratio:.3f} & {x.A3_residual_reliability:.3f} & {x.A4_percentile_in_RP:.1f} & {x.A5_r2_residual_on_composition:.3f} & {y.A1_r2_on_pt:.3f} & {y.A2_decile_sd_ratio:.3f} & {y.A3_residual_reliability:.3f} & {y.A4_percentile_in_RP:.1f} & {y.A5_r2_residual_on_composition:.3f} \\\\")
    lines += [r"\bottomrule", r"\end{tabularx}", r"\end{table}"]
    return "\n".join(lines)


def calibration_table():
    t = pd.read_csv(R / "a_axes" / "calibration_pt_with_scores.csv")
    gate = pd.read_csv(R / "a_axes" / "gate_scores.csv")
    flag = gate[gate.set == "flagged excluded"].set_index(["cohort", "score"]).r_pt
    lines = [r"\begin{table}[tbp]", r"\centering\scriptsize",
             r"\caption{\textbf{PT with each score against random gene sets.} r: Pearson, with the patient bootstrap 95 percent interval in parentheses. RE: percentile among 2000 random sets matched on size and mean expression decile. RES: matched on mean decile and SD tercile as well. Given G: partial r on the global expression covariate. No flag: r without flagged tumors. Stars mark values outside the central 95 percent of RE. Source: \code{calibration_pt_with_scores.csv}.}\label{tab:calibration}",
             r"\setlength{\tabcolsep}{1.6pt}", r"\begin{tabularx}{\linewidth}{Y l r r r r l r r r r r}", r"\toprule",
             r" & \multicolumn{5}{c}{TCGA} & \multicolumn{5}{c}{CPTAC} & E-MTAB \\ \cmidrule(lr){2-6}\cmidrule(lr){7-11}\cmidrule(lr){12-12}", r"Score & r (interval) & RE & RES & Given G & No flag & r (interval) & RE & RES & Given G & No flag & r \\", r"\midrule"]
    for key in SEVEN + ["glycolysis", "angiogenesis"]:
        a = t[(t.cohort == "TCGA") & (t.score == key)].iloc[0]
        b = t[(t.cohort == "CPTAC") & (t.score == key)].iloc[0]
        c = t[(t.cohort == "E-MTAB-1980") & (t.score == key)].iloc[0]
        fa = m(flag[("TCGA", key)]) if ("TCGA", key) in flag.index else "--"
        fb = m(flag[("CPTAC", key)]) if ("CPTAC", key) in flag.index else "--"
        star_a, star_b, star_c = ("*" if x.beyond_RE else "" for x in (a, b, c))
        lines.append(f"{NAMES[key]} & {m(a.r)} ({m(a.lo, 2)}, {m(a.hi, 2)}) & {a.percentile_RE:.2f}{star_a} & {a.percentile_RES:.2f} & {m(a.partial_r_given_G)} & {fa} & {m(b.r)} ({m(b.lo, 2)}, {m(b.hi, 2)}) & {b.percentile_RE:.2f}{star_b} & {b.percentile_RES:.2f} & {m(b.partial_r_given_G)} & {fb} & {m(c.r)}{star_c} \\\\")
    lines += [r"\bottomrule", r"\end{tabularx}", r"\end{table}"]
    return "\n".join(lines)


def immune_table():
    t = pd.read_csv(R / "c_immune" / "immune_partial.csv")
    decision = json.loads((R / "c_immune" / "immune_decision.json").read_text())
    labels = dict(decision["secondary_labels"])
    for k, v in decision["labels"].items():
        labels[f"hallmark_hypoxia|{k}"] = v
    lines = [r"\begin{table}[tbp]", r"\centering\scriptsize",
             r"\caption{\textbf{Immune limb: partial r given a spline of PT and clinical covariates.} TCGA: purity, grade, stage, age and sex, 483 patients, site-cluster bootstrap 95 percent interval. CPTAC: grade, stage, age and sex, 109 patients, patient bootstrap interval. R-P: central 95 percent of matched random scores. The label for Hallmark governs the limb; the others apply the same rule and are reported. Source: \code{immune_partial.csv}, \code{immune_decision.json}.}\label{tab:immune}",
             r"\setlength{\tabcolsep}{1.8pt}", r"\begin{tabularx}{\linewidth}{Y l r l l r l l}", r"\toprule",
             r"Score, outcome & TCGA r (interval) & q & R-P & CPTAC r (interval) & q & R-P & Label \\", r"\midrule"]
    for outcome, title in (("myeloid_inflammation", "Myeloid module"), ("immune", "Immune module")):
        lines.append(rf"\multicolumn{{8}}{{l}}{{\textit{{{title}}}}} \\")
        for key in SEVEN:
            a = t[(t.cohort == "TCGA") & (t.score == key) & (t.outcome == outcome)].iloc[0]
            b = t[(t.cohort == "CPTAC") & (t.score == key) & (t.outcome == outcome)].iloc[0]
            q_a = "$<$0.001" if a.q < 0.001 else f"{a.q:.3f}"
            q_b = "$<$0.001" if b.q < 0.001 else f"{b.q:.3f}"
            label = labels[f"{key}|{outcome}"].capitalize()
            lines.append(f"{NAMES[key]} & {m(a.partial_r)} ({iv(a.lo, a.hi)}) & {q_a} & {m(a.RP_q025)} to {m(a.RP_q975)} & {m(b.partial_r)} ({iv(b.lo, b.hi)}) & {q_b} & {m(b.RP_q025)} to {m(b.RP_q975)} & {label} \\\\")
    lines += [r"\bottomrule", r"\end{tabularx}", r"\end{table}"]
    return "\n".join(lines)


def morphology_table():
    t = pd.read_csv(R / "d_morphology" / "morphology_scores.csv").set_index("score")
    flag = pd.read_csv(R / "f_flag_labels" / "morphology_noflag.csv").set_index("score")
    decision = json.loads((R / "d_morphology" / "morphology_decision.json").read_text())
    flag_labels = json.loads((R / "f_flag_labels" / "flag_decision.json").read_text())["morphology_labels"]
    lines = [r"\begin{table}[tbp]", r"\centering\scriptsize",
             r"\caption{\textbf{Morphology limb: mean-pooled ridge, whole-site folds, 510 patients.} T1 and T2 with the site-cluster bootstrap 95 percent interval on fixed predictions. Pct: percentile of T2 among R-P scores. Excess: T2 minus the R-P median, with its site-cluster interval against 200 R-P scores. Direct: Spearman of the score with a prediction trained on the score itself. No flag: refit without flagged tumors, 482 patients. Permutation q is 0.001 to 0.012 in the first set (\code{morphology_scores.csv}). Source: \code{morphology_scores.csv}, \code{morphology_noflag.csv}.}\label{tab:morphology}",
             r"\setlength{\tabcolsep}{1.6pt}", r"\begin{tabularx}{\linewidth}{Y r r r r l r l l r l}", r"\toprule",
             r" & & & \multicolumn{2}{c}{R-P} & & & & \multicolumn{3}{c}{No flag} \\ \cmidrule(lr){4-5}\cmidrule(lr){9-11}", r"Score & Direct & T1 & Median & Pct & T2 (interval) & T3 & Excess (interval) & Label & T2, Pct & Label \\", r"\midrule"]
    for key in SEVEN:
        x, y = t.loc[key], flag.loc[key]
        lines.append(f"{NAMES[key]} & {x.direct_recovery_rho:.3f} & {x.T1:.3f} & {x.RP_median_T2:.3f} & {x.percentile_RP_T2:.2f} & {x.T2:.3f} ({x.T2_lo:.2f}, {x.T2_hi:.2f}) & {x.T3:.3f} & {m(x.excess_T2)} ({m(x.excess_T2_lo, 2)}, {m(x.excess_T2_hi, 2)}) & {decision['labels_all_scores'][key].capitalize()} & {y.T2:.3f}, {y.percentile_RP_T2:.2f} & {flag_labels[key].capitalize()} \\\\")
    lines += [r"\bottomrule", r"\end{tabularx}", r"\end{table}"]
    return "\n".join(lines)


def survival_table():
    s = pd.read_csv(R / "g_survival" / "survival_scores.csv")
    lines = [r"\begin{table}[tbp]", r"\centering\scriptsize",
             r"\caption{\textbf{Survival: hazard ratio per SD of each score given PT, stratified on stage.} TCGA: age, sex, grade, ABSOLUTE purity, 483 patients, 164 deaths. CPTAC: age, sex, grade, 104 patients, 21 deaths. E-MTAB-1980: age, sex, grade, 99 patients, 23 deaths. Parentheses: Wald 95 percent interval. Pct: percentile in matched random scores. $\Delta$C is paired out-of-bag (500 resamples), concordance within stage strata, score beyond PT. Source: \code{survival_scores.csv}.}\label{tab:survival}",
             r"\setlength{\tabcolsep}{1.8pt}", r"\begin{tabularx}{\linewidth}{Y l r l l r l r}", r"\toprule",
             r"Score & TCGA HR (interval) & Pct & TCGA $\Delta$C (interval) & CPTAC HR (interval) & Pct & E-MTAB HR (interval) & Pct \\", r"\midrule"]
    for key in SEVEN:
        a = s[(s.cohort == "TCGA") & (s.score == key)].iloc[0]
        b = s[(s.cohort == "CPTAC") & (s.score == key)].iloc[0]
        c = s[(s.cohort == "E-MTAB-1980") & (s.score == key)].iloc[0]
        lines.append(f"{NAMES[key]} & {a.score_m2_hr:.3f} ({a.score_m2_lo:.3f}, {a.score_m2_hi:.3f}) & {a.percentile_RP:.1f} & {m(a.dc_M2_M1, 4)} ({m(a.dc_M2_M1_lo, 4)}, {m(a.dc_M2_M1_hi, 4)}) & {b.score_m2_hr:.3f} ({b.score_m2_lo:.3f}, {b.score_m2_hi:.3f}) & {b.percentile_RP:.1f} & {c.score_m2_hr:.3f} ({c.score_m2_lo:.3f}, {c.score_m2_hi:.3f}) & {c.percentile_RP:.1f} \\\\")
    lines += [r"\bottomrule", r"\end{tabularx}", r"\end{table}"]
    return "\n".join(lines)


def pairwise_table():
    t = pd.read_csv(R / "a_axes" / "pairwise_scores.csv")
    lines = [r"\begin{table}[tbp]", r"\centering\scriptsize",
             r"\caption{\textbf{Pairwise overlap and correlation among the seven scores.} Shared: genes used in both in TCGA. Pearson r in each cohort, then r recomputed with shared genes removed from both scores. TCGA n = 533, CPTAC n = 110, E-MTAB-1980 n = 101. Source: \code{pairwise_scores.csv}, which also holds the residual on PT and the descriptive lists.}\label{tab:pairwise}",
             r"\setlength{\tabcolsep}{3pt}", r"\begin{tabularx}{\linewidth}{Y r r r r r r r}", r"\toprule",
             r" & & \multicolumn{3}{c}{r} & \multicolumn{3}{c}{r, shared genes removed} \\ \cmidrule(lr){3-5}\cmidrule(lr){6-8}", r"Pair & Shared & TCGA & CPTAC & E-MTAB & TCGA & CPTAC & E-MTAB \\", r"\midrule"]
    for i, a in enumerate(SEVEN):
        for b in SEVEN[i + 1:]:
            row = t[(t.a == a) & (t.b == b)].set_index("cohort")
            lines.append(f"{NAMES[a]}, {NAMES[b]} & {int(row.loc['TCGA', 'shared'])} & {m(row.loc['TCGA', 'r'])} & {m(row.loc['CPTAC', 'r'])} & {m(row.loc['E-MTAB-1980', 'r'])} & {m(row.loc['TCGA', 'r_shared_removed'])} & {m(row.loc['CPTAC', 'r_shared_removed'])} & {m(row.loc['E-MTAB-1980', 'r_shared_removed'])} \\\\")
    lines += [r"\bottomrule", r"\end{tabularx}", r"\end{table}"]
    return "\n".join(lines)


def rule_table():
    table = pd.read_csv(R.parent / "s4_adjudication" / "p12_rule_per_score.csv")
    lines = [r"\begin{table}[tbp]", r"\centering\footnotesize",
             r"\caption{\textbf{The written rule with each score in the primary seat (post hoc).} Labels are those of the saved outputs, applied through the same functions. The role was additional result in all seven rows. Hallmark Hypoxia is the declared primary and gives the verdict of record. Source: \code{s4_adjudication/p12_rule_per_score.csv}.}\label{tab:ruleperscore}",
             r"\begin{tabularx}{\linewidth}{Y l l l l l}", r"\toprule", r"Score & Gate & Myeloid & Immune limb & Morphology & Verdict \\", r"\midrule"]
    for row in table.itertuples():
        lines.append(f"{NAMES[row.score]} & {'Pass' if row.gate_passes else 'Fail'} & {row.myeloid_label.capitalize()} & {row.immune_limb.capitalize()} & {row.morphology_label.capitalize()} & {tex(row.verdict)} \\\\")
    lines += [r"\bottomrule", r"\end{tabularx}", r"\end{table}"]
    return "\n".join(lines)


def assemble():
    text = TEMPLATE.read_text(encoding="utf-8")
    for key, function in dict(SETS=sets_table, ISOFORM=isoform_table, GATE=gate_table, PAIRWISE=pairwise_table, CALIBRATION=calibration_table, IMMUNE=immune_table, MORPHOLOGY=morphology_table, SURVIVAL=survival_table, RULE=rule_table).items():
        text = text.replace(f"%%TABLE:{key}%%", function())
    left = re.findall(r"%%TABLE:\w+%%", text)
    if left:
        raise SystemExit(f"Tables left unfilled: {left}")
    TARGET.write_text(text, encoding="utf-8")
    print("wrote", TARGET)


if __name__ == "__main__":
    assemble()
