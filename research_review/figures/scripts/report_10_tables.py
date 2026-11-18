"""Build LaTeX tables for report 10 from output files, and write the assembled report from its template.
    .venv/bin/python research_review/figures/scripts/report_10_tables.py
"""
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "results" / "remediation_2026-11-05"
TEMPLATE = Path(__file__).with_name("report_10_template.tex")
TARGET = ROOT / "research_review" / "10_completed_analyses.tex"


def tex(text):
    text = str(text)
    for a, b in (("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("_", r"\_"), ("#", r"\#")):
        text = text.replace(a, b)
    return text


def ci(lo, hi, digits=3):
    return f"({lo:.{digits}f}, {hi:.{digits}f})"


def triage():
    t = pd.read_csv(OUT / "s2_triage" / "triage.csv").fillna("")
    order = {"runnable now": 0, "already done in stage 1": 1, "blocked": 2, "not worth running": 3}
    t["o"] = t["class"].map(order)
    t = t.sort_values("o", kind="stable")
    lines = [r"\begingroup\small", r"\begin{longtable}{>{\raggedright\arraybackslash}p{4.3cm}>{\raggedright\arraybackslash}p{1.9cm}>{\raggedright\arraybackslash}p{7.6cm}}",
             r"\caption{\textbf{Triage of every planned, partial or blocked item, and of the analyses added in this stage.} Inventory numbers (\#) refer to \code{research_review/02_analysis_inventory.md}; E numbers refer to \code{RESEARCH_EXTENSIONS.md}. Source: \code{results/remediation_2026-11-05/s2_triage/triage.csv}.}\label{tab:triage}\\",
             r"\toprule", r"Item (inventory status) & Class & Reason \\", r"\midrule", r"\endfirsthead", r"\toprule", r"Item (inventory status) & Class & Reason \\", r"\midrule", r"\endhead", r"\bottomrule", r"\endlastfoot"]
    for _, row in t.iterrows():
        lines.append(f"{tex(row['item'])} ({tex(row.inventory_status)}) & {tex(row['class'])} & {tex(row.reason)} \\\\")
    lines += [r"\end{longtable}", r"\endgroup"]
    return "\n".join(lines)


NAMES = dict(fatty_acid_oxidation="FAO", hif_target="HIF targets", vegf_ligand_hypoxia="VEGF ligand, hypoxia", angiogenesis="Angiogenesis", immotion_angio="IMmotion angiogenesis", endothelial_angio="Endothelial", glycolysis="Glycolysis", hypoxia_glycolysis="Hypoxia, glycolysis", oxphos_tca="OXPHOS, TCA", t_effector="T effector", immune="Immune", immotion_teff="IMmotion T effector", javelin26="JAVELIN 26", mtorc1="mTORC1", nutrient_stress_upr="Nutrient stress, UPR", mtor_stress="mTOR stress", emt="EMT", stromal="Stromal", myeloid_inflammation="Myeloid inflammation", immotion_myeloid="IMmotion myeloid")
ORDER = ["hif_target", "glycolysis", "hypoxia_glycolysis", "mtor_stress", "emt", "angiogenesis", "immune", "stromal", "vegf_ligand_hypoxia", "endothelial_angio", "t_effector", "myeloid_inflammation", "mtorc1", "nutrient_stress_upr", "oxphos_tca", "fatty_acid_oxidation", "immotion_angio", "immotion_teff", "immotion_myeloid", "javelin26"]
STATE = {"stable": "stable", "no association": "none", "unadjusted only": "U only"}
ACROSS = {"replicates": "replicates", "not replicated at this precision": "not at this precision", "sign discordant": "discordant"}


def axes():
    t = pd.read_csv(OUT / "s2c_module_axes" / "axes_intervals.csv")
    labels = pd.read_csv(OUT / "s2c_module_axes" / "axes_labels.csv").set_index("axis")
    ref = pd.read_csv(OUT / "s2c_module_axes" / "random_reference.csv")
    lines = [r"\begin{table}[tbp]", r"\centering\footnotesize",
             r"\caption{\textbf{PT with 20 axes, unadjusted, with the reading rules.} TCGA n = 533, CPTAC n = 110. Parentheses: 2000-resample patient bootstrap percentile interval. State applies the simultaneous interval rule across the four versions: stable, U only (unadjusted only), or none (no association). Random: percentile of the observed r among 2000 random gene sets matched on size only, superseded by report 11 for HIF, VEGF, glycolysis and angiogenesis axes; an asterisk marks r outside the central 95 percent. Families A, B and C are separated by rules. Source: \code{results/remediation_2026-11-05/s2c_module_axes/}.}\label{tab:axes}",
             r"\setlength{\tabcolsep}{3.2pt}", r"\begin{tabularx}{\linewidth}{Y r l r r l r l}", r"\toprule",
             r"Axis & TCGA r & (95\% CI) & State & Random & CPTAC r (95\% CI) & State, random & Across cohorts \\", r"\midrule"]
    previous = None
    for axis in ORDER:
        family = labels.loc[axis, "family"]
        if previous and family != previous:
            lines.append(r"\midrule")
        previous = family
        a = t[(t.cohort == "TCGA") & (t.axis == axis) & (t.version == "U")].iloc[0]
        b = t[(t.cohort == "CPTAC") & (t.axis == axis) & (t.version == "U")].iloc[0]
        ra = ref[(ref.cohort == "TCGA") & (ref.axis == axis)].iloc[0]
        rb = ref[(ref.cohort == "CPTAC") & (ref.axis == axis)].iloc[0]
        star_a = "*" if ra.beyond_random else ""
        star_b = "*" if rb.beyond_random else ""
        lines.append(f"{NAMES[axis]} & {a.r:+.3f} & {ci(a.lo, a.hi)} & {STATE[labels.loc[axis, 'tcga_state']]} & {ra.percentile:.2f}{star_a} & {b.r:+.3f} {ci(b.lo, b.hi)} & {STATE[labels.loc[axis, 'cptac_state']]}, {rb.percentile:.2f}{star_b} & {ACROSS[labels.loc[axis, 'across']]} \\\\")
    lines += [r"\bottomrule", r"\end{tabularx}", r"\end{table}"]
    return "\n".join(lines)


def flag():
    t = pd.read_csv(OUT / "s2d_flag_swap" / "sensitivity_results.csv")
    rows = [("TCGA PT HR, M3 covariates", "TCGA PT HR, M3"), ("TCGA PT HR, no purity", "TCGA PT HR, no purity"), ("CPTAC PT HR, 4 covariates", "CPTAC PT HR"), ("CPTAC PT HR, Firth", "CPTAC PT HR, Firth"), ("H1 MIL ensemble, restricted", "H1 MIL, restricted"), ("H1 ridge ensemble, restricted", "H1 ridge, restricted"), ("H1 ridge, complete refit in the set", "H1 ridge, refit"),
            ("Delta C, RNA PT beyond clinical and ABSOLUTE", r"$\Delta$C, RNA PT"), ("Delta C, image PT beyond clinical and ABSOLUTE", r"$\Delta$C, image PT"), ("Delta C, image PT beyond RNA PT", r"$\Delta$C, image beyond RNA"), ("TCGA PT with FAO, Pearson", "TCGA r, FAO"), ("CPTAC PT with FAO, Pearson", "CPTAC r, FAO"), ("TCGA PT with myeloid inflammation, Pearson", "TCGA r, myeloid"), ("CPTAC PT with myeloid inflammation, Pearson", "CPTAC r, myeloid")]
    lines = [r"\begin{table}[tbp]", r"\centering\footnotesize",
             r"\caption{\textbf{Main results in the reference set and without the flagged tumors.} Set B removes 30 TCGA or 8 CPTAC tumors with CA9 and NDUFA4L2 both low; gene z-scores are recomputed in the set. Sets C, D and E did not change any reading other than those of set B and are in the source file. Read: robust if the estimate is inside the reference interval and the interval's status against the null is unchanged. Everything here is post hoc. Bootstrap limits can differ in the third decimal from \cref{tab:axes} because the resamples differ. Source: \code{results/remediation_2026-11-05/s2d_flag_swap/sensitivity_results.csv}.}\label{tab:flag}",
             r"\begin{tabularx}{\linewidth}{Y r r l r r l l}", r"\toprule", r"Result & n & A all & (95\% CI) & n & B flag out & (95\% CI) & Read \\", r"\midrule"]
    for result, label in rows:
        a = t[(t.result == result) & (t.set == "A all tumors")].iloc[0]
        b = t[(t.result == result) & (t.set == "B flagged excluded")].iloc[0]
        digits = 4 if result.startswith("Delta") else 3
        lines.append(f"{label} & {int(a.n)} & {a.estimate:.{digits}f} & {ci(a.lo, a.hi, digits)} & {int(b.n)} & {b.estimate:.{digits}f} & {ci(b.lo, b.hi, digits)} & {b.read} \\\\")
    lines += [r"\bottomrule", r"\end{tabularx}", r"\end{table}"]
    return "\n".join(lines)


def blocked():
    rows = [
        ("Primary H2 with exact-slide purity (\\#22); pathology review (\\#26)", "No validated slide purity. Reviewer GeoJSON: 25 files, 0 features. \\code{pathology_review_queue.csv} is not reviewed.", "A renal pathologist annotates tumor, benign nephron and stroma on the review packet (\\code{prepare_pathology_review.py}, \\code{slide_annotations.py}) blind to scores. Then fit \\code{hne_pipeline/evaluate.py} H2 with exact-slide purity, and evaluate CTM shares from S2F against the annotations."),
        ("Diagnostic-slide composition at scale (S2F, \\#26)", "\\code{/Volumes/DATA} left the system during a read after 9 slides and is not listed by \\code{diskutil} or the USB device list; 181 of the 197 specified slides have no readable copy here, and these files commonly exceed 200 MB.", "The user checks the drive and backs up its personal files first. Then copy the slides once to healthy storage, verify the GDC md5, point \\code{raw_path} in a copy of the plan at them, and resume \\code{s2f_slide_texture.py} on the MPS device (per-slide checkpoints), then \\code{s2f_analysis.py}. Specification, thresholds and label stay as written."),
        ("Treated-cohort interaction (\\#29, E6)", "Controlled access to IMmotion151, IMmotion150 and JAVELIN Renal 101; the request in \\code{immotion_access_email.md} is an unsent draft and an application is out of scope.", "After access, freeze the 10-gene score and model form, fit OS or PFS on PT, arm, their interaction and the covariates per trial, and report the interaction with a dated specification written before unblinding."),
        ("Encoder identity (D05)", "Weights are about 1.2 GB, over the 200 MB limit.", "With user approval, fetch the revision pinned in report 09 (2ae989a9), re-embed about 20 slides with \\code{hne_pipeline/03_extract_embeddings.py}, compare per-tile cosine with the stored vectors."),
        ("External image validation (D06)", "No image cohort outside the encoder's pretraining corpus is local, and diagnostic slide files commonly exceed 200 MB.", "With user approval, download CPTAC-CCRCC or another non-TCGA cohort to external storage, embed with the frozen encoder at the same scale, apply the frozen ridge and MIL models without refitting, report Spearman with a cohort bootstrap."),
        ("CPTAC tumor purity", "cell.com: HTTP 403. PMC article files: a 1817-byte HTML page in place of the file. Europe PMC \\code{supplementaryFiles}: a 190-byte zip with an empty member.", "Download Clark et al. Tables S1 and S7 in a browser with user approval, place them in a new versioned directory with a receipt, and add purity to version P in \\code{s2c_module_axes.py}."),
        ("MSigDB gene sets", "The download redirects to a login, and no email may be sent to any service.", "The user registers, or the named PanglaoDB set stays as the comparator."),
    ]
    lines = [r"\begingroup\small", r"\begin{longtable}{>{\raggedright\arraybackslash}p{3.3cm}>{\raggedright\arraybackslash}p{4.4cm}>{\raggedright\arraybackslash}p{6.1cm}}",
             r"\caption{\textbf{Blocked items: exact blocker and execution plan.} None of these was executed.}\label{tab:blocked}\\", r"\toprule", r"Item & Exact blocker & Execution plan \\", r"\midrule", r"\endfirsthead", r"\toprule", r"Item & Exact blocker & Execution plan \\", r"\midrule", r"\endhead", r"\bottomrule", r"\endlastfoot"]
    for a, b, c in rows:
        lines.append(f"{a} & {b} & {c} \\\\")
    lines += [r"\end{longtable}", r"\endgroup"]
    return "\n".join(lines)


def main():
    text = TEMPLATE.read_text()
    for marker, builder in (("%%TABLE:triage%%", triage), ("%%TABLE:axes%%", axes), ("%%TABLE:flag%%", flag), ("%%TABLE:blocked%%", blocked)):
        if marker not in text:
            raise SystemExit(f"Missing {marker}")
        text = text.replace(marker, builder())
    left = re.findall(r"%%[A-Z]+:[a-z]+%%", text)
    if left:
        raise SystemExit(f"Unfilled markers: {left}")
    TARGET.write_text(text)
    print("wrote", TARGET)


if __name__ == "__main__":
    main()
