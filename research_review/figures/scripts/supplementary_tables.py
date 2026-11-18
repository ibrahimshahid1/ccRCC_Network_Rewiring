"""Assemble research_review/supplementary_methods.tex and research_review/claim_maps/supplementary_methods.csv.

Every number printed in the supplement passes through a registry that reads it from an output file, formats it and records
source path, selector, column and raw value. The template holds the prose: edit
research_review/figures/scripts/supplementary_template.tex and rerun this script.
    .venv/bin/python -I research_review/figures/scripts/supplementary_tables.py
No statistic is fitted here. Means of a saved column are computed only where the claim map says so in its selector.
"""
import csv
import datetime as dt
import json
import os
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
RES = ROOT / "results" / "remediation_2026-11-05"
ART = ROOT / "ccrcc_analysis" / "artifacts"
RR = ROOT / "research_review"
HYP = RES / "hypoxia"
sys.path.insert(0, str(ROOT / "ccrcc_analysis"))
import modules as mod  # noqa: E402

class Once(dict):
    """A token may be defined twice only with the same display: guards against name collisions."""

    def __setitem__(self, key, value):
        if key in self and self[key]["display"] != value["display"]:
            raise KeyError("token redefined: " + key)
        super().__setitem__(key, value)


TOK = Once()
_counter = [0]
_tables = {}


def rel(p):
    return str(Path(p).relative_to(ROOT))


def tex(s):
    s = str(s)
    for a, b in (("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("_", r"\_"), ("#", r"\#")):
        s = s.replace(a, b)
    return s


def neg(s):
    return s.replace("-", "$-$") if s.startswith("-") else s


def fn(x, d=3, plus=False):
    v = f"{float(x):.{d}f}"
    if v.startswith("-") and float(v) == 0:
        v = v[1:]
    if plus and not v.startswith("-"):
        v = "+" + v
    return neg(v)


def ci_str(lo, hi, d=3):
    a, b = fn(lo, d), fn(hi, d)
    if a.startswith("$") or b.startswith("$"):
        return f"{a} to {b}"
    return f"{a}--{b}"


def auto():
    _counter[0] += 1
    return f"a{_counter[0]}"


def _claim(claim, printed, path, selector, column, raw):
    return dict(claim=claim, printed_value=re.sub(r"\$-\$", "-", printed), source_path=rel(path), selector=selector, column=column, raw_value=repr(raw) if isinstance(raw, float) else str(raw))


_cache = {}


def table(path):
    path = Path(path)
    if path not in _cache:
        _cache[path] = pd.read_csv(path)
    return _cache[path]


def row(path, q):
    r = table(path).query(q, engine="python")
    assert len(r) == 1, (str(path), q, len(r))
    return r.iloc[0]


def N(claim, path, q, col, d=3, plus=False, token=None):
    """One number from a CSV row."""
    v = row(path, q)[col]
    token = token or auto()
    printed = fn(v, d, plus)
    TOK[token] = dict(display=printed, claims=[_claim(claim, printed, path, q, col, float(v))])
    return f"<<{token}>>"


def S(claim, path, q, col, token=None, fmt=tex):
    """One string from a CSV row."""
    v = row(path, q)[col]
    token = token or auto()
    printed = fmt(v)
    TOK[token] = dict(display=printed, claims=[_claim(claim, str(v), path, q, col, str(v))])
    return f"<<{token}>>"


def H(claim, path, q, cols=("HR", "lo", "hi"), d=3, token=None, style="f", plus=False):
    """Estimate and interval from a CSV row. style f: 0.670 (0.436--1.029); ci: the interval only; e: the estimate only."""
    r = row(path, q)
    token = token or auto()
    return _triple(token, claim, path, q, cols, float(r[cols[0]]), float(r[cols[1]]), float(r[cols[2]]), d, style, plus)


def _triple(token, claim, path, q, cols, e, lo, hi, d, style="f", plus=False):
    E, L, U = fn(e, d, plus), fn(lo, d), fn(hi, d)
    c1 = _claim(claim, E, path, q, cols[0], e)
    c2 = _claim(claim + ", lower limit", L, path, q, cols[1], lo)
    c3 = _claim(claim + ", upper limit", U, path, q, cols[2], hi)
    TOK[token] = dict(display=E, claims=[c1])
    TOK[token + ".lo"] = dict(display=L, claims=[c2])
    TOK[token + ".hi"] = dict(display=U, claims=[c3])
    TOK[token + ".ci"] = dict(display=ci_str(lo, hi, d), claims=[c2, c3])
    TOK[token + ".f"] = dict(display=f"{E} ({ci_str(lo, hi, d)})", claims=[c1, c2, c3])
    return "<<" + token + {"f": ".f", "ci": ".ci", "e": ""}[style] + ">>"


def jget(path, keys):
    d = json.loads(Path(path).read_text())
    for k in keys.split("/"):
        d = d[int(k)] if isinstance(d, list) else d[k]
    return d


def J(claim, path, keys, d=3, plus=False, token=None):
    v = jget(path, keys)
    token = token or auto()
    printed = fn(v, d, plus)
    TOK[token] = dict(display=printed, claims=[_claim(claim, printed, path, keys, "", float(v))])
    return f"<<{token}>>"


def JS(claim, path, keys, token=None, fmt=None):
    v = jget(path, keys)
    token = token or auto()
    printed = (fmt or (lambda x: r"\texttt{" + tex(x) + "}"))(v)
    TOK[token] = dict(display=printed, claims=[_claim(claim, str(v), path, keys, "", str(v))])
    return f"<<{token}>>"


def J3(claim, path, keys3, d=3, token=None, style="f"):
    vals = [float(jget(path, k)) for k in keys3]
    token = token or auto()
    return _triple(token, claim, path, " | ".join(keys3), ("", "", ""), *vals, d, style)


def T(claim, printed, path, needle, token=None):
    """A value read from a text file: the needle must occur in the file, and the printed value must occur in the needle."""
    text = Path(path).read_text(errors="ignore")
    assert needle in text, (str(path), needle)
    token = token or auto()
    TOK[token] = dict(display=printed, claims=[_claim(claim, re.sub(r"[{}\\$]", "", printed.replace("\\texttt", "").replace("\\allowbreak", "")), path, needle, "", needle)])
    return f"<<{token}>>"


def KV(claim, path, key, d=3, plus=False, token=None):
    """One value from a two-column key,value CSV without a header."""
    value = None
    for line in Path(path).read_text().splitlines():
        k, v = line.split(",", 1)
        if k == key:
            value = float(v)
    assert value is not None, (str(path), key)
    token = token or auto()
    printed = fn(value, d, plus)
    TOK[token] = dict(display=printed, claims=[_claim(claim, printed, path, "first field == " + key, "second field", value)])
    return f"<<{token}>>"


def MT(claim, path, token=None):
    t = dt.datetime.fromtimestamp(os.stat(path).st_mtime)
    token = token or auto()
    printed = t.strftime("%H:%M")
    TOK[token] = dict(display=printed, claims=[_claim(claim, printed, path, "file modification time, local", "", t.isoformat(timespec="seconds"))])
    return f"<<{token}>>"


def C(claim, value, printed, path, selector, column="", token=None):
    """A value computed from a saved column, with the computation named in the selector."""
    token = token or auto()
    TOK[token] = dict(display=printed, claims=[_claim(claim, printed, path, selector, column, value)])
    return f"<<{token}>>"


# Paths ------------------------------------------------------------------------------------------------------------------
S5 = ROOT / "results" / "remediation_2026-11-06" / "s5_population_controls"
P = dict(
    s5a=S5 / "s5a_reference" / "calibration_fao_myeloid.csv", s5al=S5 / "s5a_reference" / "rule_labels.csv", s5c=S5 / "s5b_cptac" / "cptac_results.csv", s5cl=S5 / "s5b_cptac" / "cptac_joint_labels.csv",
    s5cv=S5 / "s5b_cptac" / "counts_verified.json", s5n=S5 / "s5b_cptac" / "normals_check.json", s5t=S5 / "s5b_tcga" / "tcga_results.csv", s5j=S5 / "s5b_tcga" / "join_counts.json", s5fx=S5 / "s5b_tcga" / "status_by_flag.csv",
    s5m=S5 / "s5c_comparator" / "marginal_models.csv", s5jm=S5 / "s5c_comparator" / "joint_models.csv", s5p=S5 / "s5c_comparator" / "random_10_gene_percentiles.csv", s5r=S5 / "s5c_comparator" / "score_relations.csv",
    s5g=S5 / "s5c_comparator" / "genes_measured.csv", s5f=S5 / "s5c_comparator" / "comparator_gene_filter.csv", s5cs=S5 / "s5c_comparator" / "run_summary.json", s5e=S5 / "s5d_admixture" / "elements_by_set.csv",
    s5rr=S5 / "s5d_admixture" / "rule_element_rows.csv", s5bg=S5 / "s5d_admixture" / "background_not_rebuilt_for_comparison.csv", s5two=S5 / "s5d_admixture" / "elements_two_cohort.csv", s5spec=S5 / "SPEC_2026-11-06_S5.md",
    s5rec=ROOT / "data" / "external" / "tcga_ccrcc_list_2026-11-06" / "RECEIPT.csv",
    surv3=RES / "s2a_third_cohort" / "survival_estimates.csv", joint=RES / "s2a_third_cohort" / "joint_pt_distal.csv", dec3=RES / "s2a_third_cohort" / "decision.json",
    rand3=RES / "s2a_third_cohort" / "random_set_summary.json", idx3=RES / "s2a_third_cohort" / "nephron_index_conditional.csv", frozen=RES / "s2a_third_cohort" / "frozen_tcga_model_transport.csv",
    oob3=RES / "s2a_third_cohort" / "oob_delta_c_emtab.csv", axes3=RES / "s2a_third_cohort" / "pt_axes_emtab.csv", gm3=RES / "s2a_third_cohort" / "genes_measured.csv", rate3=RES / "s2a_third_cohort" / "flag_rate_matched.csv",
    desc3=RES / "s2a_third_cohort" / "descriptive.json", khalil=RES / "s2a_third_cohort" / "khalil_abstract_values.csv", cross3=RES / "s2a_third_cohort" / "clinical_crosscheck_summary.csv",
    pooled=RES / "s4_adjudication" / "pooled_recomputed.csv", meta=RES / "s4_adjudication" / "meta_recomputed.csv", loo=RES / "s4_adjudication" / "loo_recomputed.csv", labels=RES / "s2b_site_heterogeneity" / "labels.json",
    rele=RES / "s4_adjudication" / "labels_recomputed.json", sitecount=RES / "s2b_site_heterogeneity" / "site_counts.csv", sitefull=RES / "s2b_site_heterogeneity" / "site_hr_full_covariates.csv",
    defs=RES / "d14_pt_definitions" / "pt_definitions.csv", rand1=RES / "d14_pt_definitions" / "random_set_summary.json", sub=RES / "d14_pt_definitions" / "subscore_joint_model.csv",
    purity=RES / "d20_purity_models" / "pt_hr_by_purity_handling.csv", endp=RES / "s2e_extra" / "curated_endpoints.csv", four=RES / "s2e_extra" / "full_resolution_covariates.csv", osagree=RES / "s2e_extra" / "os_agreement_with_cdr.json",
    prot=RES / "s2e_extra" / "protein_axes.csv", mal=RES / "s2e_extra" / "malignant_cell_summary.json", malt=RES / "s2e_extra" / "malignant_cell_pt_fao.csv",
    flag=RES / "s2d_flag_swap" / "sensitivity_results.csv", driver=RES / "s2d_flag_swap" / "flag_driver_mutations.csv", swap=RES / "s2d_flag_swap" / "swap_and_flag_evidence.json",
    cptac=RES / "d07_cptac" / "cptac_survival_estimates.csv", flagsum=RES / "d02_verdict" / "phenotype_flag_summary.csv", phen=RES / "d07_cptac" / "phenotype_sensitivity.csv",
    p9=HYP / "p_post_hoc" / "p9_pt_hr_given_G.csv", p9a=HYP / "p_post_hoc" / "p9_pt_axes_given_G.csv", p1=HYP / "p_post_hoc" / "p1_global_factor.json", p1c=HYP / "p_post_hoc" / "p1_global_factor_correlates.csv",
    axes=RES / "s2c_module_axes" / "axes_intervals.csv", axl=RES / "s2c_module_axes" / "axes_labels.csv", rref=RES / "s2c_module_axes" / "random_reference.csv", calib=HYP / "a_axes" / "calibration_pt_with_scores.csv",
    gate=HYP / "a_axes" / "gate_scores.csv", d15=RES / "d15_module_axes" / "module_axes.csv", protS=HYP / "e_pseudohypoxia" / "protein_scores.csv", imm=HYP / "c_immune" / "immune_partial.csv", morph=HYP / "d_morphology" / "morphology_scores.csv",
    morphd=HYP / "d_morphology" / "morphology_decision.json", rpc=HYP / "d_morphology" / "morphology_coherent_reference.csv", surv=HYP / "g_survival" / "survival_scores.csv", noflagm=HYP / "f_flag_labels" / "morphology_noflag.csv", noflagi=HYP / "f_flag_labels" / "immune_partial_noflag.csv",
    verdict=HYP / "verdict.json", vq=RES / "s4_adjudication" / "verdict_qualified.json", p12=RES / "s4_adjudication" / "p12_rule_per_score.csv", p13=RES / "s4_adjudication" / "p13_buffa_without_aldoa.csv", p14=RES / "s4_adjudication" / "p14_interaction_spline_pt.csv",
    p11=RES / "s4_adjudication" / "p11_gate_calibration" / "p11_summary.json", p2=HYP / "p_post_hoc" / "p2_read.json", p2i=HYP / "p_post_hoc" / "p2_hallmark_images.csv", p3=HYP / "p_post_hoc" / "p3_p4_splits.csv", p7=HYP / "p_post_hoc" / "p7_published_scores.csv", p8=HYP / "p_post_hoc" / "p8_protein_detection.csv", p10=HYP / "p_post_hoc" / "p10_flag_excluded_given_G.csv",
    gen=HYP / "e_pseudohypoxia" / "genetic_terms.csv", necro=HYP / "e_pseudohypoxia" / "necrosis_conditional.csv", tile=HYP / "h_tile_clusters" / "tile_cluster_summary.json",
    dt=RES / "d02_verdict" / "decision_table_prespecified.csv", vj=RES / "d02_verdict" / "verdict.json", pa=RES / "d02_verdict" / "post_hoc_attribution.csv", det=RES / "d02_verdict" / "detectable_effect.csv", cond=RES / "d02a_nephron_index" / "d02a_conditional_results.csv", semi=RES / "d02a_nephron_index" / "d02a_semisynthetic_detectability.csv",
    gates=RES / "d02a_nephron_index" / "index_gates.csv", est=RES / "d02a_nephron_index" / "estimator_choice.json", frozeng=RES / "d02a_nephron_index" / "frozen_nephron_genes.json", nnls=RES / "d02e_nnls" / "nnls_gates.json", cox2=RES / "d02b_slide_records" / "cox_pt_given_composition.csv", cnt2=RES / "d02b_slide_records" / "counts.json",
    genes=RES / "d02c_scrna_pt" / "pt_gene_summary.csv", pts=RES / "d02c_scrna_pt" / "patient_pt_score.csv", sc2=RES / "d02c_scrna_pt" / "d02c_summary.csv", scb=RES / "d02_verdict" / "single_cell_vs_bulk_ratio.csv", gev=RES / "d02_verdict" / "pt_gene_evidence_table.csv",
    comp=RES / "d04_h2_nested" / "competing_explanations_recovery.csv", d04=RES / "d04_h2_nested" / "d04_summary.json", dcon=RES / "d04_h2_nested" / "delta_c_contrasts.csv", dsite=RES / "d04_h2_nested" / "delta_c_site_cluster.csv", duncond=RES / "d04_h2_nested" / "delta_c_unconditional.csv", h2s=RES / "d04_h2_nested" / "h2_sensitivities.csv", ncox=RES / "d04_h2_nested" / "nested_cox_models.csv",
    ridge=RES / "d09_d11_ridge" / "ridge_summary.json", null=RES / "d09_d11_ridge" / "empirical_null_summary.csv", milsum=RES / "d09_d11_mil_refits" / "mil_summary.json", repro=RES / "d09_d11_mil_refits" / "repro_check.json", loor=RES / "d09_d11_ridge" / "leave_one_site_out.csv", loom=RES / "d09_d11_mil_refits" / "leave_one_site_out_mil.csv",
    d12=RES / "d12_coupling" / "d12_summary.json", cp=RES / "d12_coupling" / "coupling_pairs.csv", heads=RES / "d12_coupling" / "mil_independent_heads.csv", reco=RES / "d12_coupling" / "ridge_independent_recovery.csv",
    tex=RES / "s2f_slide_texture" / "s2f_summary.json", texc=RES / "s2f_slide_texture" / "texture_correlations.csv", std=RES / "misc_verification" / "d25_label_standardization.json", tiles=RES / "misc_verification" / "d21_tile_sampling.json", sel=RES / "misc_verification" / "d26_selection.json", mult=RES / "misc_verification" / "d13_multiplicity_families.csv", tost=RES / "misc_verification" / "d29_margin_sensitivity.csv",
    but=RES / "d18_buttner" / "cox_models.csv", beq=RES / "d18_buttner" / "equivalence_contrasts.csv", bchk=RES / "d18_buttner" / "buttner_checks.csv",
    benchj=RES / "d08_network" / "d08_summary.json", cc=RES / "d08_network" / "contrast_counts.csv", ie=RES / "d08_network" / "immune_enrichment.csv", split=RES / "d08_network" / "split_half_stability.csv",
    d01=RES / "d01_scrna_reference" / "d01_estimator_comparison.csv", d01p=RES / "d01_scrna_reference" / "d01_planted_power_summary.csv", d01s=RES / "d01_scrna_reference" / "d01_panel_split.csv", d01n=RES / "d01_scrna_reference" / "d01_partition_count_null.csv",
    d19=RES / "d19_module_coordination" / "module_coordination_summary.csv", d19s=RES / "d19_module_coordination" / "saved_panel_reproduction.csv", d19f=RES / "d19_module_coordination" / "floor_note.txt",
    survrep=ART / "survival_report.txt", survfull=ART / "survival_full_report.md", bulkrep=ART / "bulk_module_report.md", timing=ART / "scrna_coordination_timing_report.md", patrep=ART / "scrna_patient_level_report.md", lr=ART / "ligand_receptor_pt_myeloid_report.md", drivers=ART / "driver_mutation_findings.txt", legdrv=ART / "legacy" / "mutation_rewiring_summary.csv", legcp=ART / "legacy" / "cptac_crossomic_validation.csv",
    rep03=RR / "03_statistical_defects.md", rep04=RR / "04_research_timeline.md", rep07=RR / "07_phikon_pretraining_assessment.md", rep10=RR / "10_completed_analyses.tex", rep13=RR / "13_reproducibility_manifest.tex", ledger=RR / "opus_f_ledger.md",
    claims=ROOT / "results" / "manuscript_2026-11-05" / "manuscript_claims.csv", spec=ROOT / "results" / "hne_pt_morphology" / "runs" / "xps_2026-11-04_v1" / "analysis_spec.json", labdef=ROOT / "results" / "hne_pt_morphology" / "label_definitions.json",
    inv=RES / "s4_manifest" / "input_inventory.csv", rec=RES / "s4_manifest" / "download_receipts.csv", env=RES / "s4_manifest" / "environment.json", cmp=RES / "independent_check" / "comparisons.csv", replay=RES / "s4_adjudication" / "c_immune_replay_summary.json",
    ttTCGA=RES / "d02a_nephron_index" / "tumor_table_TCGA.csv", ttCPTAC=RES / "d02a_nephron_index" / "tumor_table_CPTAC.csv", clin=ROOT / "ccrcc_data" / "cptac_ccrcc" / "clinical.csv", d14r=RES / "d14_pt_definitions" / "random_gene_set_hr_rho.csv",
    SD02=RES / "d02a_nephron_index" / "SPEC_2026-11-05_D02.md", AD02=RES / "d02a_nephron_index" / "AMENDMENT_2026-11-05_D02.md", S2A=RES / "s2a_third_cohort" / "SPEC_2026-11-05_S2A.md", S2B=RES / "s2b_site_heterogeneity" / "SPEC_2026-11-05_S2B.md", S2C=RES / "s2c_module_axes" / "SPEC_2026-11-05_S2C.md", S2D=RES / "s2d_flag_swap" / "SPEC_2026-11-05_S2D.md", S2E=RES / "s2e_extra" / "SPEC_2026-11-05_S2E.md", S2F=RES / "s2f_slide_texture" / "SPEC_2026-11-05_S2F.md", S3=HYP / "SPEC_2026-11-05_S3.md", S4=RES / "s4_adjudication" / "SPEC_2026-11-05_S4.md", D08=RES / "d08_network" / "SPEC_2026-11-05_D08.md", D12=RES / "d12_coupling" / "SPEC_2026-11-05_D12.md", D14=RES / "d14_pt_definitions" / "SPEC_2026-11-05_D14.md", D18=RES / "d18_buttner" / "SPEC_2026-11-05_D18.md", A3a=HYP / "AMENDMENT_2026-11-05_S3_post_hoc.md", A3b=HYP / "AMENDMENT_2_2026-11-05_S3_post_hoc.md", AS2B=RES / "s2b_site_heterogeneity" / "AMENDMENT_2026-11-05_S2B_post_hoc.md",
)


def longtable(label, caption, spec, head, body, size=r"\footnotesize", sep="3pt"):
    return ("\\begingroup" + size + "\\setlength{\\tabcolsep}{" + sep + "}\n\\begin{longtable}{" + spec + "}\n\\caption{" + caption + "}\\label{" + label + "}\\\\\n\\toprule\n" + head + " \\\\\n\\midrule\\endfirsthead\n"
            "\\multicolumn{" + str(head.count("&") + 1) + "}{l}{\\textit{(continued)}}\\\\\n\\toprule\n" + head + " \\\\\n\\midrule\\endhead\n\\bottomrule\n\\endlastfoot\n" + body + "\n\\end{longtable}\n\\endgroup\n")


def rows(items):
    return "\n".join(" & ".join(r) + r" \\" for r in items)


def band(text, ncol):
    return "\\multicolumn{" + str(ncol) + "}{>{\\raggedright\\arraybackslash}p{15.2cm}}{\\textbf{" + text + "}} \\\\*"


# ------------------------------------------------------------------------------------------------- Table S1
def inv(prefix):
    t = table(P["inv"])
    r = t[t.dataset.str.startswith(prefix)]
    assert len(r) == 1, prefix
    token = auto()
    v = r.iloc[0].digest
    TOK[token] = dict(display=r"\texttt{" + v[:12] + "}", claims=[_claim("SHA-256 digest, first 12 characters: " + prefix, v[:12], P["inv"], f'dataset startswith "{prefix}"', "digest", v)])
    return f"<<{token}>>"


def rec(fname):
    t = table(P["rec"])
    r = t[t.file == fname]
    assert len(r) == 1, fname
    token = auto()
    v = r.iloc[0].sha256
    TOK[token] = dict(display=r"\texttt{" + v[:12] + "}", claims=[_claim("SHA-256 of a retrieved file, first 12 characters: " + fname, v[:12], P["rec"], f'file=="{fname}"', "sha256", v)])
    return f"<<{token}>>"


def characteristics(label, path, name):
    t = pd.read_csv(path)
    s = t[t.os_time > 0]
    p = path
    known_g, known_s = int(t.grade_high.notna().sum()), int(t.stage_high.notna().sum())
    age = float(t.age.median())
    cell = (C(f"{name} tumors in the patient table", len(t), str(len(t)), p, "row count", "os_time") + " tumors; median age " + C(f"{name} median age", age, f"{age:.0f}", p, "median, all rows", "age") + " years; male " + C(f"{name} male", int(t.sex_male.sum()), str(int(t.sex_male.sum())), p, "sum, all rows", "sex_male")
            + "; high grade " + C(f"{name} high grade", int(t.grade_high.sum()), str(int(t.grade_high.sum())), p, "sum, all rows", "grade_high") + " of " + C(f"{name} grade known", known_g, str(known_g), p, "non-missing count", "grade_high")
            + "; high stage " + C(f"{name} high stage", int(t.stage_high.sum()), str(int(t.stage_high.sum())), p, "sum, all rows", "stage_high") + " of " + C(f"{name} stage known", known_s, str(known_s), p, "non-missing count", "stage_high")
            + "; deaths " + C(f"{name} deaths with a usable time", int(s.os_event.sum()), str(int(s.os_event.sum())), p, "os_time>0, sum", "os_event") + " among " + C(f"{name} usable survival times", len(s), str(len(s)), p, "os_time>0, count", "os_time"))
    return [label + " characteristics", "Descriptive summary of the saved patient table used in the survival models. High grade is G3 or G4; high stage is III or IV.", cell, "Project patient table built from the sources above."]


def ricketts_sha():
    v = table(P["s5rec"]).query('file=="ricketts_opendata_NIHMS958988-supplement-2.xlsx"').sha256.iloc[0]
    return C("SHA-256 of the Ricketts table", v, r"\texttt{" + r"\allowbreak ".join(v[i:i + 16] for i in range(0, len(v), 16)) + "}", P["s5rec"], 'file=="ricketts_opendata_NIHMS958988-supplement-2.xlsx"', "sha256")


def table_s1():
    items = [
        [r"TCGA-KIRC RNA, clinical matrix, somatic calls \autocite{tcga2013ccrcc,goldman2020xena}", "STAR TPM on the $\\log_2(\\mathrm{TPM}+1)$ scale. Molecular, admixture and survival analyses; one primary tumor per patient.",
         N("TCGA tumors", P["gates"], 'cohort=="TCGA"', "tumors", 0) + " tumors, " + N("TCGA adjacent normals", P["gates"], 'cohort=="TCGA"', "normals", 0) + " adjacent normals; survival populations as in the main paper",
         "UCSC Xena GDC hub. No release number was recorded when the tables were obtained, so the file hashes define the version. Digest " + inv("TCGA-KIRC STAR TPM")],
        [r"TCGA Clinical Data Resource \autocite{liu2018cdr}", "Curated OS, DSS and PFI. Check of the OS table used in all TCGA models and source of the DSS and PFI models.",
         J("Patients in both tables", P["osagree"], "both", 0) + " patients. OS events agreed in all (proportion " + J("OS event agreement", P["osagree"], "os_event_agree", 3) + "); OS times within 30 days in proportion " + J("OS time agreement within 30 days", P["osagree"], "os_time_within_30d", 3),
         "NCI GDC API, retrieved 5 November 2026. Digest " + rec("TCGA-CDR-SupplementalTableS1.xlsx")],
        [r"ABSOLUTE purity calls and Aran CPE \autocite{carter2012absolute,aran2015}", "Purity adjustment and sensitivity analyses in TCGA.", KV("Patients without ABSOLUTE among 529", RES / "d20_purity_models" / "absolute_missingness.csv", "n_missing_absolute", 0) + " of " + T("Patients with survival data", "529", P["survfull"], "patients: 529   events: 173") + " survival patients lack ABSOLUTE", "Public tables with provenance files. Digest " + inv("ABSOLUTE master calls")],
        ["GDC biospecimen slide records", "Percent normal, tumor nuclei, stroma and necrosis fields of the sections flanking RNA tissue. Exploratory.", J("Slide record rows", P["cnt2"], "slide_rows", 0) + " rows, " + J("Patients with slide records", P["cnt2"], "patients_with_slides", 0) + " patients", "NCI GDC biospecimen query with stored response."],
        [r"TCGA diagnostic slides and Phikon-v2 bags \autocite{filiot2024phikonv2}", "Up to 1,000 tiles, 1,024 dimensions. Image prediction.", "510 patients, 18 sites; 509 DX1 slides and one DX2 slide", "Embedding run of 4 November 2026, stored as an archive with a recorded hash. Encoder revision not recorded. Digest " + inv("510 Phikon-v2")],
        [r"CTM tissue texture model; GrandQC masks \autocite{brummer2023ctm,weng2024grandqc}", "Exploratory slide composition; 76-case tile-exclusion sensitivity.", "16 slides classified; 76 cases", "Published checkpoint, digest " + inv("Renal tissue ResNet-18") + "; Zenodo record 14041578, digest " + inv("GrandQC KIRC masks")],
        [r"CPTAC ccRCC RNA, protein, clinical \autocite{clark2019}", "RNA rescaled to a per-sample total of $10^6$ and logged; external molecular comparison; protein scores.", N("CPTAC tumors", P["gates"], 'cohort=="CPTAC"', "tumors", 0) + " tumors, " + N("CPTAC adjacent normals", P["gates"], 'cohort=="CPTAC"', "normals", 0) + " adjacent normals; 104 patients, 21 deaths in adjusted models", "Tables from Clark et al.; file hashes define the version. Digest " + inv("CPTAC-3 ccRCC")],
        [r"E-MTAB-1980 expression \autocite{sato2013}", "Agilent 4x44K v2, log quantile-normalized. Third RNA cohort, previously used for a related score \\autocite{khalil2026tms}.",
         "101 tumors; 99 complete cases, 23 deaths. Measured: PT " + N("PT genes measured", P["gm3"], 'set=="PT"', "measured", 0) + " of 10, distal " + N("Distal genes measured", P["gm3"], 'set=="distal"', "measured", 0) + " of " + N("Distal genes listed", P["gm3"], 'set=="distal"', "genes", 0) + ", FAO " + N("FAO genes measured", P["gm3"], 'set=="FAO"', "measured", 0) + " of 9, myeloid " + N("Myeloid genes measured", P["gm3"], 'set=="myeloid"', "measured", 0) + " of 13, nephron index " + N("Index genes measured", P["gm3"], 'set=="nephron index"', "measured", 0) + " of 16",
         "ArrayExpress/BioStudies, retrieved 5 November 2026. Digest " + rec("ccRCC_exp_log_quantile_normalized.txt") + "; array annotation A-MEXP-2183, digest " + rec("A-MEXP-2183_comments.txt")],
        [r"E-MTAB-1980 clinical data: cBioPortal \texttt{ccrcc\_utokyo\_2013}, checked against Sato 2013 \autocite{sato2013}", "The deposit holds sex but no age, grade, stage or outcome, so clinical data come from a curated copy, one step removed. Checked against Supplementary Table 1 of the paper.",
         C("cBioPortal samples checked", "106 unique sampleId values", "106", ROOT / "data/external/ccrcc_utokyo_2013_cbioportal_2026-11-05/clinical_sample.json", "count of unique sampleId") + " samples. Differences: sex " + N("Sex differences", P["cross3"], 'field=="sex"', "discrepancies", 0) + ", age " + N("Age differences", P["cross3"], 'field=="age"', "discrepancies", 0) + ", TNM " + N("TNM differences", P["cross3"], 'field=="tnm"', "discrepancies", 0) + ", outcome " + N("Outcome differences", P["cross3"], 'field=="outcome"', "discrepancies", 0) + ", follow-up " + N("Follow-up differences", P["cross3"], 'field=="months"', "discrepancies", 0) + ", cluster " + N("Cluster differences", P["cross3"], 'field=="cluster"', "discrepancies", 0) + ", grade " + N("Grade differences, letter case only", P["cross3"], 'field=="grade"', "discrepancies", 0) + " (letter case only)",
         "cBioPortal API, digests " + rec("clinical_patient.json") + " and " + rec("clinical_sample.json") + "; supplement, digest " + rec("sato2013_supplementary_table1.xlsx")],
        [r"GSE159115 single-cell RNA \autocite{zhang2021pnas}", "Non-PT nephron gene selection, malignant-cell expression, secondary co-expression analyses.", "7 ccRCC patients; 6 normal-kidney samples from 5 people, 3 donors with at least 100 PT-A cells; 2 people contribute to both groups", "NCBI GEO. Digest " + inv("GSE159115")],
        [r"Thorsson 2018 leukocyte fraction and CIBERSORT \autocite{thorsson2018immune,newman2015cibersort}", "TCGA-only immune outcomes in the hypoxia analysis. Bulk inferences, not measured cell populations.", "Up to 483 TCGA patients", "NCI GDC API, digests " + rec("TCGA_all_leuk_estimate.masked.20170107.tsv") + " and " + rec("TCGA.Kallisto.fullIDs.cibersort.relative.tsv")],
        [r"Taylor 2018 arm calls; Xena GISTIC \autocite{taylor2018aneuploidy,goldman2020xena}", "Exploratory 3p, 14q and focal copy-number terms.", "TCGA; " + N("Complete cases in the joint genetic model", P["gen"], 'cohort=="TCGA" and score=="hallmark_hypoxia" and set=="all tumors" and term=="VHL_mut"', "n", 0) + " complete cases in the joint genetic model", "Digests " + rec("PANCAN_ArmCallsAndAneuploidyScore_092817.txt") + " and " + rec("TCGA.KIRC.Gistic2_all_thresholded.by_genes.gz")],
        [r"cBioPortal \texttt{rcc\_cptac\_gdc}", "CPTAC mutation calls and discrete copy number. Exploratory.", "110 tumors", "cBioPortal API, digests " + rec("cptac_mutations.json") + " and " + rec("cptac_cna.json")],
        [r"Ricketts 2018 Table S1 \autocite{ricketts2018}", "Case-level pan-kidney re-review, field PanKidney Pathology. Post hoc sensitivity on the listed TCGA ccRCC tumors and cross-tabulation of flagged tumors. No expression or outcome entered the list.",
         J("Tumors in the table", P["s5j"], "table_rows", 0) + " tumors, " + J("ccRCC in the table", P["s5j"], "table_counts/ccRCC", 0) + " ccRCC. Of our 533: " + J("Listed ccRCC among our tumors", P["s5j"], "our_status_counts/ccRCC", 0) + " ccRCC, " + J("Listed ChRCC among our tumors", P["s5j"], "our_status_counts/ChRCC", 0) + " chromophobe, " + J("Absent among our tumors", P["s5j"], "our_status_counts/not in Table S1", 0) + " absent",
         r"PMC Open Data bucket, retrieved 6 November 2026, " + C("Bytes of the Ricketts table", "208953", "208,953", P["s5rec"], 'file=="ricketts_opendata_NIHMS958988-supplement-2.xlsx"', "bytes") + r" bytes: \url{https://pmc-oa-opendata.s3.amazonaws.com/PMC6075733.1/NIHMS958988-supplement-2.xlsx}. SHA-256 " + ricketts_sha() + r". Chen et al. tables were not retrieved."],
        characteristics("TCGA-KIRC", P["ttTCGA"], "TCGA"),
        characteristics("CPTAC", P["ttCPTAC"], "CPTAC"),
        characteristics("E-MTAB-1980", RES / "s2a_third_cohort" / "emtab1980_patient_table.csv", "E-MTAB-1980"),
        [r"Gene-set sources \autocite{liberzon2015hallmark,franzen2019panglaodb,buffa2010,winter2007,ragnum2015,mcdermott2018}", "Hallmark and PanglaoDB libraries through Enrichr; Buffa and Winter lists from public MSigDB gene-set card pages, read without login or file download; other lists from primary papers. See Supplementary Table S3.", "Not applicable", "Digests: Hallmark " + rec("MSigDB_Hallmark_2020.txt") + "; Buffa card " + rec("BUFFA_HYPOXIA_METAGENE.html") + "; Winter card " + rec("WINTER_HYPOXIA_UP.html")],
    ]
    return longtable("tab:S1", r"\textbf{Cohorts, data sources and receipts.} Digest: first 12 characters of the SHA-256 of the file, or of the sorted file hashes for a directory-level dataset. Retrieval dates are local. Each retrieved public table has a stored receipt with URL, byte count and HTTP status. Source: study manifest.", r">{\raggedright\arraybackslash}p{3.1cm}>{\raggedright\arraybackslash}p{4.1cm}>{\raggedright\arraybackslash}p{4.3cm}>{\raggedright\arraybackslash}p{4.1cm}", "Source & Content and use & Units & Receipt", rows(items))


# ------------------------------------------------------------------------------------------------- Table S2
def dt_cell(v):
    v = "" if pd.isna(v) else str(v)
    v = v.replace("R2", "$R^2$")
    v = re.sub(r"(?<![\w.])-(\d)", r"$-$\1", v)
    return v


def table_s2():
    t = table(P["dt"])
    groups = {"gate": "Validity gates", "for admixture": "Evidence for substantial admixture", "against admixture": "Evidence against substantial admixture", "mixture trigger": "Subset clause"}
    body, last = [], None
    for i, r in t.iterrows():
        if r.kind != last:
            body.append(band(groups[r.kind], 5))
            last = r.kind
        token = auto()
        TOK[token] = dict(display=dt_cell(r.rule), claims=[_claim("Decision rule text and thresholds", str(r.rule), P["dt"], f'rule=="{r.rule}"', "rule", str(r.rule))])
        cells = [f"<<{token}>>"]
        for col in ("tcga", "cptac"):
            token = auto()
            printed = dt_cell(r[col])
            TOK[token] = dict(display=printed, claims=[_claim(f"Decision table, {r.rule}, {col}", str(r[col]), P["dt"], f'rule=="{r.rule}"', col, str(r[col]))])
            cells.append(f"<<{token}>>")
        token = auto()
        TOK[token] = dict(display="Yes" if r.met else "No", claims=[_claim(f"Decision table, {r.rule}, criterion met", str(r.met), P["dt"], f'rule=="{r.rule}"', "met", str(r.met))])
        cells.append(f"<<{token}>>")
        token = auto()
        printed = dt_cell(r.note)
        TOK[token] = dict(display=printed, claims=[_claim(f"Decision table, {r.rule}, note", str(r.note), P["dt"], f'rule=="{r.rule}"', "note", str(r.note))] if printed else [])
        cells.append(f"<<{token}>>")
        body.append(" & ".join(cells) + r" \\")
    body.append(r"\midrule")
    body.append(r"\multicolumn{5}{p{15.2cm}}{\textbf{Verdict of record, pre-specified rule: }" + JS("Pre-specified label", P["vj"], "prespecified_label", fmt=lambda x: r"\textbf{" + x + "}") + r"} \\")
    body.append(r"\midrule")
    body.append(band("Post hoc, labelled separately: cortical anchor (adjacent normals with SLC12A3 at least 100 TPM and CA9 below 20 TPM)", 5))
    labels = [("median tumor, f_hat_prespec", r"Median attributable share, $\widehat f$ as specified"), ("p90 tumor, f_hat_prespec", r"90th percentile, $\widehat f$ as specified"), ("share above 0.5, f_hat_prespec", r"Share of tumors above 0.5, $\widehat f$ as specified"),
              ("median tumor, f_cons", r"Median attributable share, $f_{\mathrm{cons}}$"), ("p90 tumor, f_cons", r"90th percentile, $f_{\mathrm{cons}}$"), ("share above 0.5, f_cons", r"Share of tumors above 0.5, $f_{\mathrm{cons}}$")]
    for key, label in labels:
        body.append(" & ".join([label, N("Post hoc attribution, " + key + ", TCGA", P["pa"], f'quantity=="{key}"', "tcga"), N("Post hoc attribution, " + key + ", CPTAC", P["pa"], f'quantity=="{key}"', "cptac"), "", "Post hoc"]) + r" \\")
    body.append(r"\multicolumn{5}{p{15.2cm}}{\textbf{Post hoc reading: }" + JS("Amended label", P["vj"], "amended_label", fmt=lambda x: r"\emph{" + x + "}") + r". A3 holds under this anchor, and the share above 0.5 falls below 10 percent. This reading does not replace the verdict of record.} \\")
    body.append(band("Post hoc, descriptive: tumors above an attributable share of 0.5, read from the saved tumor table", 5))
    for label, col in (("Median-normal anchor", "attr_share_median"), ("Cortex-rich anchor", "attr_share_cortex_rich"), (r"Cortical anchor and $f_{\mathrm{cons}}$", "attr_share_cortical_f_cons")):
        body.append(" & ".join([label, subset_cell("TCGA", col), subset_cell("CPTAC", col), "", "Above 0.5; lowest PT tertile; flagged"]) + r" \\")
    body.append(r"\multicolumn{5}{p{15.2cm}}{Median ABSOLUTE purity of TCGA tumors above 0.5: <<rv_ab_m>> (median anchor), <<rv_ab_c>> (cortex-rich), against <<rv_ab_all>> in the cohort. These tabulations do not rerun the rule.} \\")
    body.append(band("Post hoc: rule elements with the tumor background term rebuilt in each set. Columns: TCGA without flagged tumors; CPTAC without flagged tumors, then CPTAC labeled clear-cell. The Met column here marks a change of status against all tumors. No label is derived, and the verdict of record stays mixture", 5))
    notes = {"E1": "CPTAC spline $R^2$ is numerically unstable because index outliers extrapolate out of bag; it carries little beyond the upper bound.", "A1": "As for E1.", "A3": "Changed in TCGA: missed on all tumors, met here. No CPTAC change.", "Subset": "Changed in TCGA: fired on all tumors, not here (<<s5_sub_n>> of <<s5_sub_d>> tumors). No CPTAC change."}
    labels5 = dict(E1="E1 spline $R^2$", E2="E2 attenuation, TCGA only", E3="E3 median attributable share", E4="E4 cosine; PC1 share", A1="A1 spline $R^2$ (upper bound)", A2="A2 attenuation, TCGA only", A3="A3 median, p90, cortex-rich anchor", A4="A4 SD ratio, HR", A5="A5 fold spread", Subset="Subset clause: share above 0.5")
    def elem(cohort, set_, el):
        q = f'cohort=="{cohort}" and set=="{set_}" and element=="{el}"'
        return S(f"Rule element {el}, {cohort}, {set_}", P["s5e"], q, "value", fmt=dt_cell)
    for el in ("E1", "E2", "E3", "E4", "A1", "A2", "A3", "A4", "A5", "Subset"):
        tc = elem("TCGA", "flagged excluded", el)
        cc = DASH if el in ("E2", "A2") else elem("CPTAC", "flagged excluded", el) + "; " + elem("CPTAC", "labeled clear-cell", el)
        changed = S(f"Rule element {el}, TCGA, status changed", P["s5e"], f'cohort=="TCGA" and set=="flagged excluded" and element=="{el}"', "met_changed", fmt=lambda x: "Yes" if str(x) == "True" else "No")
        body.append(" & ".join([labels5[el], tc, cc, changed, notes.get(el, "")]) + r" \\")
    body.append(r"\multicolumn{5}{p{15.2cm}}{Gates G1 to G3 passed in every set, and E1 to E4 were not met in any. Elements needing both cohorts: with flagged tumors excluded in both, A3 and the subset clause change; with all TCGA tumors and the <<rv_cc>> labeled CPTAC tumors, nothing changes. Not rebuilding the background term gives a TCGA p90 of <<s5_bg_p>> against <<s5_a3_p4>> rebuilt, with the same <<s5_sub_n>> tumors above one half. \textbf{The verdict of record depends on the 30 flagged TCGA tumors.} It stays \textbf{mixture}, and no label is derived from these rows.} \\")
    body.append(band("Post hoc, descriptive: malignant-cell expression against benign PT states, donor means with at least 20 cells", 5))
    body.append(r"\multicolumn{5}{p{15.2cm}}{Tumor to PT-A and tumor to PT-B: \textit{GATM} <<rv_r_gatm_a>>, <<rv_r_gatm_b>>; \textit{GLYAT} <<rv_r_glyat_a>>, <<rv_r_glyat_b>>; \textit{MIOX} <<rv_r_miox_a>>, <<rv_r_miox_b>>; \textit{PCK1} <<rv_r_pck1_a>>, <<rv_r_pck1_b>>; \textit{ALDOB} <<rv_r_aldob_a>>, <<rv_r_aldob_b>>; \textit{SLC34A1} <<rv_r_slc34a1_a>>, <<rv_r_slc34a1_b>>. \textit{VCAM1}, CP10K: PT-A <<rv_v_a>>, PT-B <<rv_v_b>>, tumor <<rv_v_t>>. PT-B has 3 donors. These do not address which reference is correct.} \\")
    return longtable("tab:S2", r"\textbf{Admixture decision table and verdict of record.} Rule text and values are those of the dated admixture specification, applied to TCGA ($n=533$) and CPTAC ($n=110$) tumors. Attenuation is the fractional change in the adjusted log-HR after adding the index; a negative value means the HR moved away from 1. The pre-specified verdict is \emph{mostly tumor-intrinsic} if at least A1, A3 and A4 hold and no E holds; \emph{mostly admixture} if at least E1 and E3 hold; \emph{mixture} if some of each hold or a sizable subset, read as at least 10 percent of tumors, has an attributable share above 50 percent; and \emph{not separable} if a gate fails or the anchors fall in opposite categories. Spline $R^2$ is out-of-bag; its upper bound comes from a patient bootstrap.", r">{\raggedright\arraybackslash}p{5.2cm}>{\raggedright\arraybackslash}p{2.35cm}>{\raggedright\arraybackslash}p{2.35cm}>{\raggedright\arraybackslash}p{0.8cm}>{\raggedright\arraybackslash}p{4.7cm}", "Rule & TCGA & CPTAC & Met & Note", "\n".join(body))


# ------------------------------------------------------------------------------------------------- Table S3
def gene_list(genes):
    return r"\textit{" + ", ".join(sorted(genes)) + "}"


def gate_used(score):
    t = table(P["gate"])
    bits = []
    for cohort in ("TCGA", "CPTAC", "E-MTAB-1980"):
        q = f'cohort=="{cohort}" and score=="{score}" and set=="all tumors"'
        bits.append(N(f"Genes used, {score}, {cohort}", P["gate"], q, "genes_used", 0))
    return "/".join(bits)


def axis_measured(axis):
    return N(f"Genes measured, {axis}, TCGA", P["axes"], f'cohort=="TCGA" and axis=="{axis}" and version=="U"', "genes_measured", 0) + "/" + N(f"Genes measured, {axis}, CPTAC", P["axes"], f'cohort=="CPTAC" and axis=="{axis}" and version=="U"', "genes_measured", 0)


def table_s3():
    gs = json.loads((HYP / "gene_sets.json").read_text())["sets"]
    frozen = json.loads(P["frozeng"].read_text())["genes"]
    seg = {"DCT_CNT": "DCT and CNT", "IC": "intercalated", "PC": "principal", "TAL": "TAL", "thin_limb": "thin limb"}
    nephron = "; ".join(seg[k] + ": " + gene_list(v) for k, v in frozen.items())
    pt = list(mod.PT_DIFFERENTIATION_NO_FBP1)
    B = []
    B.append(band("PT score, definitions and comparator", 4))
    B.append(" & ".join(["PT score", "10", gene_list(pt) + ". Curated from a GSE159115 comparison of normal PT and malignant cells; prioritized after TCGA results, so data-informed.", "All measured in all three cohorts"]) + r" \\")
    B.append(" & ".join(["PT with FBP1", "11", r"The 10 genes and \textit{FBP1}. Sensitivity.", "TCGA, CPTAC"]) + r" \\")
    B.append(" & ".join(["PC1 of the 10 genes", "10", "First principal component, sign set to agree with the score. Sensitivity.", "TCGA, CPTAC"]) + r" \\")
    B.append(" & ".join(["PanglaoDB proximal tubule", N("PanglaoDB PT genes", P["defs"], 'definition.str.contains("PanglaoDB PT")', "genes", 0), r"PanglaoDB\_Augmented\_2021 through Enrichr, excluding the 11 genes above \autocite{franzen2019panglaodb}.", "TCGA, CPTAC"]) + r" \\")
    B.append(" & ".join(["GSE159115 PT-A markers", N("PT-A marker genes", P["defs"], 'definition.str.contains("PT-A top 50")', "genes", 0), "Top 50 by ratio over all other normal cell types, excluding the 11 genes, selected without bulk data.", "TCGA, CPTAC"]) + r" \\")
    B.append(" & ".join(["Sub-scores", "4, 6, 8", r"Post hoc. High-ratio against PT-A: \textit{LRP2, CDHR5, SLC22A5, CUBN}; low-ratio against PT-A: \textit{GATM, GLYAT, MIOX, SLC34A1, ALDOB, PCK1}; the 8 genes without \textit{ALDOB} and \textit{SLC34A1}.", "TCGA, CPTAC"]) + r" \\")
    B.append(" & ".join(["Distal comparator", N("Distal genes", P["gm3"], 'set=="distal"', "genes", 0), r"PanglaoDB\_Augmented\_2021 Distal Tubule Cells, unfiltered. A comparator, not a PT definition; it holds PT-dominant genes and \textit{PCK1} (Section 4).", N("Distal genes measured, E-MTAB-1980", P["gm3"], 'set=="distal"', "measured", 0) + " measured in E-MTAB-1980"]) + r" \\")
    f5 = pd.read_csv(P["s5f"])
    kept = f5[f5.kept_filtered].gene.tolist()
    keptdc = f5[f5.kept_dct_cnt_only].gene.tolist()
    measured = lambda col: N(f"Filtered genes measured, TCGA, {col}", P["s5g"], 'cohort=="TCGA"', col, 0) + "/" + N(f"Filtered genes measured, CPTAC, {col}", P["s5g"], 'cohort=="CPTAC"', col, 0) + "/" + N(f"Filtered genes measured, E-MTAB-1980, {col}", P["s5g"], 'cohort=="E-MTAB-1980"', col, 0)
    B.append(" & ".join(["Distal comparator, filtered", C("Filtered comparator genes", str(len(kept)), str(len(kept)), P["s5f"], "count of kept_filtered", "kept_filtered"), C("Filtered comparator gene list", ";".join(sorted(kept)), gene_list(kept), P["s5f"], "kept_filtered", "gene") + r". Post hoc. Genes of the list whose highest cell type in normal GSE159115 donor means with at least 20 cells is DCT, CNT, TAL, a principal cell or an intercalated cell, not in the PT panel. No expression floor. A comparator, not a nephron-free score: part of it may be benign distal content.", measured("filtered_measured") + " in TCGA/CPTAC/E-MTAB-1980"]) + r" \\")
    B.append(" & ".join(["Distal comparator, DCT and CNT only", C("Filtered comparator genes, DCT and CNT only", str(len(keptdc)), str(len(keptdc)), P["s5f"], "count of kept_dct_cnt_only", "kept_dct_cnt_only"), r"Post hoc. The genes above whose highest cell type is DCT or CNT; the one declared sensitivity.", measured("strict_measured") + " in TCGA/CPTAC/E-MTAB-1980"]) + r" \\")
    B.append(band("Negative-control panel", 4))
    B.append(" & ".join(["Non-PT nephron index", "16", nephron + ". Selected from donor-level GSE159115 profiles only.", "All measured in all three cohorts"]) + r" \\")
    B.append(band("Molecular context, modules curated in this project unless a source is named", 4))
    fam = [("Fatty acid oxidation", mod.FATTY_ACID_OXIDATION, "fatty_acid_oxidation"), ("Myeloid inflammation (cell source unresolved)", mod.MYELOID_INFLAMMATION, "myeloid_inflammation"), ("Glycolysis", mod.GLYCOLYSIS, "glycolysis"), ("Angiogenesis", mod.ANGIOGENESIS, "angiogenesis"), ("HIF/glycolysis", mod.HYPOXIA_GLYCOLYSIS, "hypoxia_glycolysis"), ("mTOR stress", mod.MTOR_STRESS, "mtor_stress"), ("EMT", mod.EMT, "emt"), ("Immune", mod.IMMUNE, "immune"), ("Stromal", mod.STROMAL, "stromal"), ("Endothelial", mod.ENDOTHELIAL_ANGIO, "endothelial_angio"), ("T effector", mod.T_EFFECTOR, "t_effector"), ("mTORC1", mod.MTORC1, "mtorc1"), ("Nutrient stress", mod.NUTRIENT_STRESS_UPR, "nutrient_stress_upr"), ("OXPHOS and TCA", mod.OXPHOS_TCA, "oxphos_tca")]
    for name, genes, axis in fam:
        B.append(" & ".join([name, str(len(genes)), gene_list(genes), axis_measured(axis)]) + r" \\")
    pub = [("IMmotion T effector", mod.IMMOTION_TEFF, "immotion_teff", "McDermott 2018"), ("IMmotion myeloid", mod.IMMOTION_MYELOID, "immotion_myeloid", "McDermott 2018"), ("JAVELIN 26-gene", mod.JAVELIN26, "javelin26", "Motzer 2020")]
    cite = {"McDermott 2018": r"\autocite{mcdermott2018}", "Motzer 2020": r"\autocite{motzer2020javelin}"}
    for name, genes, axis, src in pub:
        B.append(" & ".join([name, str(len(genes)), gene_list(genes) + ". " + cite[src] + ".", axis_measured(axis)]) + r" \\")
    B.append(band("Hypoxia scores: primary, then secondary family. Genes in the PT set, FBP1 or the FAO set are removed; used counts are TCGA/CPTAC/E-MTAB-1980", 4))
    src = {"hallmark_hypoxia": (r"Hallmark Hypoxia", r"MSigDB Hallmark 2020 through the Enrichr library \autocite{liberzon2015hallmark}. Mixed cell types and tissues, not kidney-specific. Primary score, chosen in the dated rule after narrow HIF sets had been seen inside random sets. List not printed; see the named source."),
           "hif_target": (r"HIF targets", gene_list(gs["hif_target"]["genes"]) + r". Curated here, not from a named publication. Contains \textit{CA9}, \textit{VEGFA} and \textit{EGLN3}, which VHL loss raises without low oxygen."),
           "vegf_ligand_hypoxia": (r"VEGF ligand, hypoxia", gene_list(gs["vegf_ligand_hypoxia"]["genes"]) + ". Curated here."),
           "buffa_metagene": (r"Buffa metagene", gene_list(gs["buffa_metagene"]["genes"]) + r". MSigDB card plus Table 2 of the paper \autocite{buffa2010}: the card maps 51 source identifiers to 50 genes, and \textit{ALDOA} was restored by hand from Table 2. Derived in head and neck and breast cancer."),
           "winter_up": (r"Winter up", r"MSigDB card WINTER\_HYPOXIA\_UP, Table 2S of the paper \autocite{winter2007}: 126 source identifiers map to 95 genes. Derived in head and neck cancer. List not printed; see the named source."),
           "ragnum32": (r"Ragnum 32", gene_list(gs["ragnum32"]["genes"]) + r". Table 2 of the paper \autocite{ragnum2015}, derived against pimonidazole in prostate cancer. Blocks: 17 proliferation, 3 DNA repair, 12 hypoxia, so this is not a pure hypoxia set."),
           "immotion_angio": (r"IMmotion150 angiogenesis", gene_list(gs["immotion_angio"]["genes"]) + r". Methods of the paper \autocite{mcdermott2018}, metastatic RCC trial specimens.")}
    for key in ("hallmark_hypoxia", "hif_target", "vegf_ligand_hypoxia", "buffa_metagene", "winter_up", "ragnum32", "immotion_angio"):
        B.append(" & ".join([src[key][0], str(len(gs[key]["genes"])), src[key][1], gate_used(key)]) + r" \\")
    B.append(band("Descriptive, in no test family", 4))
    B.append(" & ".join([r"HIF-1 preferential", str(len(gs["hif1_pref"]["genes"])), gene_list(gs["hif1_pref"]["genes"]) + r". Names only what the retrieved text of \autocite{raval2005,gordan2008} names.", "Not an established split"]) + r" \\")
    B.append(" & ".join([r"HIF-2 preferential", str(len(gs["hif2_pref"]["genes"])), gene_list(gs["hif2_pref"]["genes"]) + r". The sources disagree on \textit{VEGFA}.", "Not an established split"]) + r" \\")
    B.append(" & ".join([r"Gordan H2 up and down", "2, 2", gene_list(gs["gordan_h2_up"]["genes"]) + "; " + gene_list(gs["gordan_h2_down"]["genes"]) + r". Primary ccRCC by QRT-PCR \autocite{gordan2008}.", "Descriptive"]) + r" \\")
    B.append(" & ".join([r"SPP1 text proxy", str(len(gs["spp1_tam_text_proxy"]["genes"])), gene_list(gs["spp1_tam_text_proxy"]["genes"]) + r". From the main text of \autocite{vuong2026}. Not the published signature; see Supplementary Table S13.", "Descriptive"]) + r" \\")
    return longtable("tab:S3", r"\textbf{Gene sets, exact counts and sources.} Listed: genes in the source list. A score is the mean of gene-wise z-scores of $\log_2(\mathrm{TPM}+1)$ across tumors of the cohort; hypoxia scores use genes with cohort mean at least 1 and nonzero SD, and E-MTAB-1980 uses all annotated genes with nonzero SD. Module rows give genes measured in TCGA/CPTAC.", r">{\raggedright\arraybackslash}p{2.6cm}>{\raggedright\arraybackslash}p{0.95cm}>{\raggedright\arraybackslash}p{9.4cm}>{\raggedright\arraybackslash}p{2.7cm}", "Set & Listed & Genes and source & Used or measured", "\n".join(B))


# ------------------------------------------------------------------------------------------------- Table S4
def hrn(claim, path, q, cols=("HR", "lo", "hi"), ncol="n", ecol="events", d=3):
    r = row(path, q)
    tok = H(claim, path, q, cols, d)
    if ncol:
        tok += "; " + N(claim + ", patients", path, q, ncol, 0) + "/" + N(claim + ", deaths", path, q, ecol, 0)
    return tok


DASH = "--"
NC = r"\textit{nc}"


def table_s4():
    b = []
    W = 5
    b.append(band("Primary models: age, sex, binary grade, binary stage; TCGA M3 adds ABSOLUTE purity", W))
    b.append(["PT score, adjusted", hrn("PT HR, TCGA M3", P["defs"], 'definition=="frozen 10 genes"', ("tcga_hr", "tcga_lo", "tcga_hi"), "tcga_n", "tcga_events"), hrn("PT HR, CPTAC", P["surv3"], 'cohort=="CPTAC" and score=="PT 10 genes" and method=="Cox unpenalized"'), hrn("PT HR, E-MTAB-1980", P["surv3"], 'cohort=="E-MTAB-1980" and score=="PT 10 genes" and method=="Cox unpenalized"'), "TCGA data-informed; E-MTAB-1980 pre-specified"])
    b.append(["Same form, no purity", hrn("PT HR, TCGA no purity", P["surv3"], 'cohort=="TCGA" and score=="PT 10 genes" and method=="Cox unpenalized"'), "as above", "as above", "Pre-specified"])
    b.append(["Firth, profile likelihood", DASH, H("PT HR, CPTAC Firth", P["cptac"], 'score=="PT no-FBP1, log2(TPM+1), TCGA definition" and method=="Firth penalized, profile likelihood"'), H("PT HR, E-MTAB-1980 Firth", P["surv3"], 'cohort=="E-MTAB-1980" and score=="PT 10 genes" and method=="Firth penalized, profile likelihood"'), "E-MTAB-1980 pre-specified; CPTAC sensitivity"])
    b.append(["Ridge penalizer 0.05", DASH, H("PT HR, CPTAC ridge 0.05", P["cptac"], 'score=="PT no-FBP1, log2(TPM+1), TCGA definition" and method=="Cox ridge penalizer 0.05"'), H("PT HR, E-MTAB-1980 ridge 0.05", P["surv3"], 'cohort=="E-MTAB-1980" and score=="PT 10 genes" and method=="Cox ridge penalizer 0.05"'), "E-MTAB-1980 pre-specified; penalty fixed"])
    b.append(["Ridge penalizer 0.2", DASH, H("PT HR, CPTAC ridge 0.2", P["cptac"], 'score=="PT no-FBP1, log2(TPM+1), TCGA definition" and method=="Cox ridge penalizer 0.2"'), H("PT HR, E-MTAB-1980 ridge 0.2", P["surv3"], 'cohort=="E-MTAB-1980" and score=="PT 10 genes" and method=="Cox ridge penalizer 0.2"'), "E-MTAB-1980 pre-specified; penalty fixed"])
    b.append(["Univariate", DASH, H("PT HR, CPTAC univariate", P["cptac"], 'score=="PT no-FBP1, log2(TPM+1), TCGA definition" and method=="Cox unpenalized, univariate"'), H("PT HR, E-MTAB-1980 univariate", P["surv3"], 'cohort=="E-MTAB-1980" and score=="PT 10 genes" and method=="Cox unpenalized, univariate"'), "E-MTAB-1980 pre-specified"])
    b.append(["Stage strata", H("PT HR, stage strata", P["purity"], 'model=="stage strata, ABSOLUTE linear"'), DASH, DASH, "Sensitivity after Schoenfeld check"])
    b.append(["Leave one event out, range", DASH, DASH, J("Leave-one-event-out minimum", P["dec3"], "loo_hr_min") + " to " + J("Leave-one-event-out maximum", P["dec3"], "loo_hr_max"), "Pre-specified"])
    b.append(band("PT definitions", W))
    for label, key, status in (("With FBP1, 11 genes", "full 11 genes", "Pre-specified"), ("PC1 of the 10 genes", "PC1 of the 10 genes", "Pre-specified"), ("PanglaoDB PT", "PanglaoDB PT (excl. repo genes)", "Pre-specified"), ("GSE159115 PT-A markers", "GSE159115 PT-A top 50 (excl. repo genes)", "Pre-specified"), ("High-ratio sub-score", "retained sub-score (post hoc)", "Post hoc"), ("Low-ratio sub-score", "lost sub-score (post hoc)", "Post hoc"), ("Without ALDOB and SLC34A1", "8 genes without ALDOB and SLC34A1 (post hoc)", "Post hoc")):
        b.append([label, H(f"PT definition {key}, TCGA", P["defs"], f'definition=="{key}"', ("tcga_hr", "tcga_lo", "tcga_hi")), H(f"PT definition {key}, CPTAC", P["defs"], f'definition=="{key}"', ("cptac_hr", "cptac_lo", "cptac_hi")), DASH, status])
    b.append(["Mean of probes", DASH, DASH, H("PT HR, E-MTAB-1980 mean of probes", P["surv3"], 'cohort=="E-MTAB-1980" and score=="PT 10 genes, mean of probes"'), "Pre-specified"])
    b.append(band("CPTAC expression scale", W))
    b.append(["Linear FPKM, earlier default", DASH, H("PT HR, CPTAC linear FPKM", P["cptac"], 'score=="PT no-FBP1, linear FPKM (repository)" and method=="Cox unpenalized"'), DASH, "Superseded: scale error"])
    b.append([r"$\log_2(\mathrm{FPKM}+1)$", DASH, H("PT HR, CPTAC log2 FPKM", P["cptac"], 'score=="PT no-FBP1, log2(FPKM+1)" and method=="Cox unpenalized"'), DASH, "Correction, sensitivity"])
    b.append(["Protein score", DASH, H("PT HR, CPTAC protein", P["cptac"], 'score=="PT no-FBP1, protein" and method=="Cox unpenalized"'), DASH, "Correction, sensitivity"])
    b.append(band("Purity handling, TCGA", W))
    for label, key in (("Infiltration score", "immune/stromal infiltration score"), ("No purity, same patients", "no purity, on ABSOLUTE complete cases"), ("ABSOLUTE spline", "ABSOLUTE spline"), ("ABSOLUTE tertile strata", "ABSOLUTE tertile strata"), ("Inverse-probability weights", "ABSOLUTE linear, inverse-probability weights for missing ABSOLUTE (robust SE)")):
        b.append([label, hrn("PT HR, " + key, P["purity"], f'model=="{key}"'), DASH, DASH, "Sensitivity"])
    b.append(band("Non-PT nephron index", W))
    q = lambda c, a: f'cohort=="{c}" and analysis=="{a}"'
    b.append(["Index added", H("PT HR + index, TCGA", P["cond"], q("TCGA", "HR PT adjusted + I_log"), ("estimate", "ci_lo", "ci_hi")), H("PT HR + index, CPTAC", P["cond"], q("CPTAC", "HR PT adjusted + I_log"), ("estimate", "ci_lo", "ci_hi")), H("PT HR + index, E-MTAB-1980", P["idx3"], "n==99", ("hr_adj", "hr_adj_lo", "hr_adj_hi")), "Pre-specified"])
    b.append(["Spline of the index", H("PT HR + spline index, TCGA", P["cond"], q("TCGA", "HR PT adjusted + spline I_log"), ("estimate", "ci_lo", "ci_hi")), H("PT HR + spline index, CPTAC", P["cond"], q("CPTAC", "HR PT adjusted + spline I_log"), ("estimate", "ci_lo", "ci_hi")), DASH, "Pre-specified"])
    b.append(["Lowest-index half", hrn("PT HR, lowest-index half, TCGA", P["cond"], q("TCGA", "HR PT adjusted, lowest-index half"), ("estimate", "ci_lo", "ci_hi")), hrn("PT HR, lowest-index half, CPTAC", P["cond"], q("CPTAC", "HR PT adjusted, lowest-index half"), ("estimate", "ci_lo", "ci_hi")), DASH, "Pre-specified"])
    b.append(band("Phenotype-flagged tumors excluded (Supplementary Table S8)", W))
    b.append(["Flagged excluded", hrn("PT HR without flagged, TCGA", P["flag"], 'result=="TCGA PT HR, M3 covariates" and set=="B flagged excluded"', ("estimate", "lo", "hi")), hrn("PT HR without flagged, CPTAC", P["flag"], 'result=="CPTAC PT HR, 4 covariates" and set=="B flagged excluded"', ("estimate", "lo", "hi")), hrn("PT HR without rate-matched flag, E-MTAB-1980", P["rate3"], 'subset.str.startswith("excluding")') + r"; rate-matched, 5 tumors in the lowest decile of both genes", "TCGA and CPTAC post hoc, not replacing the reference; E-MTAB-1980 cell pre-specified and descriptive, not the TPM flag"])
    b.append(["Gene z-scores from all tumors, final score standardized in the subset; the row above rebuilds gene z-scores in the subset", DASH, H("PT HR without flagged, restandardized, CPTAC", P["phen"], 'subset=="phenotype flag excluded" and score=="pt_log2_tpm"'), DASH, "Post hoc"])
    b.append(band("Global expression factor G", W))
    b.append(["G in the main model", hrn("PT HR given G, TCGA", P["p9"], 'cohort=="TCGA" and model=="with G"'), hrn("PT HR given G, CPTAC", P["p9"], 'cohort=="CPTAC" and model=="with G"'), NC, "Post hoc; classed robust by the rule"])
    b.append(["Renormalized G", hrn("PT HR given renormalized G, TCGA", P["p9"], 'cohort=="TCGA" and model=="with renormalized G"'), hrn("PT HR given renormalized G, CPTAC", P["p9"], 'cohort=="CPTAC" and model=="with renormalized G"'), NC, "Post hoc; TCGA classed sensitive, moving away from 1"])
    b.append(band("Source-labeled populations: TCGA tumors on the Ricketts ccRCC list; CPTAC tumors the source study labeled clear-cell", W))
    cq = lambda res, set_, std: f'result=="{res}" and set=="{set_}" and standardization=="{std}"'
    RB, AT, RS, RF = "gene z-scores rebuilt in the subset", "all-tumor gene z-scores", "R labeled clear-cell", "RF labeled clear-cell, flagged excluded"
    tq = lambda form, std: f'form=="{form}" and set=="Ricketts 2018 ccRCC list" and standardization=="{std}"'
    FP, FN = "adjusted, with purity (483-patient form)", "no purity (518-patient form)"
    est = ("estimate", "lo", "hi")
    b.append(["Adjusted, gene z-scores rebuilt in the subset", hrn("PT HR, Ricketts list, adjusted, rebuilt", P["s5t"], tq(FP, RB), est), hrn("PT HR, labeled clear-cell, rebuilt", P["s5c"], cq("PT HR, four covariates", RS, RB), est), DASH, "Post hoc; TCGA reads robust, CPTAC sensitive. Reported beside the all-patient row; neither replaces the other"])
    b.append(["Adjusted, all-tumor gene z-scores", hrn("PT HR, Ricketts list, adjusted, all-tumor", P["s5t"], tq(FP, AT), est), hrn("PT HR, labeled clear-cell, all-tumor", P["s5c"], cq("PT HR, four covariates", RS, AT), est), DASH, "Post hoc; as above"])
    b.append(["No purity, gene z-scores rebuilt in the subset", hrn("PT HR, Ricketts list, no purity, rebuilt", P["s5t"], tq(FN, RB), est), "as above", DASH, "Post hoc; TCGA reads robust"])
    b.append(["No purity, all-tumor gene z-scores", hrn("PT HR, Ricketts list, no purity, all-tumor", P["s5t"], tq(FN, AT), est), "as above", DASH, "Post hoc; TCGA reads robust"])
    b.append(["Firth, profile likelihood", DASH, H("PT HR, labeled clear-cell, Firth", P["s5c"], cq("PT HR, Firth", RS, RB), est), DASH, "Post hoc; sensitive"])
    b.append(["Protein score", DASH, H("Protein PT HR, labeled clear-cell", P["s5c"], cq("Protein PT HR, four covariates", RS, RB), est), DASH, "Post hoc; sensitive"])
    b.append(["Without the 2 flagged tumors labeled clear-cell", DASH, hrn("PT HR, labeled clear-cell, flagged excluded", P["s5c"], cq("PT HR, four covariates", RF, RB), est), DASH, "Post hoc; sensitive against all tumors, robust against the labeled set"])
    b.append(["Comparator, alone", DASH, H("Comparator HR, labeled clear-cell", P["s5c"], cq("Comparator HR, marginal", RS, RB), est), DASH, "Post hoc; sensitive; its interval includes 1"])
    b.append(["Joint model, PT term", DASH, H("Joint PT term, labeled clear-cell", P["s5c"], cq("Joint model, PT term", RS, RB), est), DASH, "Post hoc"])
    b.append(["Joint model, comparator term", DASH, H("Joint comparator term, labeled clear-cell", P["s5c"], cq("Joint model, comparator term", RS, RB), est), DASH, "Post hoc"])
    b.append(["Rule label", DASH, S("Joint label, labeled clear-cell", P["s5cl"], f'set=="{RS}" and standardization=="{RB}"', "specificity_label", fmt=lambda x: r"\emph{" + x + "}"), DASH, "Post hoc; same under both standardizations"])
    b.append(band("Grade and stage at four levels", W))
    b.append(["With purity where available", hrn("PT HR, four-level, TCGA", P["four"], 'cohort=="TCGA" and model.str.startswith("M3")', ("hr_categorical", "lo", "hi")), hrn("PT HR, four-level, CPTAC", P["four"], 'cohort=="CPTAC"', ("hr_categorical", "lo", "hi")), hrn("PT HR, four-level, E-MTAB-1980", P["four"], 'cohort=="E-MTAB-1980"', ("hr_categorical", "lo", "hi")), "Pre-specified; all classed robust"])
    b.append(["No purity", hrn("PT HR, four-level no purity, TCGA", P["four"], 'cohort=="TCGA" and model.str.startswith("no purity")', ("hr_categorical", "lo", "hi")), DASH, DASH, "Pre-specified; robust"])
    b.append(band("Curated endpoints, Clinical Data Resource", W))
    b.append(["OS", hrn("PT HR, OS CDR", P["endp"], 'endpoint=="OS CDR" and model=="M3 covariates"'), DASH, DASH, "Pre-specified; robust"])
    b.append(["DSS", hrn("PT HR, DSS", P["endp"], 'endpoint=="DSS CDR" and model=="M3 covariates"'), DASH, DASH, "Pre-specified; robust"])
    b.append(["PFI", hrn("PT HR, PFI", P["endp"], 'endpoint=="PFI CDR" and model=="M3 covariates"'), DASH, DASH, "Pre-specified; robust"])
    b.append(band("Distal comparator, per SD of the distal score", W))
    b.append(["Alone, M3 covariates", H("Distal HR, TCGA M3", P["defs"], 'definition=="PanglaoDB distal tubule (comparator)"', ("tcga_hr", "tcga_lo", "tcga_hi")), H("Distal HR, CPTAC", P["surv3"], 'cohort=="CPTAC" and score=="Distal comparator"'), H("Distal HR, E-MTAB-1980", P["surv3"], 'cohort=="E-MTAB-1980" and score=="Distal comparator" and method=="Cox unpenalized"'), "Pre-specified"])
    b.append(["Alone, no purity", H("Distal HR, TCGA no purity", P["surv3"], 'cohort=="TCGA" and score=="Distal comparator"'), "as above", "as above", "Pre-specified"])
    b.append(band("Joint models with PT and distal scores, same form, no purity", W))
    b.append(["PT term", H("Joint PT term, TCGA", P["joint"], 'cohort=="TCGA" and term=="pt"'), H("Joint PT term, CPTAC", P["joint"], 'cohort=="CPTAC" and term=="pt"'), H("Joint PT term, E-MTAB-1980", P["joint"], 'cohort=="E-MTAB-1980" and term=="pt"'), "Pre-specified"])
    b.append(["Distal term", H("Joint distal term, TCGA", P["joint"], 'cohort=="TCGA" and term=="distal"'), H("Joint distal term, CPTAC", P["joint"], 'cohort=="CPTAC" and term=="distal"'), H("Joint distal term, E-MTAB-1980", P["joint"], 'cohort=="E-MTAB-1980" and term=="distal"'), "Pre-specified"])
    f = lambda x: r"\emph{" + x + "}"
    b.append(["Rule label", JS("Joint label, TCGA", P["dec3"], "specificity_joint_labels/TCGA", fmt=f), JS("Joint label, CPTAC", P["dec3"], "specificity_joint_labels/CPTAC", fmt=f), JS("Joint label, E-MTAB-1980", P["dec3"], "specificity_joint_labels/E-MTAB-1980", fmt=f), "Pre-specified"])
    b.append(band("Comparator filtered to 64 genes, no purity, all patients; not run on the 103 CPTAC tumors labeled clear-cell", W))
    mm = lambda c, s_: f'cohort=="{c}" and score=="{s_}"'
    def mrow(label, s_, tag, status):
        return [label] + [H(f"{tag}, marginal, {c}", P["s5m"], mm(c, s_)) for c in ("TCGA", "CPTAC", "E-MTAB-1980")] + [status]
    b.append(mrow("Filtered, alone", "Distal comparator, filtered", "Filtered comparator", "Post hoc"))
    b.append(mrow("DCT and CNT only, alone", "Distal comparator, DCT and CNT only", "DCT and CNT comparator", "Post hoc; declared sensitivity"))
    b.append(mrow("Non-PT nephron index, alone", "Non-PT nephron index", "Non-PT index", "Post hoc; same form"))
    jq = lambda c, k: f'cohort=="{c}" and comparator=="{k}"'
    def jrow(label, k, cols, tag):
        return [label] + [H(f"{tag}, {c}", P["s5jm"], jq(c, k), cols) for c in ("TCGA", "CPTAC", "E-MTAB-1980")] + ["Post hoc"]
    b.append(jrow("Joint, filtered: PT term", "filtered", ("pt_hr", "pt_lo", "pt_hi"), "Joint with filtered comparator, PT term"))
    b.append(jrow("Joint, filtered: comparator term", "filtered", ("comparator_hr", "comparator_lo", "comparator_hi"), "Joint with filtered comparator, comparator term"))
    b.append(["Rule label, filtered"] + [S(f"Joint label, filtered, {c}", P["s5jm"], jq(c, "filtered"), "specificity_label", fmt=lambda x: r"\emph{" + x + "}") for c in ("TCGA", "CPTAC", "E-MTAB-1980")] + ["Unchanged, as stated before the run"])
    b.append(["Rule label, DCT and CNT only"] + [S(f"Joint label, DCT and CNT only, {c}", P["s5jm"], jq(c, "filtered, DCT and CNT only"), "specificity_label", fmt=lambda x: r"\emph{" + x + "}") for c in ("TCGA", "CPTAC", "E-MTAB-1980")] + ["Unchanged"])
    b.append(["Filtered score with PT, Pearson r"] + [H(f"Filtered score with PT, {c}", P["s5r"], f'cohort=="{c}"', ("r_pt_filtered", "r_lo", "r_hi")) for c in ("TCGA", "CPTAC", "E-MTAB-1980")] + ["Post hoc; all tumors of each cohort"])
    b.append(["Filtered score with non-PT index, Spearman"] + [N(f"Filtered score with index, {c}", P["s5r"], f'cohort=="{c}"', "rho_filtered_index") for c in ("TCGA", "CPTAC", "E-MTAB-1980")] + ["Post hoc; part may be benign distal content"])
    b.append(band("Random 10-gene scores, 2,000 sets per cohort", W))
    b.append(["PT percentile", T("PT below all random HRs in TCGA", "below all sets", P["rand1"], '"pt_hr_percentile": 0.0'), N("PT percentile, CPTAC", P["s5p"], 'cohort=="CPTAC" and score=="PT 10 genes"', "percentile", 2), J("PT percentile, E-MTAB-1980", P["rand3"], "pt_percentile", 2), "TCGA and CPTAC post hoc; E-MTAB-1980 pre-specified"])
    b.append(["Distal percentile", C("Comparator below all random HRs in TCGA", 0, "below all sets", P["d14r"], "count of hr below 0.694719 among 2000 sets", "hr"), N("Distal percentile, CPTAC", P["s5p"], 'cohort=="CPTAC" and score=="Distal comparator, unfiltered"', "percentile", 2), J("Distal percentile, E-MTAB-1980", P["rand3"], "comparator_percentile", 2), "CPTAC post hoc; others as above"])
    b.append(["Random median; central 95 percent", J("Random HR median, TCGA", P["rand1"], "random_hr_median") + "; " + J("Random HR 2.5th percentile, TCGA", P["rand1"], "random_hr_q025") + "--" + J("Random HR 97.5th percentile, TCGA", P["rand1"], "random_hr_q975"), N("Random HR median, CPTAC", P["s5p"], 'cohort=="CPTAC" and score=="PT 10 genes"', "random_median") + "; " + N("Random HR 2.5th percentile, CPTAC", P["s5p"], 'cohort=="CPTAC" and score=="PT 10 genes"', "random_q025") + "--" + N("Random HR 97.5th percentile, CPTAC", P["s5p"], 'cohort=="CPTAC" and score=="PT 10 genes"', "random_q975"), J("Random HR median, E-MTAB-1980", P["rand3"], "median_hr") + "; " + J("Random HR 2.5th percentile, E-MTAB-1980", P["rand3"], "q025") + "--" + J("Random HR 97.5th percentile, E-MTAB-1980", P["rand3"], "q975"), "As above"])
    pm = lambda c, s_: f'cohort=="{c}" and score=="{s_}"'
    b.append(["No-purity form: PT; distal; filtered distal percentile", N("PT percentile, TCGA, no purity", P["s5p"], pm("TCGA", "PT 10 genes"), "percentile", 2) + "; " + N("Distal percentile, TCGA, no purity", P["s5p"], pm("TCGA", "Distal comparator, unfiltered"), "percentile", 2) + "; " + N("Filtered percentile, TCGA, no purity", P["s5p"], pm("TCGA", "Distal comparator, filtered"), "percentile", 2), N("PT percentile, CPTAC, no purity", P["s5p"], pm("CPTAC", "PT 10 genes"), "percentile", 2) + "; " + N("Distal percentile, CPTAC, no purity", P["s5p"], pm("CPTAC", "Distal comparator, unfiltered"), "percentile", 2) + "; " + N("Filtered percentile, CPTAC, no purity", P["s5p"], pm("CPTAC", "Distal comparator, filtered"), "percentile", 2), N("PT percentile, E-MTAB-1980, no purity", P["s5p"], pm("E-MTAB-1980", "PT 10 genes"), "percentile", 2) + "; " + N("Distal percentile, E-MTAB-1980, no purity", P["s5p"], pm("E-MTAB-1980", "Distal comparator, unfiltered"), "percentile", 2) + "; " + N("Filtered percentile, E-MTAB-1980, no purity", P["s5p"], pm("E-MTAB-1980", "Distal comparator, filtered"), "percentile", 2), "Post hoc; 10-gene sets, not size matched to the filtered list"])
    b.append(band("TCGA model carried unchanged to the other cohorts, and discrimination", W))
    b.append(["Calibration slope", DASH, H("Calibration slope, CPTAC", P["frozen"], 'cohort=="CPTAC"', ("calibration_slope", "slope_lo", "slope_hi")), H("Calibration slope, E-MTAB-1980", P["frozen"], 'cohort=="E-MTAB-1980"', ("calibration_slope", "slope_lo", "slope_hi")), "Pre-specified"])
    b.append([r"$\DC$ of PT, frozen coefficients", DASH, H("Frozen delta C, CPTAC", P["frozen"], 'cohort=="CPTAC"', ("delta_c", "delta_lo", "delta_hi")), H("Frozen delta C, E-MTAB-1980", P["frozen"], 'cohort=="E-MTAB-1980"', ("delta_c", "delta_lo", "delta_hi")), "Pre-specified"])
    b.append([r"Out-of-bag $\DC$ refit in cohort", DASH, DASH, H("Out-of-bag delta C, E-MTAB-1980", P["oob3"], "n==99", ("delta_c", "lo", "hi")), "Pre-specified; few events"])
    b.append(band("Normal-kidney similarity proxy (B\\\"uttner-inspired, not a verified implementation of the S3 score)", W))
    b.append(["Proxy alone", H("Proxy HR alone", P["but"], 'model=="Buttner only" and term=="buttner"'), DASH, DASH, "Pre-specified margin"])
    b.append(["Joint model: PT; proxy", H("Joint PT with proxy", P["but"], 'model=="Both" and term=="pt"') + "; " + H("Joint proxy with PT", P["but"], 'model=="Both" and term=="buttner"'), DASH, DASH, "Pre-specified margin"])
    body = "\n".join(x if isinstance(x, str) else " & ".join(x) + r" \\" for x in b)
    return longtable("tab:S4", r"\textbf{Survival robustness by cohort.} Hazard ratios are per SD of the score with Wald 95\% CIs unless stated; Firth rows use profile-likelihood intervals. Cells give HR (interval); patients/deaths where the population differs from the primary row (TCGA 483/164, CPTAC 104/21, E-MTAB-1980 99/23). Pre-specified means written in a dated specification before that outcome was read; these rows remain retrospective. En dash: not applicable; \textit{nc}: not computed. Neither external PT estimate on all patients has an interval excluding 1; other rows do, and they do not replace it. CPTAC rows include the 7 tumors the source study annotated as non-ccRCC unless the row is in the source-labeled block.", r">{\raggedright\arraybackslash}p{3.1cm}>{\raggedright\arraybackslash}p{3.2cm}>{\raggedright\arraybackslash}p{3.2cm}>{\raggedright\arraybackslash}p{3.2cm}>{\raggedright\arraybackslash}p{2.5cm}", "Analysis & TCGA-KIRC & CPTAC & E-MTAB-1980 & Status", body)


# ------------------------------------------------------------------------------------------------- Table S5
def table_s5():
    labels = [("clinical (age, sex, grade4, stage4)", "Clinical variables (age, sex, four-level grade and stage)"), ("ABSOLUTE spline", "ABSOLUTE purity, spline"), ("ABSOLUTE linear", "ABSOLUTE purity, linear"), ("pathologist composition (TOP+BOTTOM)", "Pathologist composition records, sections flanking RNA tissue"), ("nephron index (RNA)", "Non-PT nephron index"), ("site (held-out sites)", "Tissue source site"), ("clinical+ABSOLUTE+composition+index", "Combined clinical, purity, composition and index"), ("image ridge", "Mean-pooled ridge image score"), ("image ridge + clinical (nested stack)", "Ridge plus clinical, nested stack"), ("image ridge + all baselines (nested stack)", "Ridge plus all baselines, nested stack")]
    b = [" & ".join([r"\textbf{MIL image score}", H("MIL recovery, 464 patients", P["comp"], 'predictor=="image MIL (saved OOF)"', ("spearman", "ci_lo", "ci_hi")), N("MIL R2", P["comp"], 'predictor=="image MIL (saved OOF)"', "r2"), "Reference"]) + r" \\"]
    for key, label in labels:
        q = f'predictor=="{key}"'
        b.append(" & ".join([label, H("Recovery, " + key, P["comp"], q, ("spearman", "ci_lo", "ci_hi")), N("R2, " + key, P["comp"], q, "r2"), H("MIL minus predictor, " + key, P["comp"], q, ("delta_rho_image_mil_minus", "delta_lo", "delta_hi"))]) + r" \\")
    b.append(r"\midrule")
    b.append(" & ".join(["Stack gain: ridge plus all baselines over combined baselines", J3("Nested stack gain over combined baselines", P["d04"], ("stack_gain/delta", "stack_gain/lo", "stack_gain/hi")), DASH, DASH]) + r" \\")
    b.append(" & ".join(["Residual rank correlation of image score with RNA PT after removing all baselines", J3("Partial Spearman after all baselines", P["d04"], ("partial_spearman_after_all_baselines/value", "partial_spearman_after_all_baselines/ci_lo", "partial_spearman_after_all_baselines/ci_hi")), DASH, DASH]) + r" \\")
    return longtable("tab:S5", r"\textbf{Identical-case comparison of MIL and baselines, 464 patients.} All predictors use the same TCGA patients and the same whole-site folds. The target is RNA PT. Intervals are paired site-cluster bootstrap percentile intervals (2,000 resamples of sites); they condition on saved out-of-fold predictions and do not include retraining. Post hoc relative to the image-run specification. The composition records do not measure the diagnostic block used by the image model.", r">{\raggedright\arraybackslash}p{6.4cm}>{\raggedright\arraybackslash}p{3.3cm}>{\raggedright\arraybackslash}p{1.2cm}>{\raggedright\arraybackslash}p{4.2cm}", r"Predictor & Spearman with RNA PT (95\% interval) & $R^2$ & MIL minus predictor (95\% interval)", "\n".join(b), size=r"\small", sep="4pt")


# ------------------------------------------------------------------------------------------------- Table S6
def table_s6():
    def ax(c, a, v, cols=("r", "lo", "hi")):
        return H(f"PT with {a}, {c}, version {v}", P["axes"], f'cohort=="{c}" and axis=="{a}" and version=="{v}"', cols)

    def sim(c, a):
        return H(f"PT with {a}, {c}, simultaneous interval", P["axes"], f'cohort=="{c}" and axis=="{a}" and version=="U"', ("r", "sim_lo", "sim_hi"), style="ci")

    def cal(c, s):
        return H(f"PT with {s}, {c}", P["calib"], f'cohort=="{c}" and score=="{s}"', ("r", "lo", "hi"))

    def state(col, a):
        return S(f"Rule state, {a}, {col}", P["axl"], f'axis=="{a}"', col, fmt=lambda x: r"\emph{" + tex(x) + "}")

    def rr(c, a):
        q = f'cohort=="{c}" and axis=="{a}"'
        return N(f"Percentile in size-matched random sets, {a}, {c}", P["rref"], q, "percentile", 2) + " (" + N(f"Median random r, {a}, {c}", P["rref"], q, "random_median") + ")"

    def re_(c, s):
        q = f'cohort=="{c}" and score=="{s}"'
        return N(f"Percentile in R-E sets, {s}, {c}", P["calib"], q, "percentile_RE", 2) + " (" + N(f"R-E median r, {s}, {c}", P["calib"], q, "RE_median") + ")"

    def res(c, s):
        return N(f"Percentile in R-ES sets, {s}, {c}", P["calib"], f'cohort=="{c}" and score=="{s}"', "percentile_RES", 2)

    def pg(c, s):
        return N(f"Partial r given G, {s}, {c}", P["calib"], f'cohort=="{c}" and score=="{s}"', "partial_r_given_G")

    def p9(c, a):
        return H(f"PT with {a} given G, {c}", P["p9a"], f'cohort=="{c}" and axis=="{a}" and statistic=="partial given G"', ("r", "lo", "hi"))

    def fl(c, r):
        return H(f"{r} without flagged tumors", P["flag"], f'result=="{r}" and set=="B flagged excluded"', ("estimate", "lo", "hi"))

    def gfl(c, s):
        return N(f"PT with {s} without flagged tumors, {c}", P["gate"], f'cohort=="{c}" and score=="{s}" and set=="flagged excluded"', "r_pt")

    def amp(a):
        q = f'axis=="{a}"'
        return N(f"PT with {a}, amplitude covariate leaving the axis out, 11-gene PT, 518 tumors", P["d15"], q, "r_adj_amplitude_leave_out")

    def re5(c, s):
        q = f'cohort=="{c}" and score=="{s}"'
        return N(f"Percentile in R-E sets, {s}, {c}", P["s5a"], q, "percentile_RE", 2) + " (" + N(f"R-E median r, {s}, {c}", P["s5a"], q, "RE_median") + ")"

    def res5(c, s):
        return N(f"Percentile in R-ES sets, {s}, {c}", P["s5a"], f'cohort=="{c}" and score=="{s}"', "percentile_RES", 2)

    def pg5(c, s):
        return N(f"Percentile of partial r given G, R-E sets, {s}, {c}", P["s5a"], f'cohort=="{c}" and score=="{s}"', "percentile_partial_G", 2)

    def lab5(s):
        return S(f"Random-set rule label, {s}", P["s5al"], f'score=="{s}"', "s5a_rule_label", fmt=lambda x: r"\emph{" + x + "}")

    RB5 = "gene z-scores rebuilt in the subset"

    def cc5(result):
        q = f'result=="{result}" and set=="R labeled clear-cell" and standardization=="{RB5}"'
        return H(f"{result}, labeled clear-cell", P["s5c"], q, ("estimate", "lo", "hi"))

    B = []
    B.append(band("Fatty acid oxidation (9 genes)", 4))
    B += [["Unadjusted r", ax("TCGA", "fatty_acid_oxidation", "U"), ax("CPTAC", "fatty_acid_oxidation", "U"), H("PT with FAO, E-MTAB-1980", P["axes3"], 'axis=="FAO"', ("r", "lo", "hi"))],
          ["Simultaneous interval", sim("TCGA", "fatty_acid_oxidation"), sim("CPTAC", "fatty_acid_oxidation"), DASH],
          ["Rule state", state("tcga_state", "fatty_acid_oxidation"), state("cptac_state", "fatty_acid_oxidation"), DASH],
          ["Fully adjusted partial r", ax("TCGA", "fatty_acid_oxidation", "F"), ax("CPTAC", "fatty_acid_oxidation", "F"), DASH],
          ["Percentile, R-E sets (median r)", re5("TCGA", "fatty_acid_oxidation"), re5("CPTAC", "fatty_acid_oxidation"), re5("E-MTAB-1980", "fatty_acid_oxidation")],
          ["Percentile, R-ES sets", res5("TCGA", "fatty_acid_oxidation"), res5("CPTAC", "fatty_acid_oxidation"), res5("E-MTAB-1980", "fatty_acid_oxidation")],
          ["Percentile given G, R-E sets", pg5("TCGA", "fatty_acid_oxidation"), pg5("CPTAC", "fatty_acid_oxidation"), pg5("E-MTAB-1980", "fatty_acid_oxidation")],
          ["Random-set rule, TCGA and CPTAC together, post hoc", lab5("fatty_acid_oxidation"), "as TCGA", "Descriptive, own pool"],
          ["Percentile, size-matched random sets (median r)", rr("TCGA", "fatty_acid_oxidation"), rr("CPTAC", "fatty_acid_oxidation"), NC],
          ["Labeled clear-cell tumors, post hoc", DASH, cc5("PT with FAO, Pearson"), DASH],
          ["Protein r, 9 of 9 proteins", DASH, H("Protein PT with FAO", P["prot"], 'axis=="FAO" and version=="unadjusted"', ("r", "lo", "hi")), DASH],
          ["Without flagged tumors", fl("TCGA", "TCGA PT with FAO, Pearson"), fl("CPTAC", "CPTAC PT with FAO, Pearson"), NC],
          ["Partial r given G", p9("TCGA", "FAO"), p9("CPTAC", "FAO"), NC]]
    B.append(band("Myeloid inflammation (13 genes; " + N("Myeloid genes measured, E-MTAB-1980", P["gm3"], 'set=="myeloid"', "measured", 0) + " measured in E-MTAB-1980)", 4))
    B += [["Unadjusted r", ax("TCGA", "myeloid_inflammation", "U"), ax("CPTAC", "myeloid_inflammation", "U"), H("PT with myeloid, E-MTAB-1980", P["axes3"], 'axis=="myeloid inflammation"', ("r", "lo", "hi"))],
          ["Simultaneous interval", sim("TCGA", "myeloid_inflammation"), sim("CPTAC", "myeloid_inflammation"), DASH],
          ["Rule state", state("tcga_state", "myeloid_inflammation"), state("cptac_state", "myeloid_inflammation"), DASH],
          ["Fully adjusted partial r", ax("TCGA", "myeloid_inflammation", "F"), ax("CPTAC", "myeloid_inflammation", "F"), DASH],
          ["Percentile, R-E sets (median r)", re5("TCGA", "myeloid_inflammation"), re5("CPTAC", "myeloid_inflammation"), re5("E-MTAB-1980", "myeloid_inflammation")],
          ["Percentile, R-ES sets", res5("TCGA", "myeloid_inflammation"), res5("CPTAC", "myeloid_inflammation"), res5("E-MTAB-1980", "myeloid_inflammation")],
          ["Percentile given G, R-E sets", pg5("TCGA", "myeloid_inflammation"), pg5("CPTAC", "myeloid_inflammation"), pg5("E-MTAB-1980", "myeloid_inflammation")],
          ["Random-set rule, TCGA and CPTAC together, post hoc; inside the range given G", lab5("myeloid_inflammation"), "as TCGA", "Descriptive, own pool"],
          ["Percentile, size-matched random sets (median r)", rr("TCGA", "myeloid_inflammation"), rr("CPTAC", "myeloid_inflammation"), NC],
          ["Labeled clear-cell tumors, post hoc", DASH, cc5("PT with myeloid inflammation, Pearson"), DASH],
          ["Protein r, 5 of 13 proteins", DASH, H("Protein PT with myeloid", P["prot"], 'axis=="myeloid inflammation" and version=="unadjusted"', ("r", "lo", "hi")), DASH],
          ["Without flagged tumors", fl("TCGA", "TCGA PT with myeloid inflammation, Pearson"), fl("CPTAC", "CPTAC PT with myeloid inflammation, Pearson"), NC],
          ["Partial r given G", p9("TCGA", "myeloid inflammation"), p9("CPTAC", "myeloid inflammation"), NC]]
    B.append(band("HIF targets (11 genes)", 4))
    B += [["Unadjusted r", cal("TCGA", "hif_target"), cal("CPTAC", "hif_target"), cal("E-MTAB-1980", "hif_target")],
          ["Simultaneous interval", sim("TCGA", "hif_target"), sim("CPTAC", "hif_target"), DASH],
          ["Rule state", state("tcga_state", "hif_target"), state("cptac_state", "hif_target"), DASH],
          ["Fully adjusted partial r", ax("TCGA", "hif_target", "F"), ax("CPTAC", "hif_target", "F"), DASH],
          ["Percentile, R-E sets (median r)", re_("TCGA", "hif_target"), re_("CPTAC", "hif_target"), re_("E-MTAB-1980", "hif_target")],
          ["Percentile, R-ES sets", res("TCGA", "hif_target"), res("CPTAC", "hif_target"), res("E-MTAB-1980", "hif_target")],
          ["Protein r, 9 of 11 proteins", DASH, H("Protein PT with HIF targets", P["protS"], 'score=="hif_target"', ("r_pt_protein", "lo_pt", "hi_pt")), DASH],
          ["Without flagged tumors", gfl("TCGA", "hif_target"), gfl("CPTAC", "hif_target"), NC],
          ["Labeled clear-cell tumors, post hoc", DASH, cc5("PT with HIF targets, Pearson"), DASH],
          ["Partial r given G", pg("TCGA", "hif_target"), pg("CPTAC", "hif_target"), pg("E-MTAB-1980", "hif_target")],
          ["Amplitude covariate, 11-gene PT", amp("hif_target"), NC, NC]]
    B.append(band("Glycolysis (14 genes; " + N("Glycolysis genes used, E-MTAB-1980", P["calib"], 'cohort=="E-MTAB-1980" and score=="glycolysis"', "genes_used", 0) + " used in E-MTAB-1980)", 4))
    B += [["Unadjusted r", cal("TCGA", "glycolysis"), cal("CPTAC", "glycolysis"), cal("E-MTAB-1980", "glycolysis")],
          ["Simultaneous interval", sim("TCGA", "glycolysis"), sim("CPTAC", "glycolysis"), DASH],
          ["Rule state", state("tcga_state", "glycolysis"), state("cptac_state", "glycolysis"), DASH],
          ["Fully adjusted partial r", ax("TCGA", "glycolysis", "F"), ax("CPTAC", "glycolysis", "F"), DASH],
          ["Percentile, R-E sets (median r)", re_("TCGA", "glycolysis"), re_("CPTAC", "glycolysis"), re_("E-MTAB-1980", "glycolysis")],
          ["Percentile, R-ES sets", res("TCGA", "glycolysis"), res("CPTAC", "glycolysis"), res("E-MTAB-1980", "glycolysis")],
          ["Protein r", DASH, NC, DASH],
          ["Without flagged tumors", NC, NC, NC],
          ["Labeled clear-cell tumors, post hoc", DASH, cc5("PT with glycolysis, Pearson"), DASH],
          ["Partial r given G", pg("TCGA", "glycolysis"), pg("CPTAC", "glycolysis"), pg("E-MTAB-1980", "glycolysis")],
          ["Amplitude covariate, 11-gene PT", amp("glycolysis"), NC, NC]]
    B.append(band("Angiogenesis (8 genes)", 4))
    B += [["Unadjusted r", cal("TCGA", "angiogenesis"), cal("CPTAC", "angiogenesis"), cal("E-MTAB-1980", "angiogenesis")],
          ["Simultaneous interval", sim("TCGA", "angiogenesis"), sim("CPTAC", "angiogenesis"), DASH],
          ["Rule state", state("tcga_state", "angiogenesis"), state("cptac_state", "angiogenesis"), DASH],
          ["Fully adjusted partial r", ax("TCGA", "angiogenesis", "F"), ax("CPTAC", "angiogenesis", "F"), DASH],
          ["Percentile, R-E sets (median r)", re_("TCGA", "angiogenesis"), re_("CPTAC", "angiogenesis"), re_("E-MTAB-1980", "angiogenesis")],
          ["Percentile, R-ES sets", res("TCGA", "angiogenesis"), res("CPTAC", "angiogenesis"), res("E-MTAB-1980", "angiogenesis")],
          ["Protein r, IMmotion150 set, 6 of 6 proteins", DASH, H("Protein PT with IMmotion150 angiogenesis", P["protS"], 'score=="immotion_angio"', ("r_pt_protein", "lo_pt", "hi_pt")), DASH],
          ["Without flagged tumors, IMmotion150 set", gfl("TCGA", "immotion_angio"), gfl("CPTAC", "immotion_angio"), NC],
          ["Labeled clear-cell tumors, post hoc", DASH, cc5("PT with angiogenesis, Pearson"), DASH],
          ["Partial r given G", pg("TCGA", "angiogenesis"), pg("CPTAC", "angiogenesis"), pg("E-MTAB-1980", "angiogenesis")],
          ["Amplitude covariate, 11-gene PT", amp("angiogenesis"), NC, NC]]
    body = "\n".join(x if isinstance(x, str) else " & ".join(x) + r" \\" for x in B)
    return longtable("tab:S6", r"\textbf{PT score correlations with random-gene calibration across cohorts.} Pearson r of the 10-gene PT score with each module, TCGA $n=533$, CPTAC $n=110$, E-MTAB-1980 $n=101$. Parentheses after r: patient bootstrap percentile interval (2,000 resamples, gene z-scores recomputed in each). Simultaneous interval: family-wide bootstrap interval from the 95th percentile of the maximum studentized deviation. Rule state is the verbatim label of the dated axes rule. Percentiles place the observed r among random gene sets matched on expression decile (R-E) or on expression decile and SD tercile (R-ES) for all five scores; size-matched sets are also kept for FAO and myeloid. The R-E and R-ES rows for FAO and myeloid, their rule and the rows on labeled clear-cell tumors come from the post hoc population-controls specification; E-MTAB-1980 uses its own pool and is descriptive. Fully adjusted: purity (TCGA only), infiltration, nephron index, age, sex, grade and stage. The amplitude covariate is the mean z-score of the HIF-target, glycolysis, OXPHOS and TCA, FAO, mTORC1, nutrient-stress and VEGF ligand scores, excluding genes of the tested axis; it was used for the 11-gene PT score on 518 tumors, with infiltration, grade, stage, age and sex also in the model. \textit{nc}: not computed. En dash: not applicable. Correlations are bulk RNA covariation, except protein rows, and do not measure pathway activity.", r">{\raggedright\arraybackslash}p{5.1cm}>{\raggedright\arraybackslash}p{3.5cm}>{\raggedright\arraybackslash}p{3.5cm}>{\raggedright\arraybackslash}p{3.5cm}", "Measure & TCGA-KIRC & CPTAC & E-MTAB-1980", body)


# ------------------------------------------------------------------------------------------------- Table S7
def table_s7():
    def row_meta(label, analysis, d=3, method="REML", path=None, extra=""):
        path = path or P["meta"]
        q = f'analysis=="{analysis}" and method=="{method}"{extra}'
        return [label, N(f"k, {analysis}", path, q, "k", 0), H(f"{analysis}, estimate and floored Hartung-Knapp interval", path, q, ("estimate", "lo_hk_trunc", "hi_hk_trunc"), d),
                H(f"{analysis}, prediction interval", path, q, ("estimate", "pi_lo", "pi_hi"), d, style="ci"), N(f"{analysis}, Q-based I squared", path, q, "I2_q") + ", " + S(f"{analysis}, I squared label", path, q, "I2_q_label"),
                N(f"{analysis}, tau squared", path, q, "tau2"), N(f"{analysis}, Q", path, q, "Q", 2) + " (" + N(f"{analysis}, Q p value", path, q, "Q_p") + ")"]

    b = [band("Within-site Spearman, image score with RNA PT, within TCGA", 7)]
    b.append(row_meta("MIL, sites with at least 20 patients", "mil rho, sites with at least 20 patients"))
    b.append(row_meta("MIL, bootstrap variance", "mil rho, bootstrap variance"))
    b.append(row_meta("MIL, at least 10 patients", "mil rho, sites with at least 10 patients"))
    b.append(row_meta("MIL, at least 30 patients", "mil rho, sites with at least 30 patients"))
    b.append(row_meta("MIL, leave-one-site-out models", "MIL leave-one-site-out"))
    b.append(row_meta("Ridge, sites with at least 20 patients", "ridge rho, sites with at least 20 patients"))
    b.append(row_meta("Ridge, bootstrap variance", "ridge rho, bootstrap variance"))
    b.append(row_meta("Ridge, at least 10 patients", "ridge rho, sites with at least 10 patients"))
    b.append(row_meta("Ridge, at least 30 patients", "ridge rho, sites with at least 30 patients"))
    b.append(row_meta("Ridge, leave-one-site-out models", "ridge leave-one-site-out"))
    b.append(band("Adjusted PT HR per SD, within TCGA", 7))
    b.append(row_meta("Primary: fixed clinical linear predictor; 377 patients, 150 deaths", "PT HR with fixed clinical linear predictor (primary)"))
    b.append(row_meta("PT alone in each site", "PT HR, PT alone in each site"))
    b.append(row_meta("All covariates free, at least 15 deaths", "PT HR, all covariates free, at least 15 deaths"))
    b.append(row_meta("All covariates free, Firth", "PT HR, all covariates free, Firth, at least 15 deaths"))
    lq = 'analysis=="PT HR, all covariates free" and method=="REML" and left_out=="CZ"'
    b.append(["Post hoc: all covariates free, without site CZ", N("k without CZ", P["loo"], lq, "k", 0), H("All covariates free without CZ", P["loo"], lq, ("estimate", "lo_hk_trunc", "hi_hk_trunc")), H("All covariates free without CZ, prediction interval", P["loo"], lq, ("estimate", "pi_lo", "pi_hi"), style="ci"), N("I squared without CZ", P["loo"], lq, "I2_q") + ", " + S("I squared label without CZ", P["loo"], lq, "I2_q_label"), N("tau squared without CZ", P["loo"], lq, "tau2"), N("Q without CZ", P["loo"], lq, "Q", 2) + " (" + N("Q p without CZ", P["loo"], lq, "Q_p") + ")"])
    lq2 = 'analysis=="PT HR with fixed clinical linear predictor" and method=="REML" and left_out=="CZ"'
    b.append(["Post hoc: primary, without site CZ", N("k primary without CZ", P["loo"], lq2, "k", 0), H("Primary without CZ", P["loo"], lq2, ("estimate", "lo_hk_trunc", "hi_hk_trunc")), H("Primary without CZ, prediction interval", P["loo"], lq2, ("estimate", "pi_lo", "pi_hi"), style="ci"), N("I squared primary without CZ", P["loo"], lq2, "I2_q") + ", " + S("I squared label primary without CZ", P["loo"], lq2, "I2_q_label"), N("tau squared primary without CZ", P["loo"], lq2, "tau2"), N("Q primary without CZ", P["loo"], lq2, "Q", 2) + " (" + N("Q p primary without CZ", P["loo"], lq2, "Q_p") + ")"])
    b.append(["One-stage check: common PT HR, 19 site strata, 483 patients", DASH, J3("One-stage common HR, all sites", P["labels"], ("one_stage/hr_common_all_sites", "one_stage/lo", "one_stage/hi")), DASH, DASH, DASH, "Interaction LR " + J("One-stage interaction LR", P["labels"], "one_stage/lr_interaction", 2) + " on " + J("One-stage interaction df", P["labels"], "one_stage/lr_df", 0) + " df (" + J("One-stage interaction p", P["labels"], "one_stage/lr_p") + "), five eligible sites: " + J("One-stage eligible patients", P["labels"], "one_stage/n_eligible", 0) + " patients, " + J("One-stage eligible deaths", P["labels"], "one_stage/events_eligible", 0) + " deaths, common HR " + J("One-stage common HR, eligible sites", P["labels"], "one_stage/hr_common_eligible")])
    b.append(band("Across TCGA, CPTAC and E-MTAB-1980, same model form, exploratory", 7))
    for label, score in (("PT score", "PT 10 genes"), ("Distal comparator", "Distal comparator")):
        q = f'score=="{score}" and method=="REML"'
        b.append([label, N(f"Pooled k, {score}", P["pooled"], q, "k", 0), H(f"Pooled {score}, estimate and floored Hartung-Knapp interval", P["pooled"], q, ("estimate", "lo_hk_trunc", "hi_hk_trunc")), H(f"Pooled {score}, prediction interval", P["pooled"], q, ("estimate", "pi_lo", "pi_hi"), style="ci"), N(f"Pooled {score}, I squared", P["pooled"], q, "I2_q") + ", " + S(f"Pooled {score}, I squared label", P["pooled"], q, "I2_q_label"), N(f"Pooled {score}, tau squared", P["pooled"], q, "tau2"), N(f"Pooled {score}, Q", P["pooled"], q, "Q", 2) + " (" + N(f"Pooled {score}, Q p", P["pooled"], q, "Q_p") + ")"])
    body = "\n".join(x if isinstance(x, str) else " & ".join(x) + r" \\" for x in b)
    return longtable("tab:S7", r"\textbf{Site random-effects summaries.} REML $\tau^2$; interval: Hartung-Knapp with the variance multiplier floored at 1, on $k-1$ degrees of freedom, back-transformed; prediction interval on $k-2$ degrees of freedom; $I^2$ is the Q-based Higgins value, with the dated reading: below 0.25 low, 0.25 to 0.75 moderate, above 0.75 high. Where $\tau^2$ is 0, the prediction interval contains no between-site variance and is conditional on that estimate. In the row \enquote{Ridge, bootstrap variance} it is narrower than the floored interval, because the floor enters only the latter. The analyses and reading rules are pre-specified; the floor and the Q-based $I^2$ are post hoc estimator corrections with no change to the rule, and rows without site CZ are post hoc. With so few sites, $\tau^2$ is poorly estimated. DerSimonian-Laird sensitivity rows are in the output tables. Summaries are site-held-out and within TCGA for the first two groups; they say nothing about sites outside TCGA.", r">{\raggedright\arraybackslash}p{4.3cm}>{\raggedright\arraybackslash}p{0.45cm}>{\raggedright\arraybackslash}p{2.75cm}>{\raggedright\arraybackslash}p{2.05cm}>{\raggedright\arraybackslash}p{1.65cm}>{\raggedright\arraybackslash}p{0.95cm}>{\raggedright\arraybackslash}p{2.2cm}", "Analysis & $k$ & Estimate (floored HK interval) & Prediction interval & $I^2$ & $\\tau^2$ & Q (P)", body)


# ------------------------------------------------------------------------------------------------- Table S8
def table_s8():
    sets = {"A": "A all tumors", "B": "B flagged excluded", "C": "C TCGA-CW-5591 excluded", "D": "D TCGA-CW-5591 uses -11A RNA", "E": "E flagged excluded, TCGA-CW-5591 uses -11A RNA"}
    results = [("TCGA PT HR, M3 covariates", "TCGA PT HR, M3 covariates", 3), ("TCGA PT HR, no purity", "TCGA PT HR, no purity", 3), ("TCGA PT with FAO, Pearson", "TCGA PT with FAO", 3), ("TCGA PT with myeloid inflammation, Pearson", "TCGA PT with myeloid", 3), ("H1 MIL ensemble, restricted", "MIL recovery, saved predictions", 3), ("H1 ridge ensemble, restricted", "Ridge recovery, saved predictions", 3), ("H1 ridge, complete refit in the set", "Ridge recovery, refit in the set", 3), ("Delta C, RNA PT beyond clinical and ABSOLUTE", r"$\DC$, RNA PT beyond clinical and purity", 4), ("Delta C, image PT beyond clinical and ABSOLUTE", r"$\DC$, image PT beyond clinical and purity", 4), ("Delta C, image PT beyond RNA PT", r"$\DC$, image PT beyond RNA PT", 4), ("CPTAC PT HR, 4 covariates", "CPTAC PT HR", 3), ("CPTAC PT HR, Firth", "CPTAC PT HR, Firth", 3), ("CPTAC PT with FAO, Pearson", "CPTAC PT with FAO", 3), ("CPTAC PT with myeloid inflammation, Pearson", "CPTAC PT with myeloid", 3)]
    b = []
    for key, label, d in results:
        q = lambda s: f'result=="{key}" and set=="{sets[s]}"'
        cells = [label, H(key + ", reference", P["flag"], q("A"), ("estimate", "lo", "hi"), d), H(key + ", flagged excluded", P["flag"], q("B"), ("estimate", "lo", "hi"), d), S(key + ", rule reading", P["flag"], q("B"), "read", fmt=lambda x: r"\emph{" + x + "}")]
        for s in "CDE":
            if key.startswith("CPTAC"):
                cells.append(DASH)
            else:
                cells.append(N(f"{key}, set {s}", P["flag"], q(s), "estimate", d))
        b.append(" & ".join(cells) + r" \\")
    b.append(r"\midrule")
    b.append(r"\multicolumn{7}{p{15.5cm}}{\textbf{Flagged tumors, descriptive. }TCGA: " + N("Flagged TCGA count", P["flagsum"], 'metric=="n"', "flagged", 0) + r" flagged, " + N("Unflagged TCGA count", P["flagsum"], 'metric=="n"', "unflagged", 0) + r" not. Mean PT " + N("Mean PT, flagged", P["flagsum"], 'metric=="mean PT"', "flagged") + " against " + N("Mean PT, unflagged", P["flagsum"], 'metric=="mean PT"', "unflagged") + r". Share high grade " + N("High-grade share, flagged", P["flagsum"], 'metric=="high grade share"', "flagged", 2) + " against " + N("High-grade share, unflagged", P["flagsum"], 'metric=="high grade share"', "unflagged", 2) + r". Nonsilent calls: \textit{VHL} " + N("VHL calls, flagged", P["driver"], 'gene=="VHL"', "flagged_mutated", 0) + " of " + N("Profiled, flagged", P["driver"], 'gene=="VHL"', "flagged_profiled", 0) + " against " + N("VHL calls, unflagged", P["driver"], 'gene=="VHL"', "unflagged_mutated", 0) + " of " + N("Profiled, unflagged", P["driver"], 'gene=="VHL"', "unflagged_profiled", 0) + r"; \textit{PBRM1} " + N("PBRM1 calls, flagged", P["driver"], 'gene=="PBRM1"', "flagged_mutated", 0) + " of 24 against " + N("PBRM1 calls, unflagged", P["driver"], 'gene=="PBRM1"', "unflagged_mutated", 0) + r" of 348. The \textit{VHL} comparison uses nonsilent WXS calls only and misses copy number and methylation. Flagged against unflagged adjusted HR " + H("Flagged vs unflagged HR", P["flagsum"], 'metric=="adjusted HR flagged vs unflagged"', ("flagged", "lo", "hi")) + r". In the image cohort: " + J("Flagged tumors in image cohort", P["swap"], "flagged_in_image_cohort", 0) + r". CPTAC: " + J("Flagged CPTAC count", P["swap"], "flagged_cptac", 0) + r" flagged. Against Table S1 of Ricketts et al., flagged: <<s5_fx_cc_f>> ccRCC, <<s5_fx_ch_f>> chromophobe, <<s5_fx_ab_f>> absent; unflagged: <<s5_fx_cc_u>>, <<s5_fx_ch_u>>, <<s5_fx_ab_u>>.} \\")
    return longtable("tab:S8", r"\textbf{Phenotype-flag and possible sample-swap sensitivity.} Post hoc throughout. The flag is CA9 below 20 TPM and NDUFA4L2 below 100 TPM in a tumor-labeled sample, in TCGA and CPTAC only; pathology review was not obtained for this study. All CPTAC rows include the 7 tumors the source study annotated as non-ccRCC, and 6 of the 8 flagged CPTAC tumors carry that annotation \autocite{clark2019}. Sets: A all tumors (reference); B flagged excluded; C TCGA-CW-5591 excluded; D TCGA-CW-5591 with its -11A RNA profile; E flagged excluded, with TCGA-CW-5591 using its -11A profile. Gene z-scores are recomputed in each set. Intervals: Wald for HR, Firth profile likelihood for the Firth row, patient bootstrap for correlations and site-cluster bootstrap for image recovery, paired out-of-bag percentile for $\DC$. Rule: \emph{robust} if the estimate lies inside the reference interval and its status against the null does not change. The CPTAC change of status is post hoc and does not replace the reference estimate. Reference intervals here use 2,000 resamples and can differ in the last digit from the main paper.", r">{\raggedright\arraybackslash}p{3.7cm}>{\raggedright\arraybackslash}p{3.0cm}>{\raggedright\arraybackslash}p{3.0cm}>{\raggedright\arraybackslash}p{1.3cm}>{\raggedright\arraybackslash}p{1.1cm}>{\raggedright\arraybackslash}p{1.1cm}>{\raggedright\arraybackslash}p{1.1cm}", "Result & A, reference & B, flagged excluded & Reading & C & D & E", "\n".join(b))


# ------------------------------------------------------------------------------------------------- Table S9
def table_s9():
    g = lambda c, col, d=3: N(f"Hallmark gate, {col}, {c}", P["gate"], f'cohort=="{c}" and score=="hallmark_hypoxia" and set=="all tumors"', col, d)
    mono = lambda x: r"\texttt{" + tex(x) + "}"
    b = [band("A. Separability gate, Hallmark Hypoxia. All five must hold in both cohorts", 4)]
    b += [[r"A1: $R^2$ of the score on a spline of PT", "at most 0.70", g("TCGA", "A1_r2_on_pt"), g("CPTAC", "A1_r2_on_pt")],
          ["A2: mean SD within PT deciles over overall SD", "at least 0.50", g("TCGA", "A2_decile_sd_ratio"), g("CPTAC", "A2_decile_sd_ratio")],
          ["A3: split-half reliability of the residual", "at least 0.70", g("TCGA", "A3_residual_reliability"), g("CPTAC", "A3_residual_reliability")],
          ["A4: percentile of that reliability in R-P sets", "at least 97.5", g("TCGA", "A4_percentile_in_RP", 1), g("CPTAC", "A4_percentile_in_RP", 1)],
          [r"A5: $R^2$ of the residual on composition", "at most 0.70", g("TCGA", "A5_r2_residual_on_composition"), g("CPTAC", "A5_r2_residual_on_composition")],
          ["Gate", "", JS("Gate passes", P["verdict"], "gate_passes", fmt=lambda x: "yes" if x else "no"), ""]]
    b.append(band("B. Labels verbatim from the dated rule", 4))
    b += [["Immune limb", "", JS("Immune limb", P["verdict"], "immune_limb", fmt=mono), "Outcomes: myeloid " + JS("Myeloid label", P["verdict"], "immune_labels/myeloid_inflammation", fmt=mono) + ", immune " + JS("Immune label", P["verdict"], "immune_labels/immune", fmt=mono)],
          ["Morphology limb", "", JS("Morphology limb", P["verdict"], "morphology_limb", fmt=mono), "Without 28 flagged tumors: " + JS("Morphology label without flagged tumors", P["verdict"], "flagged_excluded/morphology_label_primary", fmt=mono)],
          ["Verdict, hypoxia-associated expression", "", JS("Verdict", P["verdict"], "verdict", fmt=mono), "Reported as an " + JS("Manuscript role", P["verdict"], "manuscript_role", fmt=lambda x: str(x).replace("_", " "))],
          ["Low tissue oxygen", "", T("Oxygen question", r"\texttt{NOT\_CURRENTLY\_\allowbreak TESTABLE}", P["verdict"], "NOT_CURRENTLY_TESTABLE"), "Fixed in the specification, whatever the data"]]
    b.append(band("C. Numbers behind the labels, Hallmark Hypoxia", 4))
    im = lambda c, o: f'cohort=="{c}" and score=="hallmark_hypoxia" and outcome=="{o}"'
    b += [["Partial r with myeloid module, given PT and covariates", "TCGA, CPTAC, E-MTAB-1980", H("Hallmark with myeloid, TCGA", P["imm"], im("TCGA", "myeloid_inflammation"), ("partial_r", "lo", "hi")), H("Hallmark with myeloid, CPTAC", P["imm"], im("CPTAC", "myeloid_inflammation"), ("partial_r", "lo", "hi")) + "; " + H("Hallmark with myeloid, E-MTAB-1980", P["imm"], im("E-MTAB-1980", "myeloid_inflammation"), ("partial_r", "lo", "hi"))],
          ["R-P central 95 percent for that partial r", "TCGA, CPTAC", H("R-P range, TCGA", P["imm"], im("TCGA", "myeloid_inflammation"), ("RP_median", "RP_q025", "RP_q975"), style="ci"), H("R-P range, CPTAC", P["imm"], im("CPTAC", "myeloid_inflammation"), ("RP_median", "RP_q025", "RP_q975"), style="ci")],
          ["Partial r with immune module", "TCGA, CPTAC", H("Hallmark with immune, TCGA", P["imm"], im("TCGA", "immune"), ("partial_r", "lo", "hi")), H("Hallmark with immune, CPTAC", P["imm"], im("CPTAC", "immune"), ("partial_r", "lo", "hi"))],
          ["Partial r with DNA methylation leukocyte fraction", "TCGA", H("Hallmark with leukocyte fraction", P["imm"], im("TCGA", "leukocyte_fraction"), ("partial_r", "lo", "hi")), "R-P " + H("R-P range, leukocyte fraction", P["imm"], im("TCGA", "leukocyte_fraction"), ("RP_median", "RP_q025", "RP_q975"), style="ci") + "; inside"],
          ["T1, T2: recovery from images beyond RNA PT, and beyond RNA and image PT", "510 patients", H("T1", P["morph"], 'score=="hallmark_hypoxia"', ("T1", "T1_lo", "T1_hi")), H("T2", P["morph"], 'score=="hallmark_hypoxia"', ("T2", "T2_lo", "T2_hi"))],
          ["R-P median and 97.5th percentile of T2; T2 percentile", "2,000 sets", N("R-P median T2", P["morph"], 'score=="hallmark_hypoxia"', "RP_median_T2") + ", " + N("R-P 97.5th percentile T2", P["morph"], 'score=="hallmark_hypoxia"', "RP_q975_T2"), N("T2 percentile in R-P", P["morph"], 'score=="hallmark_hypoxia"', "percentile_RP_T2", 2)],
          ["Permutation q for T2; shuffled-label mean T2", "All patients, within site", N("Permutation q, T2", P["morph"], 'score=="hallmark_hypoxia"', "q_T2"), J("Shuffled-label mean T2, all", P["morphd"], "shuffled_label/all/mean_T2") + ", " + J("Shuffled-label mean T2, within site", P["morphd"], "shuffled_label/within site/mean_T2")],
          ["T3: T2 plus purity, immune, stromal and index terms", "475 patients", H("T3", P["morph"], 'score=="hallmark_hypoxia"', ("T3", "T3_lo", "T3_hi")), "R-PC 97.5th percentile of T2: " + N("R-PC 97.5th percentile", P["rpc"], 'score=="hallmark_hypoxia"', "RPC_q975_T2")],
          ["Without flagged tumors: T2; percentile in R-P; excess", "482 patients", N("T2 without flagged tumors", P["noflagm"], 'score=="hallmark_hypoxia"', "T2") + "; " + N("T2 percentile without flagged tumors", P["noflagm"], 'score=="hallmark_hypoxia"', "percentile_RP_T2", 2), H("Excess without flagged tumors", P["noflagm"], 'score=="hallmark_hypoxia"', ("excess_T2", "excess_T2_lo", "excess_T2_hi"))]]
    b.append(band("D. Outcome with each score taken as primary (post hoc; the verdict of record is the first row)", 4))
    names = dict(hallmark_hypoxia="Hallmark Hypoxia", hif_target="HIF targets", vegf_ligand_hypoxia="VEGF ligand, hypoxia", buffa_metagene="Buffa metagene", winter_up="Winter up", ragnum32="Ragnum 32", immotion_angio="IMmotion150 angiogenesis")
    b.append([r"\textit{Score taken as primary}", r"\textit{Immune limb}", r"\textit{Morphology limb}", r"\textit{Verdict; myeloid outcome label}"])
    for key, name in names.items():
        q = f'score=="{key}"'
        b.append([name, S(f"Immune limb with {key} primary", P["p12"], q, "immune_limb", fmt=mono), S(f"Morphology with {key} primary", P["p12"], q, "morphology_label", fmt=mono), S(f"Verdict with {key} primary", P["p12"], q, "verdict", fmt=mono) + "; " + S(f"Myeloid label with {key} primary", P["p12"], q, "myeloid_label", fmt=mono)])
    b.append(band("E. Post hoc qualifiers. None changes a rule label", 4))
    return b


def table_s9_finish():
    b = table_s9()
    vq = json.loads(P["vq"].read_text())["post_hoc_qualifiers"]
    above = vq["immune"]["sets_above"]["TCGA"]
    tok = auto()
    TOK[tok] = dict(display=f"{above['TNF-alpha Signaling via NF-kB']:.3f}, {above['Inflammatory Response']:.3f}, {above['IL-6/JAK/STAT3 Signaling']:.3f}", claims=[_claim("Partial r of sets above Hypoxia in TCGA: TNF-alpha NF-kB, Inflammatory Response, IL-6/JAK/STAT3", f"{above['TNF-alpha Signaling via NF-kB']:.3f}, {above['Inflammatory Response']:.3f}, {above['IL-6/JAK/STAT3 Signaling']:.3f}", P["vq"], "post_hoc_qualifiers/immune/sets_above/TCGA", "", json.dumps(above))])
    b += [["Rank among 50 Hallmark sets, myeloid module", "TCGA, CPTAC, E-MTAB-1980", J("Rank TCGA", P["p2"], "immune_rank_hypoxia/TCGA", 0) + ", " + J("Rank CPTAC", P["p2"], "immune_rank_hypoxia/CPTAC", 0) + ", " + J("Rank E-MTAB-1980", P["p2"], "immune_rank_hypoxia/E-MTAB-1980", 0), "TCGA, sets above Hypoxia: TNF-alpha NF-kB, Inflammatory Response, IL-6/JAK/STAT3, at <<" + tok + ">>"],
          ["Fixed reading, top 5 of 50", "Immune arm: TCGA and CPTAC; image arm: TCGA", "Immune arm met; image arm not met", "Overall post hoc reading: not specific, because of the image rank"],
          ["Rank among 50 Hallmark sets, images", "T2", J("Image rank", P["p2"], "image_rank_hypoxia", 0), "Top of the list: Angiogenesis, " + N("Angiogenesis T2", P["p2i"], 'hallmark_set=="Angiogenesis"', "T2")],
          ["Excess of T2 over the R-P median", "All tumors", H("Excess T2", P["morph"], 'score=="hallmark_hypoxia"', ("excess_T2", "excess_T2_lo", "excess_T2_hi")), "Below the 0.10 margin of the rule's other branch at its point estimate"],
          ["Gate calibration: Hallmark sets passing in both cohorts; R-P sets meeting A1, A2, A3, A5", "TCGA, CPTAC", J("Curated sets passing", P["p11"], "curated_pass_both", 0) + " of " + J("Curated sets", P["p11"], "n_sets", 0), J("R-P share passing, TCGA", P["vq"], "post_hoc_qualifiers/gate/summary/random_share_passing/TCGA", 3) + ", " + J("R-P share passing, CPTAC", P["vq"], "post_hoc_qualifiers/gate/summary/random_share_passing/CPTAC", 3) + "; only A4 separates Hallmark from random genes. Curated reading fixed in advance: at most " + J("Fixed limit for the curated reading of the gate", P["p11"], "curated_limit", 0) + " of 50 reads as selecting among curated sets"],
          ["Survival rule flags", "Rule output", r"direction: " + JS("Direction flag", P["vq"], "post_hoc_qualifiers/survival/rule_flags/direction_replicated", fmt=lambda x: "yes" if x else "no") + r", beyond R-P: " + JS("Beyond R-P flag", P["vq"], "post_hoc_qualifiers/survival/rule_flags/specific_beyond_RP", fmt=lambda x: "yes" if x else "no"), r"Neither supports a prognostic term. The TCGA HR is a null, and it lies below matched random scores."],
          ["Hallmark HR given PT, stage stratified", "TCGA", H("Hallmark HR, TCGA", P["surv"], 'cohort=="TCGA" and score=="hallmark_hypoxia"', ("score_m2_hr", "score_m2_lo", "score_m2_hi")), "R-P " + H("R-P HR range, TCGA", P["surv"], 'cohort=="TCGA" and score=="hallmark_hypoxia"', ("RP_median_hr", "RP_q025_hr", "RP_q975_hr"), style="ci")],
          ["Same", "CPTAC, 21 deaths", H("Hallmark HR, CPTAC", P["surv"], 'cohort=="CPTAC" and score=="hallmark_hypoxia"', ("score_m2_hr", "score_m2_lo", "score_m2_hi")), "Without flagged tumors " + H("Hallmark HR without flagged, CPTAC", P["surv"], 'cohort=="CPTAC" and score=="hallmark_hypoxia"', ("score_m2_flag_hr", "score_m2_flag_lo", "score_m2_flag_hi"))],
          ["Same", "E-MTAB-1980, 23 deaths", H("Hallmark HR, E-MTAB-1980", P["surv"], 'cohort=="E-MTAB-1980" and score=="hallmark_hypoxia"', ("score_m2_hr", "score_m2_lo", "score_m2_hi")), "R-P " + H("R-P HR range, E-MTAB-1980", P["surv"], 'cohort=="E-MTAB-1980" and score=="hallmark_hypoxia"', ("RP_median_hr", "RP_q025_hr", "RP_q975_hr"), style="ci")],
          [r"$\DC$ beyond PT, Hallmark Hypoxia", "TCGA", H("Delta C beyond PT", P["surv"], 'cohort=="TCGA" and score=="hallmark_hypoxia"', ("dc_M2_M1", "dc_M2_M1_lo", "dc_M2_M1_hi"), 4), "Paired out-of-bag, 500 resamples"],
          ["PT by score interaction: specified; PT spline", "TCGA", H("Interaction, specified", P["surv"], 'cohort=="TCGA" and score=="hallmark_hypoxia"', ("interaction_m3_hr", "interaction_m3_lo", "interaction_m3_hi")) + "; q " + N("Interaction q", P["surv"], 'cohort=="TCGA" and score=="hallmark_hypoxia"', "q_interaction"), H("Interaction, PT spline", P["p14"], 'score=="hallmark_hypoxia"', ("hr_spline_pt", "lo_spline_pt", "hi_spline_pt")) + "; q " + N("Interaction q, PT spline", P["p14"], 'score=="hallmark_hypoxia"', "q_spline_pt")],
          ["Genes dominated by malignant cells, against the rest: T2 percentile in R-P", "Seven-patient reference", N("T2 percentile, tumor-dominant", P["p3"], 'split=="cell source, hallmark_hypoxia" and part=="tumor-dominant"', "percentile_RP_T2", 2), N("T2 percentile, not tumor-dominant", P["p3"], 'split=="cell source, hallmark_hypoxia" and part=="not tumor-dominant"', "percentile_RP_T2", 2)],
          ["Genes dominated by malignant cells: partial r with myeloid module; percentile in R-P", "TCGA, seven-patient reference", N("Tumor-dominant Hallmark genes with myeloid module, TCGA", P["p3"], 'split=="cell source, hallmark_hypoxia" and part=="tumor-dominant"', "TCGA_partial_r"), N("Percentile among matched random scores", P["p3"], 'split=="cell source, hallmark_hypoxia" and part=="tumor-dominant"', "TCGA_percentile_RP", 2)],
          ["Cell source of module genes, GSE159115 tumors, CP10K", "Donor means with at least 20 cells", r"\textit{SPP1}: tumor <<rv_sp_t>>, macrophage <<rv_sp_m>>; \textit{CCL2}: tumor <<rv_cc_t>>, macrophage <<rv_cc_m>>", r"\textit{IL1B}: tumor <<rv_il_t>>, macrophage <<rv_il_m>>; \textit{CXCL2}: tumor <<rv_cx_t>>, macrophage <<rv_cx_m>>"],
          ["Sequential $R^2$ of Hallmark Hypoxia: site; grade", "TCGA, CPTAC", N("Sequential R squared of site, TCGA", HYP / "a_axes" / "variance_explained.csv", 'cohort=="TCGA" and score=="hallmark_hypoxia" and term=="site"', "sequential") + "; " + N("Sequential R squared of grade, TCGA", HYP / "a_axes" / "variance_explained.csv", 'cohort=="TCGA" and score=="hallmark_hypoxia" and term=="grade"', "sequential"), "CPTAC grade " + N("Sequential R squared of grade, CPTAC", HYP / "a_axes" / "variance_explained.csv", 'cohort=="CPTAC" and score=="hallmark_hypoxia" and term=="grade"', "sequential")],
          ["Genetic terms: added $R^2$ from VHL, 3p, 14q, HIF1A terms", "TCGA, CPTAC", N("Genetic terms added R2, TCGA", P["gen"], 'cohort=="TCGA" and score=="hallmark_hypoxia" and set=="all tumors" and term=="VHL_mut"', "delta_r2_all_terms"), N("Genetic terms added R2, CPTAC", P["gen"], 'cohort=="CPTAC" and score=="hallmark_hypoxia" and set=="all tumors" and term=="VHL_mut"', "delta_r2_all_terms")],
          ["Published-score agreement, Spearman: raw; given G", "TCGA, 510 patients", "Buffa " + N("Buffa raw", P["p7"], 'published=="BUFFA"', "spearman_raw") + "; " + N("Buffa given G", P["p7"], 'published=="BUFFA"', "spearman_given_G"), "Winter " + N("Winter raw", P["p7"], 'published=="WINTER"', "spearman_raw") + "; " + N("Winter given G", P["p7"], 'published=="WINTER"', "spearman_given_G") + "; Ragnum " + N("Ragnum raw", P["p7"], 'published=="RAGNUM"', "spearman_raw") + "; " + N("Ragnum given G", P["p7"], 'published=="RAGNUM"', "spearman_given_G")],
          ["Buffa without the restored gene: T2", "51 genes, 50 genes", N("Buffa T2, 51 genes", P["p13"], 'cohort=="TCGA images" and statistic=="T2"', "value_51"), N("Buffa T2, 50 genes", P["p13"], 'cohort=="TCGA images" and statistic=="T2"', "value_50") + "; reading fixed in advance: material"]]
    body = "\n".join(x if isinstance(x, str) else " & ".join(x) + r" \\" for x in b)
    return longtable("tab:S9", r"\textbf{Hypoxia-associated expression: separability gate, limb labels, outcome by primary score, and post hoc qualifiers.} Labels are verbatim from the dated hypoxia specification, written before any conditional result in this analysis, and apply to bulk expression, with images internal to TCGA. A decided limb may be negative, so \texttt{FEASIBLE\_NOW} means both limbs were decided and states no support for either association. Nothing here measures oxygen. R-P: random sets matched on size, expression decile and correlation with PT within 0.03. R-PC: also matched on coherence. Intervals: site-cluster bootstrap in TCGA, patient bootstrap in CPTAC and E-MTAB-1980, Wald for HR, paired out-of-bag percentile for $\DC$. All-capital words are rule outputs and appear only in this supplement.", r">{\raggedright\arraybackslash}p{4.7cm}>{\raggedright\arraybackslash}p{2.6cm}>{\raggedright\arraybackslash}p{3.5cm}>{\raggedright\arraybackslash}p{4.8cm}", "Item & Limit or scope & Value & Further detail", body)


# ------------------------------------------------------------------------------------------------- Table S10
def bench(k, d=3):
    return J("Benchmark, " + k, P["benchj"], "benchmark_head/" + k, d)


def d19(design, module, col, d=3):
    return N(f"Coordination, {module}, {design}, {col}", P["d19"], f'design=="{design}" and module=="{module}"', col, d)


def table_s10():
    cc = lambda c, col: N(f"Contrast {c}, {col}", P["cc"], f'contrast=="{c}"', col, 0)
    ie = lambda l, m, col, d=3: N(f"Enrichment, {l}, {m}, {col}", P["ie"], f'list=="{l}" and marker_set=="{m}"', col, d)
    v = lambda e, col, d=0: N(f"Per-gene count, {e}, {col}", P["d01"], f'estimator.str.startswith("{e} ")', col, d)
    sp = table(P["split"])
    gly = lambda D, col, d=3: d19(D, "glycolysis", col, d)
    PF, P15, P75, AF, DET = "panel genes only, full depth", "panel genes only, 190 cells per unit, thinned to 1500 UMI, 30 draws", "panel genes only, 190 cells per unit, thinned to 750 UMI, 30 draws", "all cells, full depth", "genes detected in 10 percent of both groups, full depth"
    A75, A15 = "190 cells per unit, thinned to 750 UMI, 30 draws", "all expressed genes, 190 cells per unit, thinned to 1500 UMI, 30 draws"
    items = [
        ["Can the bulk detector find planted silent shifters without false calls?", "Synthetic planted-truth benchmark at the version that produced the reported contrasts. Used during method development, with repeated inspection on fixed seeds.",
         "Benchmark score " + bench("benchmark_score") + ", AUROC " + bench("auroc") + ", sensitivity " + bench("sensitivity") + ". False-call rates: null " + bench("null_fpr") + ", DE " + bench("de_fcr") + ", composition " + bench("comp_fcr") + ", all below the 0.10 gate.",
         "Few false calls, low recovery. A null from this detector is weak evidence of absence.", "Development benchmark, rerun; no dated threshold"],
        ["Do silent shifters mark aggressiveness or transformation?", "Rewiring q at most 0.10 and TOST within 0.30 SD; 1,200-gene panel; grade, stage, concordant, tumor against normal.",
         "Rewired and silent: grade " + cc("grade", "rewired") + ", " + cc("grade", "silent_shifters") + "; stage " + cc("stage", "rewired") + ", " + cc("stage", "silent_shifters") + "; concordant " + cc("concordant", "rewired") + ", " + cc("concordant", "silent_shifters") + "; tumor against normal " + cc("tumor_normal", "rewired") + ", " + cc("tumor_normal", "silent_shifters") + ".",
         "Calls exist, and the next three rows limit what they can mean.", "Retrospective, no dated specification; recount reproduced them exactly"],
        ["Are recurrent genes tumor-intrinsic network changes?", "Hypergeometric enrichment of the recurrent list for GSE159115-derived myeloid and immune markers; supported if odds ratio above 2 and q at most 0.05.",
         "Recurrent in all three aggressiveness contrasts: 7 genes, 3 of them myeloid markers (\\textit{CD163}, \\textit{CYBB}, \\textit{FPR3}); odds ratio " + ie("recurrence 3", "myeloid", "odds_ratio", 1) + ", q " + ie("recurrence 3", "myeloid", "q") + ". Any immune: odds ratio " + ie("recurrence 3", "immune", "odds_ratio", 1) + ", q " + ie("recurrence 3", "immune", "q") + ".",
         "The recurrent list points to immune composition.", "Pre-specified (dated network specification)"],
        ["Are the rewired calls stable?", "Random half-splits of the grade contrast, 20 splits.",
         "Mean Jaccard " + C("Mean Jaccard index of rewired calls", repr(float(sp.jaccard_rewired.mean())), f"{sp.jaccard_rewired.mean():.3f}", P["split"], "mean of column over 20 splits", "jaccard_rewired") + ", maximum " + C("Maximum Jaccard index of rewired calls", repr(float(sp.jaccard_rewired.max())), f"{sp.jaccard_rewired.max():.3f}", P["split"], "max of column", "jaccard_rewired") + "; " + C("Minimum rewired calls per half", str(int(min(sp.rewired_a.min(), sp.rewired_b.min()))), str(int(min(sp.rewired_a.min(), sp.rewired_b.min()))), P["split"], "min over rewired_a and rewired_b") + " to " + C("Maximum rewired calls per half", str(int(max(sp.rewired_a.max(), sp.rewired_b.max()))), str(int(max(sp.rewired_a.max(), sp.rewired_b.max()))), P["split"], "max over rewired_a and rewired_b") + " calls per half.",
         "The list is not stable at half the sample.", "Pre-specified (dated network specification)"],
        ["Does the call depend on the equivalence margin?", "Silent-shifter count recomputed at several TOST margins, grade contrast.",
         N("Grade silent shifters at margin 0.2", P["tost"], 'contrast=="grade" and margin_sd==0.2', "silent_shifter_recomputed", 0) + " genes at 0.2 SD, " + N("Grade silent shifters at margin 0.3", P["tost"], 'contrast=="grade" and margin_sd==0.3', "silent_shifter_recomputed", 0) + " at 0.3 SD, " + N("Grade silent shifters at margin 0.5", P["tost"], 'contrast=="grade" and margin_sd==0.5', "silent_shifter_recomputed", 0) + " at 0.5 SD.",
         "The margin is not derived from biology and drives the count.", "Post hoc sensitivity"],
        ["Do the genes translate to protein?", "Frozen 60-gene earlier list, grade-differential protein or phosphosite in CPTAC at q at most 0.10.",
         C("Protein-differential genes among 60", "1 (LRRN4)", "1", P["legcp"], "sum of protein_grade_diff", "protein_grade_diff") + " of " + C("Genes with a protein q value", "41", "41", P["legcp"], "count of non-missing cptac_protein_q", "cptac_protein_q") + " genes with a protein measure, " + C("Phospho-differential genes among 60", "0", "0", P["legcp"], "sum of phospho_grade_diff", "phospho_grade_diff") + " of " + C("Genes with a phospho q value", "24", "24", P["legcp"], "count of non-missing cptac_phospho_q", "cptac_phospho_q") + " with a phosphosite measure.",
         "Not supported for that list. The later 7-gene list was not tested.", "Retrospective, earlier method version"],
        ["Do silent shifters mark driver mutations?", "Mutant against wild-type contrasts at earlier method versions; nonsilent WXS calls, no copy number.",
         "Last saved summary, rewired and silent: \\textit{PBRM1} " + N("PBRM1 rewired", P["legdrv"], 'driver=="PBRM1"', "n_rewired", 0) + ", " + N("PBRM1 silent", P["legdrv"], 'driver=="PBRM1"', "n_silent_shifter", 0) + "; \\textit{VHL}, \\textit{BAP1} and \\textit{SETD2} " + N("VHL rewired", P["legdrv"], 'driver=="VHL"', "n_rewired", 0) + ". An earlier \\textit{VHL} hypoxia enrichment at 40 against 40 (odds ratio " + T("VHL matched enrichment odds ratio", "5.93", P["drivers"], "OR=5.93, p=0.0018") + ") was absent at full sample size (odds ratio " + T("VHL raw enrichment odds ratio", "0.21", P["drivers"], "OR=0.21, p=0.99") + ").",
         "Not supported. The earlier enrichment reflects a differential-expression filter whose power varies with sample size.", "Retrospective, not rerun"],
        ["Does a score of silent shifters predict survival?", "Frozen 60-gene score, TCGA OS, per SD; 529 patients, 173 deaths; adjusted model on 518.",
         "Univariate HR " + T("Network score univariate HR", "1.073", P["survrep"], "HR = 1.073  95% CI [0.952, 1.209]") + " (" + T("Network score univariate interval", "0.952--1.209", P["survrep"], "HR = 1.073  95% CI [0.952, 1.209]") + "). Adjusted HR " + T("Network score adjusted HR", "1.250", P["survrep"], "score HR = 1.250  95% CI [1.088, 1.435]") + " (" + T("Network score adjusted interval", "1.088--1.435", P["survrep"], "score HR = 1.250  95% CI [1.088, 1.435]") + "). C index " + T("Clinical C index", "0.742", P["survrep"], "grade + stage + age + sex    C-index = 0.742") + " to " + T("Clinical plus score C index", "0.747", P["survrep"], "clinical + score             C-index = 0.747") + ". Out-of-bag gain " + T("Network score gain", "+0.0036", P["survrep"], "mean = +0.0036  95% CI [-0.0152, +0.0135]") + " (" + T("Network score gain interval", r"$-$0.0152 to 0.0135", P["survrep"], "mean = +0.0036  95% CI [-0.0152, +0.0135]") + ", 300 resamples).",
         "A conditional coefficient without demonstrated added discrimination. Not supported as a prognostic score.", "List frozen before survival data per the report header; not independently dated"],
        ["Does per-patient PT coordination add to PT expression?", "LIONESS single-sample edges \\autocite{kuijjer2019lioness}, 11-gene module; M3 covariates; 483 patients, 164 deaths.",
         "Without PT mean: HR " + T("LIONESS coordination HR", "1.229", P["survfull"], "pt_coord: 1.229 [1.072,1.409] p=0.0031") + " (" + T("LIONESS coordination interval", "1.072--1.409", P["survfull"], "pt_coord: 1.229 [1.072,1.409] p=0.0031") + "). With PT mean: HR " + T("LIONESS coordination HR with PT mean", "0.870", P["survfull"], "pt_coord: 0.870 [0.718,1.055] p=0.16") + " (" + T("LIONESS interval with PT mean", "0.718--1.055", P["survfull"], "pt_coord: 0.870 [0.718,1.055] p=0.16") + "). Out-of-bag gain beyond PT mean " + T("LIONESS gain", "+0.0001", P["survfull"], "PT-coordination over clinical+ABSOLUTE+PT-mean: bootstrap OOB C-index gain mean +0.0001 [-0.0133,+0.0079]") + " (" + T("LIONESS gain interval", r"$-$0.0133 to 0.0079", P["survfull"], "PT-coordination over clinical+ABSOLUTE+PT-mean: bootstrap OOB C-index gain mean +0.0001 [-0.0133,+0.0079]") + ", 300 resamples).",
         "No added discrimination for this module and estimator, with gains above about 0.008 outside the interval. No equivalence margin was set in advance.", "Retrospective, no dated specification"],
        ["Which genes change co-expression in malignant cells, with the patient as the unit?", "Seven malignant patients against 3 normal PT donors, 800 genes, exact test, BH q at most 0.10, under five reference designs. Cell-level permutation for comparison.",
         "Cell level " + T("Cell-level rewired count", "798", P["patrep"], "**798/800** genes") + " of 800. Patient level, original reference containing each donor's own cells: " + v("V0", "rewired_q10") + ". Normal donors leave themselves out: " + v("V1", "rewired_q10") + ". All units exclude their own donor: " + v("V2", "rewired_q10") + ". Matched reference and unit sizes: " + v("V3", "rewired_q10") + ". Same after thinning to 750 UMI: " + v("V4", "rewired_q10") + ". After dividing each unit's values by its own mean: " + v("V4", "rewired_q10_after_unit_shift_removed") + " in every design.",
         "No calibrated per-gene count exists. The result is one unit-level shift repeated across genes, so no per-gene claim can be made at 7 against 3.", "Correction of the earlier count; no dated threshold specification"],
        ["Is glycolysis coordination higher in malignant cells?", "Mean within-module absolute correlation per unit, malignant against normal, exact test; panel genes or all expressed genes, full depth or thinned.",
         "Earlier panel matrix: normal " + N("Saved panel normal mean, glycolysis", P["d19s"], 'module=="glycolysis"', "normal_mean") + ", malignant " + N("Saved panel malignant mean, glycolysis", P["d19s"], 'module=="glycolysis"', "malignant_mean") + ", " + N("Saved panel units above all normal, glycolysis", P["d19s"], 'module=="glycolysis"', "above_all", 0) + " of 7 above all normal units. Same genes, raw counts, full depth: " + gly(PF, "malignant_above_all_normal", 0) + " of 7. At 750 UMI: " + gly(P75, "normal_mean") + ", " + gly(P75, "malignant_mean") + ", " + gly(P75, "malignant_above_all_normal", 0) + " of 7. At 1,500 UMI: " + gly(P15, "malignant_above_all_normal", 0) + " of 7. All expressed genes, full depth: " + gly(AF, "normal_mean") + ", " + gly(AF, "malignant_mean") + ", " + gly(AF, "malignant_above_all_normal", 0) + " of 7; thinned: " + gly(A15, "malignant_above_all_normal", 0) + " and " + gly(A75, "malignant_above_all_normal", 0) + " of 7. Detected in 10 percent of both groups, full depth: " + gly(DET, "malignant_above_all_normal", 0) + " of 7.",
         "Not robust to depth or gene list. No module-level statement holds at this sample size.", "Descriptive"],
        ["Is PT coordination lost in malignant cells?", "As above, PT-identity module.",
         "Earlier panel: " + N("Saved panel units above all normal, PT", P["d19s"], 'module=="PT_identity"', "above_all", 0) + " of 7. All genes at 750 UMI: " + d19(A75, "PT_identity", "normal_mean") + ", " + d19(A75, "PT_identity", "malignant_mean") + ", " + d19(A75, "PT_identity", "malignant_above_all_normal", 0) + " of 7, q " + d19(A75, "PT_identity", "q_bh_within_design") + ". Panel genes at 750 UMI: " + d19(P75, "PT_identity", "malignant_above_all_normal", 0) + " of 7.",
         "Not supported, and the direction moves with the design.", "Descriptive"],
        ["Do coordination changes precede mean changes along the PT to malignant transition?", "Sliding windows of 800 cells; lead area; 11 units; patient bootstrap; clock permutation.",
         "Area " + T("Lead area", "+0.073", P["timing"], "Delta = -0.056, Area = +0.073") + ", interval " + T("Lead area interval", r"$-$0.267 to 0.325", P["timing"], "Area 95% CI [-0.267,+0.325]") + ", permutation P " + T("Lead area permutation P", "0.203", P["timing"], "one-sided p(Area) = 0.203") + ", at the " + T("Lead area random-set percentile", "46th", P["timing"], "> 46% of 100 size-matched random sets") + " percentile of random gene sets.",
         "Inconclusive, with a wide interval on 11 units.", "Retrospective"],
        ["Do tumor-to-myeloid ligand and receptor pairs track PT?", "Seven patients; 26 expressed pairs; exact permutation.",
         "Top pair \\textit{LGALS9}--\\textit{CD44}, r " + T("Top ligand-receptor r", r"$-$0.942", P["lr"], "| LGALS9 | CD44 | galectin_matrix | -0.942") + ", q " + T("Top ligand-receptor q", "0.085", P["lr"], "| -0.942 | 0.002 | 0.085") + ".",
         "Not evaluable at this sample size.", "Retrospective, hypothesis only"],
    ]
    body = rows(items)
    return longtable("tab:S10", r"\textbf{Secondary co-expression analyses: what was run, benchmark, results and interpretation.} The bulk contrasts use TCGA-KIRC, the survival rows TCGA OS, and the single-cell rows GSE159115 (7 malignant patients, 3 normal PT donors; 2 people appear in both groups, and the exact test treats them as independent, with a smallest possible one-sided P of 1/120). HRs are per SD with Wald 95\% CIs; gains are out-of-bag changes in C index with percentile intervals. Numbers for coordination are normal mean, then malignant mean, then units above all normal units. None of these analyses supports a claim in the main paper. See Supplementary Figure S7.", r">{\raggedright\arraybackslash}p{2.5cm}>{\raggedright\arraybackslash}p{3.0cm}>{\raggedright\arraybackslash}p{5.3cm}>{\raggedright\arraybackslash}p{2.85cm}>{\raggedright\arraybackslash}p{1.8cm}", "What it was meant to establish & What was run & Result & Interpretation & Status", body)


# ------------------------------------------------------------------------------------------------- Table S11
def table_s11():
    r7 = P["rep07"]
    items = [
        ["1. Image exposure during foundation-model pretraining", "Documented at dataset level: the corpus lists TCGA-KIRC FFPE " + T("TCGA-KIRC FFPE slides", "519", r7, "TCGA-KIRC (FFPE) 519") + ", TCGA-KIRC frozen " + T("TCGA-KIRC frozen slides", "1,654", r7, "TCGA-KIRC (FF) 1,654") + " and CPTAC-CCRCC " + T("CPTAC-CCRCC slides", "783", r7, "CPTAC-CCRCC 783") + " slides \\autocite{filiot2024phikonv2}.", "Dataset level: verified from the publication. Slide or patient level: not verifiable; no identifier list was found in the retrieved record. Probable.", "Justified: a general encoder pretrained on public histology that includes TCGA. Not justified: that the encoder never encountered these images."],
        ["2. Molecular targets or outcomes during supervised fitting", "Self-supervised pretraining used images only. Labels enter only downstream training folds. Target standardization inside MIL training used the inner training set.", "Downstream design verified by code review and by a separately written automated recomputation of the morphology pipeline; no leakage found.", "Justified: no RNA or outcome label reached the encoder, and folds separate labels. Not a claim about image exposure."],
        ["3. Patient-level separation", "One bag per patient; no patient crosses a fold.", "Verified: " + T("Fold assignment rows", "2,550", P["rep03"], "2550 rows = 510 patients x 5 repeats") + " assignment rows, 510 patients by 5 repeats, one site per patient. Not applicable to the encoder.", "Justified for the downstream model only."],
        ["4. Slide-level separation", "One diagnostic slide per patient (509 DX1, one DX2).", "Verified downstream. In pretraining, the same slides are probably present; not verifiable.", "Justified for the downstream model only."],
        ["5. Site-level separation", "Whole tissue source sites are assigned to folds, and inner validation also separates sites.", "Verified: at most one fold per site per repeat. The encoder saw material from all sites in its corpus, so sites are not held out from it.", "Justified: site-held-out, within TCGA. Not justified: transfer to other institutions, scanners or staining protocols."],
        ["6. Cohort-level independence", "One image cohort. Identifiers show TCGA and CPTAC patients do not overlap, but CPTAC supplies RNA and protein here, not images.", "Verified: no second image cohort was analysed.", "No cohort-level independence for images."],
        ["7. Independence of the molecular target construction", "The target is a gene-module score from RNA of the same patients. The panel came from GSE159115 and was prioritized after TCGA outcomes. It was fixed before image evaluation. Gene standardization for the labels used the whole tumor cohort; a fold-safe version changed mean fold Spearman from " + J("Mean fold rho, whole-cohort standardization", P["std"], "mean_fold_rho_transductive", 4) + " to " + J("Mean fold rho, fold-safe standardization", P["std"], "mean_fold_rho_fold_safe", 4) + ".", "Verified: label hash and reproduction from expression. The panel choice is data-informed, and it is not independent of TCGA.", "Justified: targets were fixed before image evaluation. Not justified: an independently derived target. This limits construct validity and is separate from encoder exposure."],
        ["8. Independence of external validation data", "None for images. CPTAC and E-MTAB-1980 RNA are external molecular comparisons and do not test the image model. E-MTAB-1980 has been used for a related score \\autocite{khalil2026tms}. CPTAC H\\&E is in the encoder corpus.", "Verified from the publication and the study inventory.", "Do not describe any result here as external image validation."],
    ]
    b = rows(items)
    b += "\n\\midrule\n" + band("Four kinds of dependence", 4) + "\n"
    b += rows([
        ["Transductive image exposure", "Unlabeled images of this cohort probably entered the encoder's self-supervised stage.", "Probable, unquantified. Not verifiable by identifier.", "The downstream results stay reportable, with this restriction. We have no evidence on how much such exposure changes performance."],
        ["Downstream supervised leakage", "Patient, slide and site separation for the fitted models; targets and penalties handled inside folds, with the whole-cohort standardization above measured directly.", "Not found.", "Site-held-out estimates describe the fitted downstream mapping."],
        ["Ordinary domain transfer", "Site holdout within one consortium tests transfer across tissue source sites only.", "Partly tested.", "Prediction intervals in Supplementary Table S7 apply to TCGA sites."],
        ["Genuine independence", "Would need slides absent from the encoder corpus, or an encoder with documented absence of these slides, in a separate cohort.", "Not achieved.", "Independent, pretraining-aware image validation is still required."],
    ])
    b += "\n\\midrule\n" + r"\multicolumn{4}{p{15.8cm}}{\textbf{Encoder identity. }Stored bags record the model name, tile and scale fields, and no revision or weight hash, in " + T("Bags without revision metadata", "510", P["rep07"], "absent in 510 of 510") + r" of 510. The extraction call pinned no revision. It is therefore unverified which weights produced the embeddings, and the downstream models are conditional on the stored bags. The check that would settle this is listed in Supplementary Table S13.} \\"
    return longtable("tab:S11", r"\textbf{Phikon-v2 exposure: the eight distinctions and the four kinds of dependence.} Corpus facts are from the published description of the encoder \autocite{filiot2024phikonv2}, which is a preprint. Whether exposure occurred is a separate question from whether downstream fitting was separated. We retain downstream results under the restricted interpretation in the last column.", r">{\raggedright\arraybackslash}p{2.9cm}>{\raggedright\arraybackslash}p{5.2cm}>{\raggedright\arraybackslash}p{3.85cm}>{\raggedright\arraybackslash}p{3.65cm}", "Distinction & What the documentation and design show & Verified or not & Claims justified and not justified", b)


# ------------------------------------------------------------------------------------------------- Table S12
def table_s12():
    ax = table(P["axes"])
    fams = {f: int((ax.family == f).sum()) for f in "ABC"}
    imm = table(P["imm"])
    n_imm = {c: int((imm.cohort == c).sum()) for c in ("TCGA", "CPTAC", "E-MTAB-1980")}
    fa = C("Tests in axes family A", str(fams["A"]), str(fams["A"]), P["axes"], 'count of rows with family=="A"')
    fb = C("Tests in axes family B", str(fams["B"]), str(fams["B"]), P["axes"], 'count of rows with family=="B"')
    fc = C("Tests in axes family C", str(fams["C"]), str(fams["C"]), P["axes"], 'count of rows with family=="C"')
    it = C("Tests in the immune family, TCGA", str(n_imm["TCGA"]), str(n_imm["TCGA"]), P["imm"], 'count of rows with cohort=="TCGA"')
    ic = C("Tests in the immune family, CPTAC", str(n_imm["CPTAC"]), str(n_imm["CPTAC"]), P["imm"], 'count of rows with cohort=="CPTAC"')
    ie = C("Tests in the immune family, E-MTAB-1980", str(n_imm["E-MTAB-1980"]), str(n_imm["E-MTAB-1980"]), P["imm"], 'count of rows with cohort=="E-MTAB-1980"')
    en = C("Rows in the enrichment family", str(len(table(P["ie"]))), str(len(table(P["ie"]))), P["ie"], "count of rows")
    items = [
        ["PT with module axes, families A, B, C", fa + ", " + fb + ", " + fc + " (axes by 2 cohorts by 4 versions)", "BH and BY within family; simultaneous bootstrap interval", "State labels use the simultaneous interval. The BY reading is the conservative one because gene sets overlap."],
        ["Earlier axis tables, 11-gene PT", N("Tests, PT versus axes", P["mult"], 'family=="A: PT versus axes"', "tests_run", 0) + " and " + N("Tests, therapeutic axes", P["mult"], 'family=="Therapeutic axes"', "tests_run", 0), "BH; BY added for the first", "Superseded for inference by the row above. The amplitude column is descriptive and outside the family."],
        ["Survival robustness, Supplementary Table S4", "Not a single family", "None", "A ladder of estimates. No family-wise claim."],
        ["External RNA, CPTAC and E-MTAB-1980", "Primary models", "None", "Estimates with intervals. Labels come from the dated rule, not a P value."],
        ["Image baselines and sensitivity analyses", N("Tests, image baselines", P["mult"], 'family=="H&E H1 baselines"', "tests_run", 0) + " and " + N("Tests, image-survival models", P["mult"], 'family=="H&E H2 models"', "tests_run", 0), "None", "Exploratory effect sizes with paired intervals."],
        ["Ridge permutation tests", "2 schemes, 10,000 runs each", "Plus-one empirical P; none across schemes", "Applies to ridge only."],
        ["Site random-effects summaries", "Rows in Supplementary Table S7", "None", "Labels come from the dated rule."],
        ["Admixture decision table", "Supplementary Table S2", "No P values", "Fixed gates and thresholds."],
        ["Population controls", "Rows in Supplementary Tables S2, S4 and S6", "None", "Post hoc estimates and rule readings; no family-wise claim."],
        ["Hypoxia, immune limb", it + ", " + ic + ", " + ie + " (scores by outcomes, by cohort)", "BH within cohort", "Rule label needs q below 0.05 in TCGA, plus intervals and random sets."],
        ["Hypoxia, morphology limb", "7 scores", "BH across scores; permutation P", "Rule label needs q at most 0.05 and random sets."],
        ["Hypoxia, genetic and necrosis terms", "7 scores by alterations, within cohort", "BH", "Exploratory throughout."],
        ["Hypoxia, survival", "7 scores by 2 terms, within cohort", "BH", "Reading rule has no effect on the verdict."],
        ["PT by score interaction with a PT spline", "7 scores", "BH across the 7 (a separate family)", "Post hoc. The specified reading of no interaction stands."],
        ["Hallmark rank analyses", "50 sets", "None", "Post hoc ranks and no test."],
        ["Single-cell module coordination", "4 or 5 modules per design", "BH within design", "Descriptive. The P floor is 1/120."],
        ["Single-cell per-gene counts", N("Tests, single-cell per-gene", P["mult"], 'family=="Single-cell per-gene"', "tests_run", 0), "BH", "Not interpretable; see Supplementary Table S10."],
        ["Recurrent-list immune enrichment", en + " lists by marker sets", "BH", "Pre-specified threshold."],
        ["Ligand and receptor pairs", N("Tests, ligand-receptor", P["mult"], 'family=="Ligand-receptor"', "tests_run", 0), "BH", "Seven patients; hypothesis only."],
    ]
    return longtable("tab:S12", r"\textbf{Multiplicity families.} BH: Benjamini--Hochberg. BY: Benjamini--Yekutieli \autocite{benjamini2001dependency}. Each row states what was corrected together and how the result is reported. Families were defined after the original analyses, except where a dated specification names them.", r">{\raggedright\arraybackslash}p{4.6cm}>{\raggedright\arraybackslash}p{3.6cm}>{\raggedright\arraybackslash}p{3.1cm}>{\raggedright\arraybackslash}p{4.3cm}", "Family & Tests & Correction & How it is reported", rows(items))


# ------------------------------------------------------------------------------------------------- Table S13
def table_s13():
    tex_ = P["tex"]
    items = [
        ["External image validation", "No image cohort outside the encoder's pretraining corpus is available to this study. CPTAC H\\&E is in the corpus. Diagnostic slide files commonly exceed the 200 MB per-file download limit used here.", "A new slide and RNA cohort, or an encoder with documented absence of these slides. Frozen ridge and MIL models applied without refitting."],
        ["Encoder identity of the 510 bags", "No revision pinned at extraction; weights of about 1.2 GB exceed the same limit, and the download has not been made.", "Re-embed about 20 slides at the pinned revision and compare per-tile cosine with stored vectors."],
        ["Image analysis conditioned on exact-slide purity", "No validated purity for the diagnostic slide. Reviewer annotation files hold 0 features in 25 files.", "Renal pathologist annotation of the review packet, blind to scores."],
        ["Diagnostic-slide composition at scale", "Too few slides could be read: " + J("Slides classified", tex_, "slides_classified", 0) + " of " + J("Slides specified", tex_, "slides_planned", 0) + " specified slides were classified, and the rule requires at least 60 for a label. Label: " + JS("Slide composition label", tex_, "decision", fmt=lambda x: r"\emph{" + x + "}") + ". Partial correlations, tile-subset ridge and Cox models were not run.", "A readable copy of the remaining slides. Specification and thresholds stay as written."],
        ["Pathology review of flagged tumors and of TCGA-CW-5591", "Not obtained for this study. Source pathology exists for all CPTAC cases, and the 30 TCGA barcodes were cross-tabulated against the published re-review table (Supplementary Table S8).", "Review of 30 TCGA and 8 CPTAC tumors, of which 28 are in the image cohort."],
        ["Normal excluded by the source study for histological evidence of tumor", "No local table identifies the normal the source study excluded for histological evidence of tumor, so whether it is among our 75 was not checked. The pairing with annotated tumors was checked.", "A list of the source study's excluded normals by identifier."],
        ["Chen et al. case tables \\autocite{chen2016taxonomy}", "Not retrieved. The PMC viewer link returned a 1,817-byte HTML page holding a proof-of-work script, which was not run; Europe PMC returned a not-open-access error and an HTTP 500; the open-data listing for that article holds the article only. Not needed for the estimates here once the Ricketts table was retrieved.", "A local copy of the tables."],
        ["Analyses the population-controls specification did not name", "Filtered comparator on the 103 CPTAC tumors labeled clear-cell; admixture rule elements on the TCGA published list; a pooled estimate with the CPTAC estimate on labeled tumors. Not run.", "A dated specification and a run on existing tables."],
        ["Comparison with the published S3 and Tissue Memory scores on the same patients", "Only a normal-kidney similarity proxy was compared. Availability of the published gene lists or loadings was not checked.", "Published lists or loadings and a dated specification."],
        ["Reporting items not assessed", "No output table holds these: calibration slope of image predictions; image performance by sex, age, grade or stage; the univariable TCGA HR of the 10-gene score; follow-up in TCGA and CPTAC; accrual dates; treatment after surgery.", "A dated specification; these are descriptive summaries of existing tables and predictions."],
        ["Treated cohorts for a predictive test (IMmotion151, IMmotion150, JAVELIN Renal 101)", "IMmotion151 is controlled access, and no application was made. Published supplements for other trials were not opened. A treatment interaction also needs the randomized arms.", "Approved access and a dated specification written before unblinding."],
        ["CPTAC tumor purity \\autocite{clark2019}", "cell.com returned HTTP 403; PMC article files returned a 1,817-byte HTML page; Europe PMC returned a 190-byte zip with an empty file. CPTAC partial correlations therefore lack purity. E-MTAB-1980 has no local purity table.", "A local copy of the Clark 2019 supplement."],
        ["MSigDB file downloads", "The download redirects to a login, and no registration was made. Hallmark came from the Enrichr library, and Buffa and Winter lists from public gene-set card pages.", "Download under the author's own account. If that route is not accepted, the Buffa and Winter scores drop; the primary score and limb labels do not depend on them."],
        ["Vuong 2026 SPP1 signature as published \\autocite{vuong2026}", "Table S5 returned a 1,817-byte HTML page, and the Europe PMC route a 297-byte XML error. A two-gene proxy from the main text was used, and it is not the published signature.", "A local copy of the supplement."],
        ["Full text of Raval 2005, Gordan 2007, Hu 2003 \\autocite{raval2005,gordan2007,hu2003hif}", "The retrievable record holds the abstract only.", "Library access."],
        ["TCGA RNA plate as a source of the global factor", "Expression-table barcodes stop at the 16-character sample field, and the aliquot behind each profile was not resolved.", "Resolve the aliquot from GDC metadata, then test plate."],
        ["Low tissue oxygen", "No oxygen, pimonidazole or tracer measure in any cohort. Fixed in advance as not currently testable.", "A prospective cohort with an oxygen or tracer measure."],
        ["HIF-1 against HIF-2 activity", "HIF1A protein detected in " + N("HIF1A protein detection", P["p8"], 'gene=="HIF1A"', "patients_detected", 0) + " of 110 CPTAC patients and EPAS1 in " + N("EPAS1 protein detection", P["p8"], 'gene=="EPAS1"', "patients_detected", 0) + " of 110. The E-MTAB-1980 HIF-alpha IHC field is positive in all 101. The retrieved text names 2 and 4 preferential genes.", "Targeted proteomics or IHC scoring."],
        ["BayesPrism or other deconvolution", "Not installed under the software limits of this study. NNLS failed its gate (benign PT Spearman " + J("NNLS benign PT Spearman", P["nnls"], "benign_pt_spearman") + " against the required 0.8).", "A dated specification and an install. Held-out validation is the limit, since the reference has 7 tumors and 3 donors."],
        ["Specimen ischemia", "The two GDC ischemia fields were empty on 1,055 primary tumor samples. The CPTAC clamp field was not analyzed, and recorded CPTAC ischemic times are in a supplement that could not be retrieved.", "Curated ischemia times; a local copy of the Clark 2019 supplement."],
        ["Attention-based MIL for hypoxia targets", "Not refit, by a decision made before results, to limit memory use. Mean-pooled ridge was used. Tile-cluster shares carried too little information to read: within-fold PT Spearman " + J("Tile-cluster within-fold PT rho", P["tile"], "pt_recovery_rho_mean_of_folds") + " against " + J("Mean-embedding within-fold PT rho", P["tile"], "pt_recovery_rho_mean_of_folds_mean_embedding") + " for mean embeddings.", "A dated specification and compute."],
        ["10,000-permutation MIL test", "Compute cost. Ten shuffled-label MIL runs on one repeat were done instead, and the ridge permutation P does not apply to MIL.", "A dated specification and compute."],
        ["Global factor in E-MTAB-1980 survival models", "Not specified: the post hoc model covered TCGA and CPTAC.", "A dated specification."],
        ["Cell-level or spatial immune claims", "No spatial data. Leukocyte fraction and CIBERSORT are bulk inferences, and the cell-source split rests on 7 patients.", "Spatial or single-cell data in larger cohorts."],
        ["Mediation, new subtypes, clustering", "Not run. No subtype is claimed.", "Independent evidence of a stable tumor class."],
        ["Further co-expression added-value test; FAO coordination exact test; coordination-timing and ligand-receptor reruns", "Triaged as unable to change a claim: contrasts at 7 against 3 are closed by the reference and depth results in Supplementary Table S10, and the rest are not in the main paper.", "Larger single-cell cohorts."],
        ["Discrete state stability; drug-vulnerability analysis; Braun 2020 as a fallback cohort", "Triaged as unable to change a claim: the paper claims no discrete states, no claim depends on cell-line drug data, and Braun 2020 was only the specified fallback, not needed once E-MTAB-1980 passed its gate.", "A new question and a dated specification."],
        ["Separate automated recomputation not reached", "Permutation nulls and q values, R-PC sets, bootstrap excess intervals, the pseudohypoxia and RNA-to-protein analyses, tile clusters, cell-source splits, Firth models, frozen TCGA transport, random-set HR distributions in CPTAC and E-MTAB-1980; for the population controls, the Firth, protein and correlation rows on labeled CPTAC tumors, the admixture elements in CPTAC subsets, and the random 10-gene percentiles. These rest on one code base and its tests.", "A second recomputation."],
        ["Replay reach", "One analysis directory was replayed and one MIL fold refit. Earlier run records hold no code hash, and the late-script check reads named scripts only, not imported libraries.", "A full rebuild from the versioned release."],
        ["Buffa without the restored gene", "No Buffa label was recomputed, since that needs new matched random sets. The reading fixed in advance returned material.", "New R-P sets."],
        ["Versioned public release", "No release exists. The public project repository does not contain these analyses and still has the earlier CPTAC linear-scale default.", "A tagged release with an archival identifier before submission."],
    ]
    return longtable("tab:S13", r"\textbf{Analyses not run or blocked, with the exact blocker.} None of these was executed unless the row says otherwise.", r">{\raggedright\arraybackslash}p{4.1cm}>{\raggedright\arraybackslash}p{7.2cm}>{\raggedright\arraybackslash}p{4.5cm}", "Item & Exact blocker & What would unblock it", rows(items))


# ------------------------------------------------------------------------------------------------- Prose values
def prose():
    q = lambda c, a: f'cohort=="{c}" and analysis=="{a}"'
    # conventions and dates
    for name, key in (("t_d02", "SD02"), ("t_d02a", "AD02"), ("t_d18", "D18"), ("t_d12", "D12"), ("t_d08", "D08"), ("t_d14", "D14"), ("t_s2a", "S2A"), ("t_s2b", "S2B"), ("t_s2c", "S2C"), ("t_s2d", "S2D"), ("t_s2e", "S2E"), ("t_s2f", "S2F"), ("t_s3", "S3"), ("t_s3a", "A3a"), ("t_s3b", "A3b"), ("t_s4", "S4"), ("t_as2b", "AS2B")):
        MT("File time of " + P[key].name, P[key], token=name)
    MT("File time of frozen nephron gene list", P["frozeng"], token="t_genes")
    MT("File time of first index gate output", P["gates"], token="t_gates")
    T("Image specification created", "10:01", P["spec"], '"created_utc": "2026-11-05T15:01:17', token="t_img")
    # index
    N("TCGA AUC", P["gates"], 'cohort=="TCGA"', "auc", token="auc_t")
    N("CPTAC AUC", P["gates"], 'cohort=="CPTAC"', "auc", token="auc_c")
    N("TCGA pooled normal over tumor", P["gates"], 'cohort=="TCGA"', "pooled_normal_over_tumor", 0, token="pool_t")
    N("CPTAC pooled normal over tumor", P["gates"], 'cohort=="CPTAC"', "pooled_normal_over_tumor", 0, token="pool_c")
    N("RMSE median, TCGA", P["gates"], 'cohort=="TCGA"', "rmse_median_positive_f", token="rm_t")
    N("RMSE pooled, TCGA", P["gates"], 'cohort=="TCGA"', "rmse_pooled_positive_f", token="rp_t")
    N("RMSE median, CPTAC", P["gates"], 'cohort=="CPTAC"', "rmse_median_positive_f", token="rm_c")
    N("RMSE pooled, CPTAC", P["gates"], 'cohort=="CPTAC"', "rmse_pooled_positive_f", token="rp_c")
    N("Subindex Spearman, TCGA", P["gates"], 'cohort=="TCGA"', "subindex_mean_spearman", token="si_t")
    N("Subindex Spearman, CPTAC", P["gates"], 'cohort=="CPTAC"', "subindex_mean_spearman", token="si_c")
    H("Spearman PT with index, TCGA", P["cond"], q("TCGA", "Spearman PT vs I_log"), ("estimate", "ci_lo", "ci_hi"), token="rho_t")
    H("Spearman PT with index, CPTAC", P["cond"], q("CPTAC", "Spearman PT vs I_log"), ("estimate", "ci_lo", "ci_hi"), token="rho_c")
    H("Spearman PT with index, E-MTAB-1980", P["idx3"], "n==99", ("spearman_pt_index", "rho_lo", "rho_hi"), token="rho_e")
    N("Log-HR attenuation, E-MTAB-1980", P["idx3"], "n==99", "attenuation", token="att_e")
    N("Cortical normals, TCGA", P["cond"], q("TCGA", "AMEND n cortical normals"), "estimate", 0, token="cort_t")
    N("Cortical normals, CPTAC", P["cond"], q("CPTAC", "AMEND n cortical normals"), "estimate", 0, token="cort_c")
    for c, k in (("TCGA", "t"), ("CPTAC", "c")):
        N(f"Upper bound of observed Spearman, {c}", P["det"], f'cohort=="{c}"', "observed_spearman_upper", token=f"det_up_{k}")
        N(f"Smallest added sigma detected, {c}", P["det"], f'cohort=="{c}"', "smallest_added_sigma_detected", token=f"det_s_{k}")
        N(f"Expected Spearman at that sigma, {c}", P["det"], f'cohort=="{c}"', "expected_spearman_there", token=f"det_e_{k}")
        N(f"Share of PT variance at that sigma, {c}", P["det"], f'cohort=="{c}"', "share_of_pt_variance_there", token=f"det_v_{k}")
        N(f"Implied Spearman if PT variance were all admixture, {c}", P["det"], f'cohort=="{c}"', "all_admixture_world_spearman_at_largest_sigma", token=f"det_w_{k}")
    N("Semi-synthetic Spearman at sigma 0.11, TCGA", P["semi"], 'cohort=="TCGA" and added_f_half_normal_sigma==0.11', "spearman_pt_index", token="semi_t")
    N("Semi-synthetic Spearman at sigma 0.11, CPTAC", P["semi"], 'cohort=="CPTAC" and added_f_half_normal_sigma==0.11', "spearman_pt_index", token="semi_c")
    N("Cortex-rich anchor, median share, TCGA", P["cond"], q("TCGA", "Attributable PT share, mean of genes, cortex_rich anchor, median tumor"), "estimate", token="a3_m")
    N("Cortex-rich anchor, 90th percentile share, TCGA", P["cond"], q("TCGA", "Attributable PT share, mean of genes, cortex_rich anchor, p90 tumor"), "estimate", token="a3_p")
    for token, c, a, label in (("sh_cr_t", "TCGA", "Share of tumors with attributable PT above 0.5, cortex_rich anchor", "cortex-rich, TCGA"), ("sh_md_t", "TCGA", "Share of tumors with attributable PT above 0.5, median anchor", "median anchor, TCGA"), ("sh_md_c", "CPTAC", "Share of tumors with attributable PT above 0.5, median anchor", "median anchor, CPTAC"), ("sh_cr_c", "CPTAC", "Share of tumors with attributable PT above 0.5, cortex_rich anchor", "cortex-rich, CPTAC")):
        v = float(row(P["cond"], q(c, a))["estimate"])
        C("Percent of tumors above an attributable share of 0.5, " + label, repr(v), f"{100 * v:.1f}", P["cond"], q(c, a) + " ; multiplied by 100", "estimate", token=token)
    T("Positive control cosine for E4, TCGA", "0.703", P["dt"], "simulated pure admixture reaches only 0.703 and 0.652", token="e4a")
    T("Positive control cosine for E4, CPTAC", "0.652", P["dt"], "simulated pure admixture reaches only 0.703 and 0.652", token="e4b")
    T("Conditional site-cluster interval for MIL", "0.410--0.539", P["rep03"], "site-cluster bootstrap CI (0.4103, 0.5390)", token="ci_mil")
    T("Date of the frozen RNA labels", "2 July 2026", P["labdef"], '"created_utc": "2026-07-02T02:51:46', token="dt_lab")
    T("Date of the first PT test in TCGA", "24 May 2026", P["rep04"], "| 2026-05-24 19:57 | **The PT module is defined from the single-cell network analysis", token="dt_pt")
    needle = "HR = 1.073  95% CI [0.952, 1.209]"
    T("Network score univariate HR", "1.073", P["survrep"], needle, token="ns_u")
    T("Network score univariate interval", "0.952--1.209", P["survrep"], needle, token="ns_ui")
    needle = "score HR = 1.250  95% CI [1.088, 1.435]"
    T("Network score adjusted HR", "1.250", P["survrep"], needle, token="ns_a")
    T("Network score adjusted interval", "1.088--1.435", P["survrep"], needle, token="ns_ai")
    needle = "mean = +0.0036  95% CI [-0.0152, +0.0135]"
    T("Network score gain", "+0.0036", P["survrep"], needle, token="ns_g")
    T("Network score gain interval", r"$-$0.0152 to 0.0135", P["survrep"], needle, token="ns_gi")
    needle = "pt_coord: 1.229 [1.072,1.409] p=0.0031"
    T("LIONESS coordination HR", "1.229", P["survfull"], needle, token="lc_h")
    T("LIONESS coordination interval", "1.072--1.409", P["survfull"], needle, token="lc_i")
    needle = "pt_coord: 0.870 [0.718,1.055] p=0.16"
    T("LIONESS coordination HR with PT mean", "0.870", P["survfull"], needle, token="lc_w")
    T("LIONESS interval with PT mean", "0.718--1.055", P["survfull"], needle, token="lc_wi")
    needle = "bootstrap OOB C-index gain mean +0.0001 [-0.0133,+0.0079]"
    T("LIONESS gain", "+0.0001", P["survfull"], needle, token="lc_g")
    T("LIONESS gain interval", r"$-$0.0133 to 0.0079", P["survfull"], needle, token="lc_gi")
    N("Saved panel normal mean, glycolysis", P["d19s"], 'module=="glycolysis"', "normal_mean", token="gl_n")
    N("Saved panel malignant mean, glycolysis", P["d19s"], 'module=="glycolysis"', "malignant_mean", token="gl_m")
    N("All expressed glycolysis genes", P["d19"], 'design=="all cells, full depth" and module=="glycolysis"', "genes", 0, token="gl_21")
    v = float(jget(P["benchj"], "benchmark_head/sensitivity"))
    C("Benchmark sensitivity in percent", repr(v), f"{100 * v:.1f}", P["benchj"], "benchmark_head/sensitivity ; multiplied by 100", token="b_pct")
    T("Cell-level rewired count", "798", P["patrep"], "**798/800** genes", token="c798")
    T("Slides in the encoder corpus", "58,359", P["rep07"], "PANCAN-XL: 58,359 WSIs", token="ph_s")
    T("TCGA slides in the encoder corpus", "29,502", P["rep07"], "TCGA 29,502 slides", token="ph_t")
    T("CPTAC slides in the encoder corpus", "6,193", P["rep07"], "CPTAC 6,193 slides", token="ph_c")
    N("MIL recovery without flagged tumors", P["flag"], 'result=="H1 MIL ensemble, restricted" and set=="B flagged excluded"', "estimate", token="fl_m")
    N("Ridge refit recovery without flagged tumors", P["flag"], 'result=="H1 ridge, complete refit in the set" and set=="B flagged excluded"', "estimate", token="fl_r")
    H("Delta C beyond PT, Hallmark Hypoxia, TCGA", P["surv"], 'cohort=="TCGA" and score=="hallmark_hypoxia"', ("dc_M2_M1", "dc_M2_M1_lo", "dc_M2_M1_hi"), 4, token="hx_dc")
    N("Hallmark HR given PT, CPTAC", P["surv"], 'cohort=="CPTAC" and score=="hallmark_hypoxia"', "score_m2_hr", token="hx_chr")
    # slide records
    H("PT HR base, percent normal TOP", P["cox2"], 'model=="percent normal TOP"', ("hr_base", "hr_base_lo", "hr_base_hi"), token="sl_b")
    H("PT HR adjusted, percent normal TOP", P["cox2"], 'model=="percent normal TOP"', ("hr_adjusted", "hr_adj_lo", "hr_adj_hi"), token="sl_a")
    N("Patients, percent normal TOP", P["cox2"], 'model=="percent normal TOP"', "n", 0, token="sl_n")
    # NNLS
    J("NNLS benign PT MAE", P["nnls"], "benign_pt_mae", token="nn_m")
    J("NNLS benign PT Spearman", P["nnls"], "benign_pt_spearman", token="nn_s")
    J("NNLS benign total Spearman", P["nnls"], "benign_total_spearman", token="nn_t")
    # single cell
    KV("Genes meeting the ambient rule", P["sc2"], "genes_passing_ambient_rule", 0, token="sc_8")
    N("Patients over threefold ambient, GATM", P["genes"], 'gene=="GATM"', "patients_over_3fold_ambient", 0, token="sc_g")
    N("Patients over threefold ambient, SLC34A1", P["genes"], 'gene=="SLC34A1"', "patients_over_3fold_ambient", 0, token="sc_s")
    KV("Malignant score minimum", P["sc2"], "malignant_score_min", token="sc_min")
    KV("Malignant score maximum", P["sc2"], "malignant_score_max", plus=True, token="sc_max")
    KV("Benign score minimum", P["sc2"], "benign_score_min", token="sc_bmin")
    KV("Benign score maximum", P["sc2"], "benign_score_max", token="sc_bmax")
    KV("Share of cell variance between patients", P["sc2"], "share_cell_variance_between_patients", token="sc_var")
    N("Single-cell to bulk Spearman, TCGA", P["scb"], 'cohort=="TCGA"', "spearman_sc_ratio_vs_bulk_ratio", 2, token="sc_bt")
    N("Single-cell to bulk Spearman, CPTAC", P["scb"], 'cohort=="CPTAC"', "spearman_sc_ratio_vs_bulk_ratio", 2, token="sc_bc")
    # normals
    N("Adjacent normal median PT, TCGA", P["claims"], 'claim_id=="M.normal_median.TCGA"', "value", token="nm_t")
    N("Adjacent normal median PT, CPTAC", P["claims"], 'claim_id=="M.normal_median.CPTAC"', "value", token="nm_c")
    N("Normal median minus tumor mean in tumor SD, TCGA", P["claims"], 'claim_id=="M.normal_shift_sd.TCGA"', "value", 2, token="ns_t")
    N("Normal median minus tumor mean in tumor SD, CPTAC", P["claims"], 'claim_id=="M.normal_shift_sd.CPTAC"', "value", 2, token="ns_c")
    # survival prose
    H("PT HR, E-MTAB-1980", P["surv3"], 'cohort=="E-MTAB-1980" and score=="PT 10 genes" and method=="Cox unpenalized"', token="hr_e")
    H("PT HR, CPTAC", P["surv3"], 'cohort=="CPTAC" and score=="PT 10 genes" and method=="Cox unpenalized"', token="hr_c")
    H("Distal HR, E-MTAB-1980", P["surv3"], 'cohort=="E-MTAB-1980" and score=="Distal comparator" and method=="Cox unpenalized"', token="di_e")
    H("Distal HR, CPTAC", P["surv3"], 'cohort=="CPTAC" and score=="Distal comparator"', token="di_c")
    H("Pooled PT", P["pooled"], 'score=="PT 10 genes" and method=="REML"', ("estimate", "lo_hk_trunc", "hi_hk_trunc"), token="pool_pt")
    H("Pooled PT prediction interval", P["pooled"], 'score=="PT 10 genes" and method=="REML"', ("estimate", "pi_lo", "pi_hi"), token="pool_pi")
    J("PT percentile, E-MTAB-1980", P["rand3"], "pt_percentile", 2, token="pct_e")
    J("Q between E-MTAB-1980 and TCGA", P["dec3"], "q_vs_tcga_p", token="q3p")
    J("TCGA HR same form", P["dec3"], "tcga_hr_same_form", token="tcga_same")
    N("Khalil TMS HR, E-MTAB-1980 stage-adjusted", P["khalil"], 'quantity=="TMS HR per SD in E-MTAB-1980 stage-adjusted"', "value", 2, token="kh_e")
    H("DSS HR", P["endp"], 'endpoint=="DSS CDR" and model=="M3 covariates"', token="dss")
    H("PFI HR", P["endp"], 'endpoint=="PFI CDR" and model=="M3 covariates"', token="pfi")
    H("CPTAC HR without flagged", P["flag"], 'result=="CPTAC PT HR, 4 covariates" and set=="B flagged excluded"', ("estimate", "lo", "hi"), token="hr_c_nf")
    N("TCGA PT HR without flagged", P["flag"], 'result=="TCGA PT HR, M3 covariates" and set=="B flagged excluded"', "estimate", token="hr_t_nf")
    H("TCGA PT HR given G", P["p9"], 'cohort=="TCGA" and model=="with G"', token="hr_g")
    N("TCGA PT HR given renormalized G", P["p9"], 'cohort=="TCGA" and model=="with renormalized G"', "HR", token="hr_gr")
    # image design
    T("Fold rows", "2,550", P["rep03"], "2550 rows = 510 patients x 5 repeats", token="fold_rows")
    J("Sampled fraction minimum", P["tiles"], "fraction_min", 3, token="fr_min")
    J("Sampled fraction maximum", P["tiles"], "fraction_max", 3, token="fr_max")
    J("Spearman sampled fraction and absolute residual", P["tiles"], "spearman_fraction_vs_abs_residual", 3, token="fr_r")
    J("Mean fold rho transductive", P["std"], "mean_fold_rho_transductive", 4, token="sd_a")
    J("Mean fold rho fold safe", P["std"], "mean_fold_rho_fold_safe", 4, token="sd_b")
    J("Excluded patients", P["sel"], "excluded", 0, token="ex_n")
    J("Excluded patients at site CW", P["sel"], "excluded_sites/CW", 0, token="ex_cw")
    J("Mann-Whitney P for excluded patients", P["sel"], "mwu_p", 2, token="ex_p")
    J("Ridge fast solver Pearson with saved", P["ridge"], "equivalence/pearson_with_saved", 7, token="rd_p")
    J("Ridge fast solver max difference", P["ridge"], "equivalence/max_abs_diff", 4, token="rd_d")
    J("Seed range minimum", P["milsum"], "ensemble_rho_min", token="sd_lo")
    J("Seed range maximum", P["milsum"], "ensemble_rho_max", token="sd_hi")
    J("Partition mean", P["ridge"], "random_partition/rho_mean", token="pa_m")
    J("Partition 2.5th percentile", P["ridge"], "random_partition/q025", token="pa_lo")
    J("Partition 97.5th percentile", P["ridge"], "random_partition/q975", token="pa_hi")
    J("Refit median", P["ridge"], "site_bootstrap_refit/rho_median", token="rf_m")
    J("Refit 2.5th percentile", P["ridge"], "site_bootstrap_refit/q025", token="rf_lo")
    J("Refit 97.5th percentile", P["ridge"], "site_bootstrap_refit/q975", token="rf_hi")
    N("All-patient null mean", P["null"], 'permutation=="all" and statistic=="ensemble of 5 repeats"', "null_mean", token="nl_m")
    N("All-patient null SD", P["null"], 'permutation=="all" and statistic=="ensemble of 5 repeats"', "null_sd", token="nl_s")
    N("All-patient null maximum", P["null"], 'permutation=="all" and statistic=="ensemble of 5 repeats"', "max", token="nl_x")
    N("Within-site null mean", P["null"], 'permutation=="within_site" and statistic=="ensemble of 5 repeats"', "null_mean", token="nw_m")
    N("Within-site null maximum", P["null"], 'permutation=="within_site" and statistic=="ensemble of 5 repeats"', "max", token="nw_x")
    N("Empirical P", P["null"], 'permutation=="all" and statistic=="ensemble of 5 repeats"', "p_empirical", 4, token="nl_p")
    J("MIL shuffled minimum", P["milsum"], "permutation_rho_min", token="ms_lo")
    J("MIL shuffled maximum", P["milsum"], "permutation_rho_max", token="ms_hi")
    # recovery of other targets
    N("Direct recovery IMmotion150 angiogenesis", P["morph"], 'score=="immotion_angio"', "direct_recovery_rho", token="ra_d")
    H("T2 IMmotion150 angiogenesis", P["morph"], 'score=="immotion_angio"', ("T2", "T2_lo", "T2_hi"), token="ra_t")
    N("Ridge recovery PT", P["reco"], 'target=="pt"', "rho_recovery", token="rc_pt")
    N("Ridge recovery EMT", P["reco"], 'target=="emt"', "rho_recovery", token="rc_emt")
    N("Ridge recovery VEGF", P["reco"], 'target=="vegf"', "rho_recovery", token="rc_vegf")
    N("Ridge recovery FAO", P["reco"], 'target=="fao"', "rho_recovery", token="rc_fao")
    N("Ridge recovery HIF", P["reco"], 'target=="hif"', "rho_recovery", token="rc_hif")
    N("Ridge recovery myeloid", P["reco"], 'target=="myeloid"', "rho_recovery", token="rc_mye")
    # coupling
    N("PT-FAO RNA r", P["cp"], 'pair=="pt~fao"', "rna_r", token="cp_r")
    H("PT-FAO independent ridge r, with the paired difference from RNA", P["cp"], 'pair=="pt~fao"', ("ridge_independent_r", "difference_lo", "difference_hi"), token="cp_i")
    N("PT-FAO independent MIL r", P["heads"], 'head=="fao"', "independent_mil_r_with_pt", token="cp_m")
    N("PT-FAO calibration prediction", P["cp"], 'pair=="pt~fao"', "calibration_predicted_image_r", token="cp_c")
    N("PT-shuffled FAO independent ridge r", P["cp"], 'pair=="pt~fao_shuffled"', "ridge_independent_r", token="cp_sr")
    N("PT-shuffled FAO independent MIL r", P["heads"], 'head=="faoshuffled"', "independent_mil_r_with_pt", token="cp_sm")
    N("Ridge recovery of shuffled FAO", P["reco"], 'target=="fao_shuffled"', "rho_recovery", token="cp_rr")
    N("MIL recovery of shuffled FAO", P["heads"], 'head=="faoshuffled"', "recovery_rho", token="cp_rm")
    J("Calibration slope", P["d12"], "calibration_slope", 2, token="cp_slope")
    J("Calibration intercept", P["d12"], "calibration_intercept", 2, token="cp_int")
    J("Median absolute image r, control pairs", P["d12"], "uncoupled_median_abs_image_r", token="cp_ctl")
    J("Number of control pairs", P["d12"], "n_uncoupled_pairs", 0, token="cp_n")
    # composition
    J("Slides classified", P["tex"], "slides_classified", 0, token="ts_n")
    J("Slides with at least 20 percent normal", P["tex"], "slides_ge20pct_normal", 0, token="ts_20")
    J("Maximum normal share", P["tex"], "max_normal_share", token="ts_max")
    H("Normal share with MIL image PT", P["texc"], 'pair=="normal share vs MIL image PT"', ("rho", "lo", "hi"), token="ts_rho")
    J("Slide sites", P["tex"], "sites", 0, token="ts_sites")
    # delta C
    H("Delta C, image beyond RNA", P["dcon"], 'contrast=="image PT beyond RNA PT (primary H2 contrast)"', ("delta_c_oob_mean", "ci_lo", "ci_hi"), 4, token="dc_ib", plus=True)
    H("Delta C, whole sites out of bag", P["dsite"], 'contrast=="image PT beyond RNA PT"', ("delta_c_mean", "ci_lo", "ci_hi"), 4, token="dc_s", plus=True)
    H("Delta C, ridge refit in site bootstraps", P["duncond"], 'contrast=="ridge image PT beyond RNA PT"', ("delta_c_mean", "ci_lo", "ci_hi"), 4, token="dc_u", plus=True)
    N("Usable site bootstraps", P["duncond"], 'contrast=="ridge image PT beyond RNA PT"', "resamples", 0, token="dc_un")
    # correlations and G
    N("Coherence of random genes, TCGA", P["calib"], 'cohort=="TCGA" and score=="hallmark_hypoxia"', "coherence_RE_median", token="coh_t")
    N("Coherence of random genes, CPTAC", P["calib"], 'cohort=="CPTAC" and score=="hallmark_hypoxia"', "coherence_RE_median", token="coh_c")
    N("Coherence of random genes, E-MTAB-1980", P["calib"], 'cohort=="E-MTAB-1980" and score=="hallmark_hypoxia"', "coherence_RE_median", token="coh_e")
    J("Coherence original, TCGA", P["p1"], "TCGA/coherence_original", token="cr_t0")
    J("Coherence renormalized, TCGA", P["p1"], "TCGA/coherence_after_renormalizing", token="cr_t1")
    J("Coherence original, CPTAC", P["p1"], "CPTAC/coherence_original", token="cr_c0")
    J("Coherence renormalized, CPTAC", P["p1"], "CPTAC/coherence_after_renormalizing", token="cr_c1")
    J("r of PT with G, TCGA", P["p1"], "TCGA/r_PT_G", token="pg_t")
    J("r of PT with G, CPTAC", P["p1"], "CPTAC/r_PT_G", token="pg_c")
    N("Spearman of G with top-100 TPM share, TCGA", P["p1c"], 'cohort=="TCGA" and measure=="share of TPM in the top 100 genes"', "spearman_with_G", token="gt_t")
    N("Spearman of G with top-100 TPM share, CPTAC", P["p1c"], 'cohort=="CPTAC" and measure=="share of TPM in the top 100 genes"', "spearman_with_G", token="gt_c")
    J("Variance of G explained by site", P["p1"], "TCGA/r2_G_on_TSS", token="g_site")
    J("Malignant-cell patients with positive excess", P["mal"], "positive_excess", 0, token="mc_6")
    J("Malignant-cell sign test P", P["mal"], "sign_test_p", token="mc_p")
    J("Malignant-cell median excess", P["mal"], "median_excess", token="mc_x")
    J("Malignant-cell between-patient Spearman", P["mal"], "between_patient_spearman_pt_fao", token="mc_b")
    N("HIF percentile in size-only sets, TCGA", P["rref"], 'cohort=="TCGA" and axis=="hif_target"', "percentile", 2, token="so_t")
    N("HIF percentile in size-only sets, CPTAC", P["rref"], 'cohort=="CPTAC" and axis=="hif_target"', "percentile", 2, token="so_c")
    N("HIF r, TCGA", P["calib"], 'cohort=="TCGA" and score=="hif_target"', "r", token="hif_t")
    N("HIF r, CPTAC", P["calib"], 'cohort=="CPTAC" and score=="hif_target"', "r", token="hif_c")
    N("HIF percentile R-E, TCGA", P["calib"], 'cohort=="TCGA" and score=="hif_target"', "percentile_RE", 2, token="re_t")
    N("HIF percentile R-E, CPTAC", P["calib"], 'cohort=="CPTAC" and score=="hif_target"', "percentile_RE", 2, token="re_c")
    H("Protein PT with HIF targets", P["protS"], 'score=="hif_target"', ("r_pt_protein", "lo_pt", "hi_pt"), token="pr_h")
    N("HIF r without flagged, TCGA", P["gate"], 'cohort=="TCGA" and score=="hif_target" and set=="flagged excluded"', "r_pt", token="hf_t")
    N("HIF r without flagged, CPTAC", P["gate"], 'cohort=="CPTAC" and score=="hif_target" and set=="flagged excluded"', "r_pt", token="hf_c")
    N("Protein RNA agreement, HIF", P["protS"], 'score=="hif_target"', "r_rna_protein", token="pr_r")
    N("FAO E-MTAB-1980", P["axes3"], 'axis=="FAO"', "r", token="fao_e")
    N("Myeloid E-MTAB-1980", P["axes3"], 'axis=="myeloid inflammation"', "r", token="mye_e")
    # site
    H("MIL random-effects mean", P["meta"], 'analysis=="mil rho, sites with at least 20 patients" and method=="REML"', ("estimate", "lo_hk_trunc", "hi_hk_trunc"), token="m_m")
    H("MIL prediction interval", P["meta"], 'analysis=="mil rho, sites with at least 20 patients" and method=="REML"', ("estimate", "pi_lo", "pi_hi"), token="m_p")
    H("Ridge random-effects mean", P["meta"], 'analysis=="ridge rho, sites with at least 20 patients" and method=="REML"', ("estimate", "lo_hk_trunc", "hi_hk_trunc"), token="r_m")
    H("Ridge prediction interval", P["meta"], 'analysis=="ridge rho, sites with at least 20 patients" and method=="REML"', ("estimate", "pi_lo", "pi_hi"), token="r_p")
    H("Site HR", P["meta"], 'analysis=="PT HR with fixed clinical linear predictor (primary)" and method=="REML"', ("estimate", "lo_hk_trunc", "hi_hk_trunc"), token="h_m")
    H("Site HR prediction interval", P["meta"], 'analysis=="PT HR with fixed clinical linear predictor (primary)" and method=="REML"', ("estimate", "pi_lo", "pi_hi"), token="h_p")
    H("Covariates-free site HR", P["meta"], 'analysis=="PT HR, all covariates free, at least 15 deaths" and method=="REML"', ("estimate", "lo_hk_trunc", "hi_hk_trunc"), token="f_m")
    N("Covariates-free I squared", P["meta"], 'analysis=="PT HR, all covariates free, at least 15 deaths" and method=="REML"', "I2_q", token="f_i")
    N("MIL I squared", P["meta"], 'analysis=="mil rho, sites with at least 20 patients" and method=="REML"', "I2_q", 0, token="m_i")
    N("Ridge I squared", P["meta"], 'analysis=="ridge rho, sites with at least 20 patients" and method=="REML"', "I2_q", token="r_i")
    N("Site HR I squared", P["meta"], 'analysis=="PT HR with fixed clinical linear predictor (primary)" and method=="REML"', "I2_q", token="h_i")
    N("HR at site CZ, all covariates free", P["sitefull"], 'site=="CZ"', "HR", token="cz_hr")
    N("Deaths at site CZ", P["sitefull"], 'site=="CZ"', "deaths", 0, token="cz_d")
    # flag
    J("Swap: CA9 in tumor-labelled sample", P["swap"], "tpm_01A/CA9", 1, token="sw_a")
    J("Swap: NDUFA4L2 in tumor-labelled sample", P["swap"], "tpm_01A/NDUFA4L2", 1, token="sw_b")
    J("Swap: UMOD in tumor-labelled sample", P["swap"], "tpm_01A/UMOD", 0, token="sw_c")
    J("Swap: CA9 in normal-labelled sample", P["swap"], "tpm_11A/CA9", 0, token="sw_d")
    J("Swap: NDUFA4L2 in normal-labelled sample", P["swap"], "tpm_11A/NDUFA4L2", 0, token="sw_e")
    # hypoxia prose
    N("Partial r, Hallmark with myeloid, TCGA", P["imm"], 'cohort=="TCGA" and score=="hallmark_hypoxia" and outcome=="myeloid_inflammation"', "partial_r", token="hx_t")
    N("Partial r, Hallmark with myeloid, CPTAC", P["imm"], 'cohort=="CPTAC" and score=="hallmark_hypoxia" and outcome=="myeloid_inflammation"', "partial_r", token="hx_c")
    N("Partial r, Hallmark with myeloid, E-MTAB-1980", P["imm"], 'cohort=="E-MTAB-1980" and score=="hallmark_hypoxia" and outcome=="myeloid_inflammation"', "partial_r", token="hx_e")
    N("T2", P["morph"], 'score=="hallmark_hypoxia"', "T2", token="hx_t2")
    N("r of Hallmark with G, TCGA", P["calib"], 'cohort=="TCGA" and score=="hallmark_hypoxia"', "r_score_G", token="hx_g")
    N("Necrosis partial Spearman, TCGA", P["necro"], 'cohort=="TCGA" and score=="hallmark_hypoxia" and measure=="vial mean percent necrosis"', "partial_r", token="ne_t")
    N("Necrosis partial r, CPTAC", P["necro"], 'cohort=="CPTAC" and score=="hallmark_hypoxia" and measure=="tumor necrosis field"', "partial_r", token="ne_c")
    N("Necrosis R-P upper, CPTAC", P["necro"], 'cohort=="CPTAC" and score=="hallmark_hypoxia" and measure=="tumor necrosis field"', "RP_q975", token="ne_q")
    # co-expression prose
    T("First PT test univariate", "0.656", P["bulkrep"], "univariate:        HR=0.656 [0.576,0.748]", token="ft_u")
    T("First PT test univariate interval", "0.576--0.748", P["bulkrep"], "univariate:        HR=0.656 [0.576,0.748]", token="ft_ui")
    T("First PT test adjusted", "0.644", P["bulkrep"], "+ clinical + purity:  HR=0.644 [0.554,0.749]", token="ft_a")
    T("First PT test adjusted interval", "0.554--0.749", P["bulkrep"], "+ clinical + purity:  HR=0.644 [0.554,0.749]", token="ft_ai")
    T("Survival patients in first PT test", "529", P["bulkrep"], "patients with survival data: 529, events: 173", token="ft_n")
    T("Deaths in first PT test", "173", P["bulkrep"], "patients with survival data: 529, events: 173", token="ft_e")
    J("Label definitions created", P["labdef"], "n_patients", 0, token="ld_n")
    C("Genes in the bulk contrast panel", "1200", "1,200", P["cc"], 'contrast=="grade"', "genes", token="panel_n")
    J("Benchmark sensitivity", P["benchj"], "benchmark_head/sensitivity", token="b_sens")
    T("Earlier-version sensitivity", "0.333", P["rep03"], "sensitivity 0.3333", token="b_old")
    N("Planted genes recovered at 1 percent, mean", P["d01p"], "planted_fraction==0.01", "recovered_mean", 1, token="pl1")
    N("Planted genes at 1 percent", P["d01p"], "planted_fraction==0.01", "planted", 0, token="pl1n")
    N("Planted genes recovered at 50 percent, mean", P["d01p"], "planted_fraction==0.5", "recovered_mean", 1, token="pl5")
    N("Planted genes at 50 percent", P["d01p"], "planted_fraction==0.5", "planted", 0, token="pl5n")
    N("False calls at 10 percent planted", P["d01p"], "planted_fraction==0.1", "false_calls_mean", 1, token="plf1")
    N("False calls at 25 percent planted", P["d01p"], "planted_fraction==0.25", "false_calls_mean", 1, token="plf2")
    for e, k in (("V0", "v0"), ("V1", "v1"), ("V2", "v2"), ("V3", "v3"), ("V4", "v4")):
        N(f"Per-gene count {e}", P["d01"], f'estimator.str.startswith("{e} ")', "rewired_q10", 0, token=k)
        N(f"Correlation of gene mean rewiring, {e}", P["d01"], f'estimator.str.startswith("{e} ")', "r_gene_mean_rewiring_malignant_vs_normal", 2, token=k + "r")
    N("Mean rewiring malignant, V4", P["d01"], 'estimator.str.startswith("V4 ")', "mean_rewiring_malignant", 2, token="v4m")
    N("Mean rewiring normal, V4", P["d01"], 'estimator.str.startswith("V4 ")', "mean_rewiring_normal", 2, token="v4n")
    N("Units above all normal, V4", P["d01"], 'estimator.str.startswith("V4 ")', "units_malignant_above_all_normal", 0, token="v4u")
    N("Original panel-split fraction, naive", P["d01s"], 'design=="naive"', "original_fraction", 3, token="ps_n")
    N("Original panel-split fraction, split", P["d01s"], 'design=="selection/inference split"', "original_fraction", 3, token="ps_s")
    N("Leave-self-out panel-split fraction", P["d01s"], 'design=="naive"', "leave_self_out_fraction", 0, token="ps_l")
    N("Partitions with at least the observed V3 count", P["d01n"], 'estimator=="V3"', "partitions_with_at_least_observed", 0, token="pn_o")
    N("Partitions", P["d01n"], 'estimator=="V3"', "partitions", 0, token="pn_n")
    T("Glycolysis P at floor", "0.0083", P["patrep"], "| glycolysis | 10 | 0.082 (0.064, 0.066, 0.116) | 0.236 (0.305, 0.208, 0.180, 0.117, 0.422, 0.223, 0.196) | 7/7 | 0.0083", token="gl_p")
    T("Glycolysis with equal cell numbers", "0.0125", P["rep03"], "median exact p 0.0125", token="gl_cc")
    T("Mean UMI, normal donors", "1,945 and 2,709", P["rep03"], "normal donors mean UMI 1945 and 2709", token="um_n")
    T("Mean UMI, malignant range", "4,532 to 17,491", P["rep03"], "malignant 4532 to 17491", token="um_m")
    T("Mean UMI, SS_2022 normal", "7,152", P["rep03"], "SS_2022 normal is 7152", token="um_s")
    T("Floor of mean absolute correlation", "0.058", P["d19f"], "Mean |r| of independent normal genes at 190 cells, 30 genes: 0.0578", token="floor_r")
    # reproducibility
    C("Exact matches in independent recomputation", "18", "18", P["cmp"], 'count of rows with match=="exact"', "match", token="ic_x")
    C("Comparisons in independent recomputation", str(len(table(P["cmp"]))), str(len(table(P["cmp"]))), P["cmp"], "count of rows", token="ic_n")
    J("Columns compared in replay", P["replay"], "columns_compared", 0, token="rp_n")
    J("Columns within tolerance in replay", P["replay"], "columns_within_tolerance", 0, token="rp_w")
    T("Exact MIL fold refit", "0.0", P["rep13"], "maximum absolute difference of 0.0", token="mil_rf")
    for pkg in ("numpy", "scipy", "pandas", "scikit-learn", "statsmodels", "lifelines", "torch", "matplotlib"):
        v = jget(P["env"], "packages/" + pkg)
        token = "pk_" + pkg.replace("-", "")
        TOK[token] = dict(display=v, claims=[_claim("Package version " + pkg, v, P["env"], "packages/" + pkg, "", v)])
    v = jget(P["env"], "python")
    TOK["pk_python"] = dict(display=v, claims=[_claim("Python version", v, P["env"], "python", "", v)])
    T("R version for cross-check", "4.6.1", P["rep13"], r"\code{4.6.1}", token="pk_r")
    T("Sex gate", "101 of 101", P["ledger"], "Sex gate 101/101", token="sexg")
    J("Median follow-up among living patients", P["desc3"], "median_followup_alive_months", 0, token="fu")
    J("AUC of PT for ccA", P["desc3"], "auc_pt_ccA", token="ca")


def subset_cell(cohort, col):
    t = _tumor(cohort)
    s = t[t[col] > 0.5]
    tag = col + "_" + cohort
    return C(f"Tumors above 0.5, {col}, {cohort}", len(s), str(len(s)), P["tt" + cohort], f"{col}>0.5, count", col, token="rv_n_" + tag) + "; " + C(f"Of those, lowest PT tertile, {col}, {cohort}", int((s.ter == "low").sum()), str(int((s.ter == "low").sum())), P["tt" + cohort], f"{col}>0.5 and pt in lowest tertile of all tumors by rank, count", "pt", token="rv_l_" + tag) + "; " + C(f"Of those, flagged, {col}, {cohort}", int(s.flag.sum()), str(int(s.flag.sum())), P["tt" + cohort], f"{col}>0.5 and flag_non_ccrcc_phenotype, count", "flag_non_ccrcc_phenotype", token="rv_f_" + tag)


def _tumor(cohort):
    t = pd.read_csv(P["tt" + cohort], index_col=0)
    t["flag"] = t.flag_non_ccrcc_phenotype.astype(bool)
    t["ter"] = pd.cut(t.pt.rank(method="first", pct=True), [0, 1 / 3, 2 / 3, 1], labels=["low", "mid", "high"])
    return t


def revision_tokens():
    """Values added at revision. Counts and donor means read from saved tables; no model is fitted."""
    import numpy as np
    clin = pd.read_csv(P["clin"])
    non = clin[clin.histologic_type.str.startswith("non")].Patient_ID.tolist()
    C("CPTAC tumors labeled clear-cell", int(len(clin) - len(non)), str(len(clin) - len(non)), P["clin"], "histologic_type startswith Clear, count", "histologic_type", token="rv_cc")
    C("CPTAC tumors annotated non-clear-cell", len(non), str(len(non)), P["clin"], "histologic_type startswith non, count", "histologic_type", token="rv_nc")
    tc = _tumor("CPTAC")
    tc2 = tc.dropna(subset=["age", "sex_male", "grade_high", "stage_high", "os_time", "os_event"])
    tc2 = tc2[tc2.os_time > 0]
    nd = int(tc2[tc2.index.isin(non)].os_event.sum())
    C("Deaths among the annotated tumors in the survival model", nd, str(nd), P["ttCPTAC"], "os_event sum among annotated, complete cases", "os_event", token="rv_nd")
    ov = int(tc[tc.flag].index.isin(non).sum())
    C("Flagged CPTAC tumors with the source annotation", ov, ["Zero", "One", "Two", "Three", "Four", "Five", "six"][ov], P["ttCPTAC"], "flag_non_ccrcc_phenotype and annotated, count", "flag_non_ccrcc_phenotype", token="rv_ov")
    tt = _tumor("TCGA")
    for tag, col in (("m", "attr_share_median"), ("c", "attr_share_cortex_rich")):
        v = float(tt[tt[col] > 0.5].purity_absolute.median())
        C(f"Median ABSOLUTE of tumors above 0.5, {col}", v, f"{v:.3f}", P["ttTCGA"], f"{col}>0.5, median", "purity_absolute", token="rv_ab_" + tag)
    v = float(tt.purity_absolute.median())
    C("Median ABSOLUTE, cohort", v, f"{v:.3f}", P["ttTCGA"], "median", "purity_absolute", token="rv_ab_all")
    fg = pd.read_csv(RES / "d02a_nephron_index" / "sample_flags.csv")
    fg = fg[fg.label == "tumor"]
    C("CA9 maximum among flagged tumors", float(fg.CA9.max()), f"{fg.CA9.max():.1f}", RES / "d02a_nephron_index" / "sample_flags.csv", "label==tumor, max", "CA9", token="rv_ca9")
    C("NDUFA4L2 maximum among flagged tumors", float(fg.NDUFA4L2.max()), f"{fg.NDUFA4L2.max():.1f}", RES / "d02a_nephron_index" / "sample_flags.csv", "label==tumor, max", "NDUFA4L2", token="rv_ndu")
    N("Event rate, flagged", P["flagsum"], 'metric=="event rate"', "flagged", token="rv_er_f")
    N("Event rate, unflagged", P["flagsum"], 'metric=="event rate"', "unflagged", token="rv_er_u")
    H("Adjusted HR, flagged against unflagged", P["flagsum"], 'metric=="adjusted HR flagged vs unflagged"', ("flagged", "lo", "hi"), 2, token="rv_hrf")
    # Single-cell donor means
    z = np.load(RES / "d02_scrna_tables" / "pseudobulk_cp10k.npz", allow_pickle=True)
    meta = pd.read_csv(RES / "d02_scrna_tables" / "pseudobulk_meta.csv")
    X = pd.DataFrame(z["mean_cp10k"], index=z["groups"], columns=z["genes"])
    pb = RES / "d02_scrna_tables" / "pseudobulk_cp10k.npz"

    def means(ds):
        m = meta[(meta.dataset == ds) & (meta.cells >= 20)]
        return X.loc[m.group].groupby(m.anno.values).mean()

    Nm, Tm = means("normal"), means("ccRCC")
    for gene in ("GATM", "GLYAT", "MIOX", "PCK1", "ALDOB", "SLC34A1"):
        for ref, tag in (("PT-A", "a"), ("PT-B", "b")):
            v = float(Tm.loc["Tumor", gene] / Nm.loc[ref, gene])
            C(f"{gene} tumor to {ref}, donor means", v, f"{v:.3f}", pb, f"mean_cp10k, cells>=20, donor mean, Tumor over {ref}", gene, token=f"rv_r_{gene.lower()}_{tag}")
    for ref, tag, frame in (("PT-A", "a", Nm), ("PT-B", "b", Nm), ("Tumor", "t", Tm)):
        v = float(frame.loc[ref, "VCAM1"])
        C(f"VCAM1, {ref}", v, f"{v:.2f}", pb, f"mean_cp10k, cells>=20, donor mean, {ref}", "VCAM1", token="rv_v_" + tag)
    for gene, tag in (("SPP1", "sp"), ("CCL2", "cc"), ("IL1B", "il"), ("CXCL2", "cx")):
        for ref, s in (("Tumor", "t"), ("Macro", "m")):
            v = float(Tm.loc[ref, gene])
            C(f"{gene}, ccRCC samples, {ref}", v, f"{v:.2f}", pb, f"ccRCC, cells>=20, donor mean, {ref}", gene, token=f"rv_{tag}_{s}")
    for gene, tag in (("ACADM", "ac"), ("EHHADH", "eh"), ("ACADVL", "av")):
        C(f"{gene}, PT-A", float(Nm.loc["PT-A", gene]), f"{Nm.loc['PT-A', gene]:.2f}", pb, "normal, cells>=20, donor mean, PT-A", gene, token=f"rv_{tag}_a")
        C(f"{gene}, Tumor", float(Tm.loc["Tumor", gene]), f"{Tm.loc['Tumor', gene]:.2f}", pb, "ccRCC, cells>=20, donor mean, Tumor", gene, token=f"rv_{tag}_t")
    # Distal comparator composition
    raw = (RES / "d14_pt_definitions" / "raw_enrichr" / "PanglaoDB_Augmented_2021.txt").read_text().splitlines()
    genes = [g.split(",")[0] for g in next(x for x in raw if x.startswith("Distal Tubule Cells")).split("\t")[2:] if g]
    assert len(genes) == 137
    pres = [g for g in genes if g in Nm.columns]
    top = Nm[pres].idxmax()
    cls = {"DCT": "d", "CNT": "d", "PT-A": "p", "PT-B": "p", "PT-C": "p", "tAL": "l", "DL": "l", "TAL": "l", "PC": "i", "IC-A": "i", "IC-PC": "i"}
    groups = top.map(lambda a: cls.get(a, "o"))
    counts = groups.value_counts()
    sel = "PanglaoDB Distal Tubule Cells genes, highest donor-mean cell type among normal types with cells>=20"
    for key, tag, label in (("d", "rv_dct", "DCT or CNT"), ("p", "rv_ptt", "PT state"), ("l", "rv_lim", "thin limb or TAL"), ("i", "rv_ic", "principal or intercalated"), ("o", "rv_oth", "other cell types")):
        C(f"Comparator genes highest in {label}", int(counts[key]), str(int(counts[key])), pb, sel, "mean_cp10k", token=tag)
    C("Comparator genes not in the single-cell table", len(genes) - len(pres), str(len(genes) - len(pres)), pb, "PanglaoDB genes not in genes array, count", "genes", token="rv_abs")
    expr = Nm[pres].max() >= 1
    C("Comparator genes reaching 1 CP10K", int(expr.sum()), str(int(expr.sum())), pb, sel + ", max>=1, count", "mean_cp10k", token="rv_1cp")
    C("Of those, highest in a PT state", int((groups[expr] == "p").sum()), str(int((groups[expr] == "p").sum())), pb, sel + ", max>=1 and PT top, count", "mean_cp10k", token="rv_1pt")
    idx = [g for v in json.loads(P["frozeng"].read_text())["genes"].values() for g in v]
    C("Comparator genes shared with the nephron index", len(set(genes) & set(idx)), str(len(set(genes) & set(idx))), P["frozeng"], "intersection with PanglaoDB Distal Tubule Cells", "genes", token="rv_shr")
    q = lambda c, a: f'cohort=="{c}" and analysis=="{a}"'
    H("Index HR without PT, TCGA", P["cond"], q("TCGA", "HR I_log adjusted, without PT"), ("estimate", "ci_lo", "ci_hi"), token="rv_ix_t")
    H("Index HR without PT, CPTAC", P["cond"], q("CPTAC", "HR I_log adjusted, without PT"), ("estimate", "ci_lo", "ci_hi"), token="rv_ix_c")
    # FAO
    N("R-E upper limit, VEGF ligand score, TCGA", P["calib"], 'cohort=="TCGA" and score=="vegf_ligand_hypoxia"', "RE_q975", token="rv_rq_t")
    N("R-E upper limit, VEGF ligand score, CPTAC", P["calib"], 'cohort=="CPTAC" and score=="vegf_ligand_hypoxia"', "RE_q975", token="rv_rq_c")
    H("TCGA PT with FAO, partial given G", P["p9a"], 'cohort=="TCGA" and axis=="FAO" and statistic=="partial given G"', ("r", "lo", "hi"), token="rv_fg")
    for tag, c, a in (("rv_cf_1", "TCGA", "Pearson corrected PT vs corrected FAO, cortex_rich anchor"), ("rv_cf_2", "TCGA", "Pearson corrected PT vs corrected FAO, median anchor"), ("rv_cf_3", "CPTAC", "Pearson corrected PT vs corrected FAO, median anchor"), ("rv_cf_4", "CPTAC", "Pearson corrected PT vs corrected FAO, cortex_rich anchor"), ("rv_cf_5", "TCGA", "Pearson PT vs FAO, lowest-index half")):
        N(a + ", " + c, P["cond"], q(c, a), "estimate", token=tag)
    # Heterogeneity
    for tag, a in (("rv_tm", "mil rho, sites with at least 20 patients"), ("rv_tr", "ridge rho, sites with at least 20 patients"), ("rv_th", "PT HR with fixed clinical linear predictor (primary)")):
        N("Q-profile upper limit for tau squared, " + a, P["meta"], f'analysis=="{a}" and method=="REML"', "tau2_hi", token=tag)
    # Proportional hazards, read from the survival report
    text = P["survfull"].read_text()
    for tag, term in (("rv_ph_s", "stage_high"), ("rv_ph_a", "purity_absolute"), ("rv_ph_p", "pt_no_fbp1")):
        v = re.search(term + r": PH p = ([0-9.]+)", text).group(1)
        C("Schoenfeld P, " + term, v, v, P["survfull"], term + ": PH p = ", "", token=tag)
    J("Median ridge correlation of random 10-gene targets", P["rand1"], "random_rho_median", token="rv_rr_m")
    J("2.5th percentile, random 10-gene targets", P["rand1"], "random_rho_q025", token="rv_rr_l")
    J("97.5th percentile, random 10-gene targets", P["rand1"], "random_rho_q975", token="rv_rr_h")
    rp = float(jget(P["rand1"], "pt_rho_percentile"))
    C("Ridge PT percentile among random 10-gene targets", rp, f"{100 * rp:.2f}", P["rand1"], "json, multiplied by 100", "pt_rho_percentile", token="rv_rr_p")
    J("MIL partial correlation given the global image score", P["rand1"], "partial_image_rho_given_global_mil", token="rv_rr_g")
    g = pd.read_csv(P["genes"]).query('gene=="ALDOB"').iloc[0]
    C("ALDOB detection in malignant cells, median", float(g.detect_median), f"{g.detect_median:.3f}", P["genes"], 'gene=="ALDOB"', "detect_median", token="rv_ald")


def stage5_tokens():
    """Tokens for the post hoc population-controls specification. Everything is read from its output tables."""
    MT("File time of the population-controls specification", P["s5spec"], token="t_s5")
    est = ("estimate", "lo", "hi")
    RB, AT, RS, RF = "gene z-scores rebuilt in the subset", "all-tumor gene z-scores", "R labeled clear-cell", "RF labeled clear-cell, flagged excluded"
    cq = lambda res, set_, std: f'result=="{res}" and set=="{set_}" and standardization=="{std}"'
    H("PT HR, CPTAC all patients", P["s5c"], 'result=="PT HR, four covariates" and set=="A all tumors"', est, token="s5_a_pt")
    H("PT HR, CPTAC labeled clear-cell, rebuilt", P["s5c"], cq("PT HR, four covariates", RS, RB), est, token="s5_r_pt")
    H("PT HR, CPTAC labeled clear-cell, all-tumor z-scores", P["s5c"], cq("PT HR, four covariates", RS, AT), est, token="s5_r_pt_a")
    N("Patients, CPTAC labeled clear-cell", P["s5c"], cq("PT HR, four covariates", RS, RB), "n", 0, token="s5_r_n")
    N("Deaths, CPTAC labeled clear-cell", P["s5c"], cq("PT HR, four covariates", RS, RB), "events", 0, token="s5_r_e")
    H("Protein PT HR, labeled clear-cell", P["s5c"], cq("Protein PT HR, four covariates", RS, RB), est, token="s5_r_prot")
    H("PT HR, labeled clear-cell without flagged", P["s5c"], cq("PT HR, four covariates", RF, RB), est, token="s5_rf_pt")
    N("Patients, labeled clear-cell without flagged", P["s5c"], cq("PT HR, four covariates", RF, RB), "n", 0, token="s5_rf_n")
    N("Deaths, labeled clear-cell without flagged", P["s5c"], cq("PT HR, four covariates", RF, RB), "events", 0, token="s5_rf_e")
    H("Comparator HR, labeled clear-cell", P["s5c"], cq("Comparator HR, marginal", RS, RB), est, token="s5_r_comp")
    H("Joint PT term, labeled clear-cell", P["s5c"], cq("Joint model, PT term", RS, RB), est, token="s5_r_jpt")
    H("Joint comparator term, labeled clear-cell", P["s5c"], cq("Joint model, comparator term", RS, RB), est, token="s5_r_jc")
    N("Joint PT upper limit without flagged, rebuilt", P["s5cl"], f'set=="{RF}" and standardization=="{RB}"', "pt_hi", 4, token="s5_flip_u")
    N("Joint PT upper limit without flagged, all-tumor", P["s5cl"], f'set=="{RF}" and standardization=="{AT}"', "pt_hi", 4, token="s5_flip_a")
    J("Normals paired with annotated tumors", P["s5n"], "count_paired_with_annotated", 0, token="s5_nn")
    J("Mean PT, annotated tumors", P["s5cv"], "mean_pt_all_tumor_score/annotated", token="s5_m_ann")
    J("Mean PT, labeled clear-cell", P["s5cv"], "mean_pt_all_tumor_score/clear_cell", token="s5_m_cc")
    # Published list
    J("Listed ccRCC among our tumors", P["s5j"], "our_status_counts/ccRCC", 0, token="s5_j_cc")
    J("Listed ChRCC among our tumors", P["s5j"], "our_status_counts/ChRCC", 0, token="s5_j_ch")
    J("Absent among our tumors", P["s5j"], "our_status_counts/not in Table S1", 0, token="s5_j_ab")
    tq = 'form=="adjusted, with purity (483-patient form)" and set=="Ricketts 2018 ccRCC list" and standardization=="gene z-scores rebuilt in the subset"'
    H("PT HR, Ricketts list, adjusted", P["s5t"], tq, est, token="s5_t_adj")
    N("Patients, Ricketts list", P["s5t"], tq, "n", 0, token="s5_t_adj_n")
    N("Deaths, Ricketts list", P["s5t"], tq, "events", 0, token="s5_t_adj_e")
    for col, tag in (("flagged", "f"), ("unflagged", "u")):
        for status, key in (("ccRCC", "cc"), ("ChRCC", "ch"), ("not in Table S1", "ab")):
            N(f"{status}, {col}", P["s5fx"], f'published_status=="{status}"', col, 0, token=f"s5_fx_{key}_{tag}")
    # Comparator
    cs = json.loads(P["s5cs"].read_text())
    J("Filtered genes", P["s5cs"], "filtered", 0, token="s5_f_n")
    J("Filtered genes, DCT and CNT only", P["s5cs"], "filtered_dct_cnt_only", 0, token="s5_f_dc")
    J("Kept genes reaching 1 CP10K", P["s5cs"], "kept_reach_1cp10k", 0, token="s5_f_1cp")
    C("Kept genes shared with the non-PT index", str(len(cs["shared_with_index"])), str(len(cs["shared_with_index"])), P["s5cs"], "length of shared_with_index", token="s5_f_idx")
    for k, tag in (("DCT", "dct"), ("CNT", "cnt"), ("IC-A", "ica"), ("PC", "pc"), ("TAL", "tal"), ("IC-PC", "icpc")):
        J(f"Kept genes, {k}", P["s5cs"], f"kept_by_type/{k}", 0, token=f"s5_f_{tag}")
    for c, tag in (("TCGA", "t"), ("CPTAC", "c"), ("E-MTAB-1980", "e")):
        H(f"Filtered comparator, marginal, {c}", P["s5m"], f'cohort=="{c}" and score=="Distal comparator, filtered"', token=f"s5_m_{tag}_fil")
        N(f"Filtered score with index, {c}", P["s5r"], f'cohort=="{c}"', "rho_filtered_index", token=f"s5_ri_{tag}")
        N(f"Unfiltered score with index, {c}", P["s5r"], f'cohort=="{c}"', "rho_unfiltered_index", token=f"s5_ru_{tag}")
    N("PT percentile, CPTAC", P["s5p"], 'cohort=="CPTAC" and score=="PT 10 genes"', "percentile", 2, token="s5_p_c_pt")
    # Random-set reference
    for s_, a in (("fatty_acid_oxidation", "f"), ("myeloid_inflammation", "m")):
        for c, tag in (("TCGA", "t"), ("CPTAC", "c")):
            q = f'cohort=="{c}" and score=="{s_}"'
            N(f"R-E percentile, {s_}, {c}", P["s5a"], q, "percentile_RE", 2, token=f"s5_{a}p_{tag}")
            N(f"R-ES percentile, {s_}, {c}", P["s5a"], q, "percentile_RES", 2, token=f"s5_{a}s_{tag}")
            N(f"Percentile given G, {s_}, {c}", P["s5a"], q, "percentile_partial_G", 2, token=f"s5_{a}g_{tag}")
            N(f"R-E limit, {s_}, {c}", P["s5a"], q, "RE_q975" if a == "f" else "RE_q025", token=f"s5_{a}q_{tag}")
            N(f"R-E median, {s_}, {c}", P["s5a"], q, "RE_median", token=f"s5_{a}m_{tag}")
    # Admixture elements
    rr_ = lambda a: f'cohort=="TCGA" and set=="flagged excluded" and analysis=="{a}"'
    N("TCGA without flagged, cortex-rich p90", P["s5rr"], rr_("Attributable PT share, mean of genes, cortex_rich anchor, p90 tumor"), "estimate", token="s5_a3_p")
    N("TCGA without flagged, cortex-rich p90, four decimals", P["s5rr"], rr_("Attributable PT share, mean of genes, cortex_rich anchor, p90 tumor"), "estimate", 4, token="s5_a3_p4")
    N("TCGA without flagged, cortex-rich median", P["s5rr"], rr_("Attributable PT share, mean of genes, cortex_rich anchor, median tumor"), "estimate", token="s5_a3_m")
    v = float(row(P["s5rr"], rr_("Share of tumors with attributable PT above 0.5, cortex_rich anchor")).estimate)
    C("TCGA without flagged, share above one half, percent", v, f"{100 * v:.1f}", P["s5rr"], rr_("Share of tumors with attributable PT above 0.5, cortex_rich anchor") + ", multiplied by 100", "estimate", token="s5_sub_pct")
    N("TCGA without flagged, tumors above one half", P["s5rr"], rr_("tumors above 0.5, cortex-rich anchor, count"), "estimate", 0, token="s5_sub_n")
    N("TCGA without flagged, tumors", P["s5rr"], rr_("n_tumors"), "estimate", 0, token="s5_sub_d")
    N("TCGA p90 with the background term not rebuilt", P["s5bg"], 'cohort=="TCGA"', "p90", 4, token="s5_bg_p")


def build():
    prose()
    revision_tokens()
    stage5_tokens()
    tables = dict(S1=table_s1(), S2=table_s2(), S3=table_s3(), S4=table_s4(), S5=table_s5(), S6=table_s6(), S7=table_s7(), S8=table_s8(), S9=table_s9_finish(), S10=table_s10(), S11=table_s11(), S12=table_s12(), S13=table_s13())
    template = (Path(__file__).resolve().parent / "supplementary_template.tex").read_text()
    for key, value in tables.items():
        assert f"<<TABLE:{key}>>" in template, key
        template = template.replace(f"<<TABLE:{key}>>", value)
    out, claims, used = [], [], set()
    location, in_table = "Front matter", None
    lines = template.split("\n")
    for i, line in enumerate(lines):
        m = re.match(r"\\(section|subsection)\*?\{([^}]*)\}", line)
        if m:
            location = "Section: " + m.group(2)
        lab = re.search(r"\\label\{(tab|fig):(S\d+)\}", line)
        if "\\begin{longtable}" in line or "\\begin{figure}" in line:
            look = " ".join(lines[i:i + 3])
            found = re.search(r"\\label\{(tab|fig):(S\d+)\}", look)
            in_table = ("Table " if found and found.group(1) == "tab" else "Figure ") + (found.group(2) if found else "?")
        loc = in_table or location

        def sub(match):
            token = match.group(1)
            if token not in TOK:
                raise KeyError(token)
            used.add(token)
            for c in TOK[token]["claims"]:
                claims.append(dict(location=loc, **c))
            return TOK[token]["display"]

        out.append(re.sub(r"<<([\w.\-]+)>>", sub, line))
        if "\\end{longtable}" in line or "\\end{figure}" in line:
            in_table = None
    final_text = "\n".join(out)
    for a, b in (("Hartung-Knapp", "Hartung--Knapp"), ("modelled", "modeled"), ("analysed", "analyzed"), ("labelled", "labeled"), ("Labelled", "Labeled"), ("M3 covariates", "primary TCGA covariates"), ("TCGA M3 adds", "the primary TCGA model adds")):
        final_text = final_text.replace(a, b)
    (RR / "supplementary_methods.tex").write_text(final_text)
    (RR / "claim_maps").mkdir(exist_ok=True)
    S2Fd = RES / "s2f_slide_texture" / "AMENDMENT_2026-11-05_S2F_drive.md"
    constants = [
        ("0.11", "First-order mixing bound disclosed as known", P["SD02"], "first-order bound 0.11"),
        ("0.01", "Equivalence margin for delta C", P["D18"], "absolute delta C of 0.01"),
        ("0.35", "Mean r of random 10-gene scores with PT, as disclosed", P["D14"], "mean r 0.35"),
        ("2.5", "Percentile limit", P["D14"], "below the 2.5th percentile"),
        ("97.5", "Percentile limit", P["D14"], "above the 97.5th percentile"),
        ("0.03", "R-P tolerance on correlation with PT", P["S3"], "correlation with PT within 0.03"),
        ("0.02", "R-PC tolerance on coherence", P["S3"], "mean pairwise gene correlation within 0.02"),
        ("0.5", "Detection limit, printed as 0.5 percent; also the attributable-share threshold", P["dt"], "G2 detection limit at most 0.05,gate,0.005,0.005"),
        ("0.20", "A3 limit on the median share", P["dt"], "median at most 0.20 and p90 at most 0.50"),
        ("0.50", "A3 limit on the 90th percentile", P["dt"], "median at most 0.20 and p90 at most 0.50"),
        ("0.95", "E4 threshold", P["dt"], "E4 fingerprint cosine at least 0.95"),
        ("0.8", "NNLS gate on Spearman", P["SD02"], "Spearman at least 0.8"),
        ("0.05", "NNLS gate on mean absolute error", P["SD02"], "mean absolute error at most 0.05"),
        ("0.2", "Silent-shifter count margin", P["tost"], "grade,0.2,163,29,72"),
        ("0.3", "Silent-shifter count margin", P["tost"], "grade,0.3,450,74,72"),
        ("0.10", "Rewiring q threshold and gate limit", ROOT / "methodology_benchmark" / "benchmark.py", "GATE_ALPHA = 0.10"),
        ("0.30", "TOST margin in SD", P["rep04"], "TOST, margin 0.30 SD"),
        ("0.65", "HR used in the power statement", P["S2A"], "true HR of 0.65 per SD"),
        ("0.1", "Control pairs in the coupling rule", P["D12"], "|r_RNA| below 0.1"),
        ("1.06", "Variance of Fisher z of a Spearman correlation", P["S2B"], "variance 1.06/(n-3)"),
        ("0.70", "Gate limit A1", P["S3"], "A1: R squared of the score on RCS(PT) is at most 0.70"),
        ("0.008", "Upper limit of LIONESS gain, rounded", P["rep04"], "excludes gains above about 0.008"),
        ("0.25", "I squared reading", P["S2B"], "below 25 percent low, 25 to 75 moderate, above 75 high"),
        ("0.75", "I squared reading", P["S2B"], "below 25 percent low, 25 to 75 moderate, above 75 high"),
        ("1.2", "Encoder weights in GB", P["rep13"], "Weights of about 1.2 GB exceed the 200 MB download limit"),
        ("200", "Per-file download limit in MB", P["rep13"], "no download over 200 MB"),
        ("300", "Random sets before the raise", P["D12"], "initially 300 and raised to 2000"),
        ("2,000", "Random sets after the raise", P["D12"], "initially 300 and raised to 2000"),
        ("20 to 25", "Deaths in the power statement", P["S2A"], "at about 20 to 25 deaths is an expected outcome"),
        ("95", "Sex identity gate, percent of tumors", P["S2A"], "in at least 95 percent of tumors"),
        ("14041578", "GrandQC Zenodo record", P["inv"], "Zenodo record 14041578"),
        ("126", "Winter card identifiers", HYP / "gene_sets.json", "Card states 126 source identifiers mapped to 95 genes"),
        ("60", "Slides required for a decision label", S2Fd, "If fewer than 60 slides complete"),
        ("377", "Patients at eligible sites", P["labels"], '"n_eligible": 377'),
        ("150", "Deaths at eligible sites", P["labels"], '"events_eligible": 150'),
        ("475", "Patients in T3", P["morph"], ",475,"),
        ("500", "Resamples for nested delta C", P["S3"], "paired out-of-bag bootstrap (500)"),
        ("750", "Thinned depth", P["d19"], "thinned to 750 UMI"),
        ("1,500", "Thinned depth", P["d19"], "thinned to 1500 UMI"),
        ("1,200", "Genes in the contrast panel", P["cc"], "grade,1200,204,72"),
        ("120", "Exact-test partitions", P["d01n"], "V3,161,120,1"),
        ("67", "Genes needed at the P floor for BH q 0.10 over 800 genes", RR / "09_statistical_remediation.tex", "requires at least 67 genes at the exact-p floor"),
        ("403", "HTTP status from cell.com", P["S2C"], "cell.com returned 403"),
        ("1,817", "Bytes of the HTML page returned for a supplement", P["S2C"], "1817-byte HTML page"),
        ("190", "Bytes of the empty zip", P["S2C"], "190-byte zip"),
        ("297", "Bytes of the XML error", RR / "phase2b_returns" / "stage4_adjudication.json", "297-byte XML error"),
        ("1,055", "Primary tumor samples with empty ischemia fields", RR / "phase2b_returns" / "stage3_hypoxia.json", "empty on 1055 primary tumor samples"),
        ("20261105", "Random seed", P["S2B"], "Seed 20261105"),
        ("0.4959 to 0.4961", "Target-standardization sensitivity, as in the main paper", P["std"], '"mean_fold_rho_fold_safe": 0.496101065930875'),
    ]
    for printed, claim, path, needle in constants:
        assert needle in Path(path).read_text(errors="ignore"), (printed, str(path), needle)
        claims.append(dict(location="Text and tables, constant from a specification or record", claim=claim, printed_value=printed, source_path=rel(path), selector=needle, column="", raw_value=needle))
    fx = table(P["s5fx"])
    tq5 = 'form=="adjusted, with purity (483-patient form)" and set=="all tumors"'
    for printed, claim, path, selector, column, raw in (
        ("20", "Off-list tumors caught by the flag", P["s5fx"], 'published_status!="ccRCC", sum', "flagged", int(fx.query('published_status!="ccRCC"').flagged.sum())),
        ("48", "Off-list tumors", P["s5fx"], 'published_status!="ccRCC", sum', "flagged+unflagged", int(fx.query('published_status!="ccRCC"')[["flagged", "unflagged"]].sum().sum())),
        ("10", "Listed tumors marked by the flag", P["s5fx"], 'published_status=="ccRCC"', "flagged", int(fx.query('published_status=="ccRCC"').flagged.iloc[0])),
        ("503", "Unflagged TCGA tumors", P["s5fx"], "sum", "unflagged", int(fx.unflagged.sum())),
        ("30", "Flagged TCGA tumors", P["s5fx"], "sum", "flagged", int(fx.flagged.sum())),
        ("0.637", "TCGA estimate", P["s5t"], tq5, "estimate", float(row(P["s5t"], tq5).estimate)),
        ("13", "Scores calibrated against random sets: 11 saved scores plus FAO and myeloid", P["s5spec"], "text: the 11 saved scores; FAO and myeloid appended", "", 13),
        ("2", "Flagged tumors labeled clear-cell", P["s5cv"], "flagged_and_clear_cell, length", "", len(jget(P["s5cv"], "flagged_and_clear_cell"))),
        ("1 of 21", "Deaths among annotated tumors, of all CPTAC deaths", P["s5cv"], "deaths_among_annotated, length; cox_complete_cases/A all tumors/deaths", "", f'{len(jget(P["s5cv"], "deaths_among_annotated"))} of {jget(P["s5cv"], "cox_complete_cases/A all tumors/deaths")}'),
    ):
        claims.append(dict(location="Text, population-controls statements", claim=claim, printed_value=printed, source_path=rel(path), selector=selector, column=column, raw_value=str(raw)))
    for printed, claim, doi, needle in (("488", "Samples kept as ccRCC after re-review", "10.1016/j.celrep.2018.03.075", "final cohort of 843 TCGA-RCC consisting of 488 ccRCC"), ("537", "Samples submitted as ccRCC", "10.1016/j.celrep.2018.03.075", "including 537 ccRCC"), ("15", "Samples reclassified as chromophobe", "10.1016/j.celrep.2018.03.075", "15 samples originally submitted as ccRCC were reclassified as ChRCC"), ("7", "Tumors annotated non-ccRCC by the source study", "10.1016/j.cell.2019.10.007", "These seven samples were therefore annotated as non-ccRCC samples")):
        claims.append(dict(location="Section: Cohorts, data sources and receipts", claim=claim, printed_value=printed, source_path="doi:" + doi, selector=needle, column="", raw_value=needle))
    claims.append(dict(location="Section: Hypoxia-associated expression", claim="Hallmark sets passing the gate, restated from Table S9", printed_value="38 of 50", source_path=rel(P["p11"]), selector="curated_pass_both, n_sets", column="", raw_value="38; 50"))
    seen, final = set(), []
    for c in claims:
        key = (c["location"], c["claim"], c["printed_value"], c["selector"], c["column"])
        if key not in seen:
            seen.add(key)
            final.append(c)
    with open(RR / "claim_maps" / "supplementary_methods.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["location", "claim", "printed_value", "source_path", "selector", "column", "raw_value"])
        w.writeheader()
        w.writerows(final)
    print("tokens used", len(used), "claim rows", len(final))
    return final


if __name__ == "__main__":
    build()
