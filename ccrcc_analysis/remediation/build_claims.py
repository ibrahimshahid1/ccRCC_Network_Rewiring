"""Build research_review/claims_registry.csv from the remediation outputs, one row per reportable number.
Status vocabulary: confirmed (verified, and specified before the outcome or deterministic), exploratory (post hoc, or a disclosed probe),
descriptive (summary without an inferential claim, or very small n), superseded (replaced by a corrected value), invalid (estimator or scale is wrong).
    .venv/bin/python ccrcc_analysis/remediation/build_claims.py
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, OUT_ROOT, REPO, REGISTRY, XPS, upsert_claims  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

CLAIMS = []
SCRIPTS = REPO / "ccrcc_analysis" / "remediation"


def slug(text):
    return re.sub(r"[^A-Za-z0-9]+", "_", str(text)).strip("_")[:90]


def num(value):
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return ""
    return float(value) if isinstance(value, (int, float, np.integer, np.floating)) else value


def add(claim_id, description, value, ci_low="", ci_high="", n="", events="", unit="patient", method="", status="confirmed", output_path="", script=""):
    CLAIMS.append(dict(claim_id=claim_id, description=description, value=num(value), ci_low=num(ci_low), ci_high=num(ci_high), n=num(n) if n != "" else "", events=num(events) if events != "" else "",
                       unit_of_analysis=unit, method=method, status=status, output_path=output_path, script=script))


def d01():
    out = OUT_ROOT / "d01_scrna_reference"
    script = SCRIPTS / "d01_leave_self_out.py"
    t = pd.read_csv(out / "d01_estimator_comparison.csv")
    for i, row in t.iterrows():
        code = f"v{i}"
        add(f"D01.{code}.floor_genes", f"Genes at the exact p floor, {row.estimator}", row.at_exact_floor, n=10, unit="patient/donor", method="exact MWU", status="invalid" if i == 0 else "descriptive", output_path=out / "d01_estimator_comparison.csv", script=script)
        add(f"D01.{code}.r_gene_mean", f"Across-gene Pearson of mean rewiring, malignant vs normal, {row.estimator}", row.r_gene_mean_rewiring_malignant_vs_normal, n=800, unit="gene", method="Pearson", status="descriptive", output_path=out / "d01_estimator_comparison.csv", script=script)
        add(f"D01.{code}.units_above", f"Malignant units above all normal units on mean rewiring, {row.estimator}", row.units_malignant_above_all_normal, n=7, unit="patient", method="count", status="descriptive", output_path=out / "d01_estimator_comparison.csv", script=script)
        if pd.notna(row.get("per_resample_rewired_median")):
            add(f"D01.{code}.per_resample_median", f"Median rewired genes per resample, {row.estimator}", row.per_resample_rewired_median, n=10, unit="patient/donor", method="exact MWU, BH", status="descriptive", output_path=out / "d01_estimator_comparison.csv", script=script)
    for _, row in pd.read_csv(out / "d01_planted_power_summary.csv").iterrows():
        add(f"D01.power.{row.planted_fraction}.recovered", f"Planted genes recovered of {int(row.planted)}", row.recovered_mean, unit="simulation", method="shuffled genes in malignant units, V3 design", status="descriptive", output_path=out / "d01_planted_power_summary.csv", script=script)
        add(f"D01.power.{row.planted_fraction}.false", f"Calls outside the {int(row.planted)} planted genes", row.false_calls_mean, unit="simulation", method="shuffled genes in malignant units, V3 design", status="descriptive", output_path=out / "d01_planted_power_summary.csv", script=script)
    for _, row in pd.read_csv(out / "d01_partition_count_null.csv").iterrows():
        add(f"D01.partition.{row.estimator}", f"Assignments of 120 with count at least observed, {row.estimator}", row.partitions_with_at_least_observed, n=120, unit="label assignment", method="all 7 vs 3 assignments", status="descriptive", output_path=out / "d01_partition_count_null.csv", script=script)


def d02():
    out = OUT_ROOT / "d02a_nephron_index"
    script_v, script_c = SCRIPTS / "d02a_validate_index.py", SCRIPTS / "d02a_conditional.py"
    for _, row in pd.read_csv(out / "index_gates.csv").iterrows():
        for field, label in (("auc", "normal versus tumor AUC"), ("pooled_normal_over_tumor", "pooled normal over tumor TPM"), ("f_det", "in-silico detection limit"), ("subindex_mean_spearman", "mean Spearman among segment sub-indices"), ("rmse_median_positive_f", "median-ratio estimator RMSE"), ("rmse_pooled_positive_f", "pooled estimator RMSE")):
            add(f"D02a.{row.cohort}.{field}", f"{row.cohort} {label}", row[field], n=int(row.tumors + row.normals), unit="sample", method="frozen nephron genes", status="confirmed", output_path=out / "index_gates.csv", script=script_v)
    r = pd.read_csv(out / "d02a_conditional_results.csv")
    for _, row in r.iterrows():
        status = "exploratory" if row.analysis.startswith("AMEND") else "confirmed"
        add(f"D02a.{row.cohort}.{slug(row.analysis)}", f"{row.cohort}: {row.analysis}", row.estimate, row.ci_lo, row.ci_hi, row.n, row.events if pd.notna(row.events) else "", unit="tumor", method="see analysis name; bootstrap intervals where present", status=status, output_path=out / "d02a_conditional_results.csv", script=script_c)
    for _, row in pd.read_csv(out / "d02a_semisynthetic_detectability.csv").iterrows():
        add(f"D02a.{row.cohort}.semi.{row.added_f_half_normal_sigma}.spearman", f"{row.cohort} semi-synthetic Spearman PT~index at added half-normal SD {row.added_f_half_normal_sigma}", row.spearman_pt_index, unit="simulation", method="observed tumors plus known admixture", status="confirmed", output_path=out / "d02a_semisynthetic_detectability.csv", script=script_c)
    for _, row in pd.read_csv(out / "d02d_linear_bound_per_gene.csv").iterrows():
        add(f"D02d.{row.cohort}.{row.gene}.tumor_over_normal", f"{row.cohort} {row.gene} median tumor over median normal TPM", row.tumor_over_normal, unit="gene", method="linear TPM", status="confirmed", output_path=out / "d02d_linear_bound_per_gene.csv", script=script_c)
    verdict = OUT_ROOT / "d02_verdict"
    script_d = SCRIPTS / "d02_decision.py"
    for _, row in pd.read_csv(verdict / "detectable_effect.csv").iterrows():
        add(f"D02.detect.{row.cohort}.sigma", f"{row.cohort} smallest added half-normal SD detectable above the observed Spearman upper bound", row.smallest_added_sigma_detected, unit="simulation", method="admixture world, lambda 1", status="exploratory", output_path=verdict / "detectable_effect.csv", script=script_d)
        add(f"D02.detect.{row.cohort}.share", f"{row.cohort} share of PT variance from f at that SD", row.share_of_pt_variance_there, unit="simulation", method="admixture world, lambda 1", status="exploratory", output_path=verdict / "detectable_effect.csv", script=script_d)
        add(f"D02.detect.{row.cohort}.all_admixture_spearman", f"{row.cohort} expected Spearman PT~index if PT variance came from admixture", row.all_admixture_world_spearman_at_largest_sigma, unit="simulation", method="admixture world, lambda 0, SD 0.4", status="exploratory", output_path=verdict / "detectable_effect.csv", script=script_d)
    for _, row in pd.read_csv(verdict / "single_cell_vs_bulk_ratio.csv").iterrows():
        add(f"D02.concordance.{row.cohort}", f"{row.cohort} Spearman of malignant/benign single-cell ratio with bulk tumor/cortical ratio", row.spearman_sc_ratio_vs_bulk_ratio, n=10, unit="gene", method="Spearman across 10 PT genes", status="exploratory", output_path=verdict / "single_cell_vs_bulk_ratio.csv", script=script_d)
    for _, row in pd.read_csv(verdict / "spearman_excluding_flag.csv").iterrows():
        add(f"D02.flag.{row.cohort}.{slug(row.subset)}", f"{row.cohort} Spearman PT~index, {row.subset}", row.spearman_pt_index, row.get("ci_lo", ""), row.get("ci_hi", ""), row.n, unit="tumor", method="post hoc subset", status="exploratory", output_path=verdict / "spearman_excluding_flag.csv", script=script_d)
    genes = pd.read_csv(verdict / "pt_gene_evidence_table.csv", index_col=0)
    for gene, row in genes.iterrows():
        add(f"D02c.{gene}.ratio_benign", f"{gene} malignant over benign PT-A, median of 7 patients", row.ratio_benign_median, n=7, unit="patient", method="pseudobulk CP10K", status="exploratory", output_path=verdict / "pt_gene_evidence_table.csv", script=script_d)
        for cohort in ("TCGA", "CPTAC"):
            add(f"D02.{cohort}.{gene}.tumor_over_cortical", f"{cohort} {gene} tumor median over cortical normal median", row[f"{cohort}_tumor_over_cortical"], unit="gene", method="linear TPM, cortical anchor", status="exploratory", output_path=verdict / "pt_gene_evidence_table.csv", script=script_d)
            add(f"D02.{cohort}.{gene}.median_attributable", f"{cohort} {gene} median share attributable to benign", row[f"{cohort}_median_share_attributable"], unit="tumor", method="f_cons times cortical anchor over TPM", status="exploratory", output_path=verdict / "pt_gene_evidence_table.csv", script=script_d)
            add(f"D02.{cohort}.{gene}.p90_attributable", f"{cohort} {gene} p90 share attributable to benign", row[f"{cohort}_p90_share_attributable"], unit="tumor", method="f_cons times cortical anchor over TPM", status="exploratory", output_path=verdict / "pt_gene_evidence_table.csv", script=script_d)
    flags = pd.read_csv(verdict / "phenotype_flag_summary.csv")
    for _, row in flags.iterrows():
        add(f"D02.flagsummary.{slug(row.metric)}.flagged", f"Phenotype flag, {row.metric}, flagged", row.flagged, row.get("lo", ""), row.get("hi", ""), row.get("n", ""), row.get("events", ""), unit="tumor", method="post hoc, TCGA", status="exploratory", output_path=verdict / "phenotype_flag_summary.csv", script=SCRIPTS / "d02_flag_summary.py")
        if pd.notna(row.unflagged):
            add(f"D02.flagsummary.{slug(row.metric)}.unflagged", f"Phenotype flag, {row.metric}, unflagged", row.unflagged, unit="tumor", method="post hoc, TCGA", status="exploratory", output_path=verdict / "phenotype_flag_summary.csv", script=SCRIPTS / "d02_flag_summary.py")
    # (b)
    b = OUT_ROOT / "d02b_slide_records"
    script_b = SCRIPTS / "d02b_slide_records.py"
    for _, row in pd.read_csv(b / "field_distribution.csv").iterrows():
        add(f"D02b.field.{row.field}.zero_share", f"Share of zero values, {row.field}", row.zero_share, n=row.present, unit="slide record", method="GDC biospecimen", status="exploratory", output_path=b / "field_distribution.csv", script=script_b)
    for _, row in pd.read_csv(b / "spearman_slide_fields.csv").dropna(subset=["estimate"]).iterrows():
        add(f"D02b.spearman.{slug(row.analysis)}.{slug(row.x)}.{slug(row.y)}", f"{row.analysis}: {row.x} vs {row.y}", row.estimate, row.get("ci_lo", ""), row.get("ci_hi", ""), row.n, unit="patient", method="Spearman, patient bootstrap", status="exploratory", output_path=b / "spearman_slide_fields.csv", script=script_b)
    for _, row in pd.read_csv(b / "two_part_percent_normal.csv").iterrows():
        add(f"D02b.twopart.{row.section}.{row.score}.diff", f"{row.section} nonzero minus zero percent normal, {row.score}, tumor SD units", row.diff_sd_units, row.ci_lo, row.ci_hi, row.n, unit="patient", method="two-part summary", status="exploratory", output_path=b / "two_part_percent_normal.csv", script=script_b)
        add(f"D02b.twopart.{row.section}.{row.score}.auc", f"{row.section} AUC nonzero percent normal, {row.score}", row.auc_nonzero_vs_zero, n=row.n, unit="patient", method="AUC", status="exploratory", output_path=b / "two_part_percent_normal.csv", script=script_b)
    for _, row in pd.read_csv(b / "cox_pt_given_composition.csv").iterrows():
        add(f"D02b.cox.{slug(row.model)}.adjusted", f"PT HR given {row.model}", row.hr_adjusted, row.hr_adj_lo, row.hr_adj_hi, row.n, row.events, method="Cox, identical patients", status="exploratory", output_path=b / "cox_pt_given_composition.csv", script=script_b)
        add(f"D02b.cox.{slug(row.model)}.base", f"PT HR on the same patients without {row.model}", row.hr_base, row.hr_base_lo, row.hr_base_hi, row.n, row.events, method="Cox, identical patients", status="exploratory", output_path=b / "cox_pt_given_composition.csv", script=script_b)
        add(f"D02b.cox.{slug(row.model)}.attenuation", f"Log-HR attenuation from {row.model}", row.attenuation, n=row.n, events=row.events, method="Cox, identical patients", status="exploratory", output_path=b / "cox_pt_given_composition.csv", script=script_b)
    # (c)
    c = OUT_ROOT / "d02c_scrna_pt"
    for _, row in pd.read_csv(c / "patient_pt_score.csv").iterrows():
        add(f"D02c.score.{slug(row.group)}.{row.unit}", f"PT score, {row.group}, {row.unit}", row.score, row.ci_lo, row.ci_hi, row.cells, unit="cells within one unit", method="mean per-cell z, cell bootstrap", status="descriptive", output_path=c / "patient_pt_score.csv", script=SCRIPTS / "d02c_scrna_pt.py")
    sc_summary = pd.read_csv(c / "d02c_summary.csv", header=None, index_col=0)[1]
    for key in ("between_patient_var", "sampling_var"):
        add(f"D02c.{key}", f"Malignant PT score: {key}", float(sc_summary[key]), n=7, unit="patient", method="patient means, cell bootstrap", status="descriptive", output_path=c / "d02c_summary.csv", script=SCRIPTS / "d02c_scrna_pt.py")
    # (e)
    e = OUT_ROOT / "d02e_nnls"
    gates = json.loads((e / "nnls_gates.json").read_text())
    for key in ("benign_pt_mae", "benign_pt_spearman", "benign_total_mae", "benign_total_spearman", "malignant_mae", "benign_pt_est_at_zero_mean"):
        add(f"D02e.{key}", f"NNLS held-out-donor {key}", gates[key], n=gates["pairs"], unit="held-out tumor and normal pair", method="NNLS, pseudobulk mixtures", status="invalid" if key.startswith("benign_pt") else "descriptive", output_path=e / "nnls_gates.json", script=SCRIPTS / "d02e_nnls.py")
    for _, row in pd.read_csv(e / "bulk_gate.csv").iterrows():
        add(f"D02e.{row.cohort}.normal_nephron", f"{row.cohort} NNLS benign nephron mean in normals", row.normal_benign_nephron_mean, n=row.normals, unit="sample", method="NNLS, descriptive only", status="descriptive", output_path=e / "bulk_gate.csv", script=SCRIPTS / "d02e_nnls.py")
    for _, row in pd.read_csv(e / "nnls_relations.csv").iterrows():
        add(f"D02e.{row.cohort}.{row.x}.{row.y}", f"{row.cohort} Spearman NNLS {row.x} vs {row.y}", row.spearman, n=row.n, unit="tumor", method="NNLS, descriptive only", status="descriptive", output_path=e / "nnls_relations.csv", script=SCRIPTS / "d02e_nnls.py")
    # (f)
    f = OUT_ROOT / "d02f_ctm_audit" / "ctm_seven_slides.csv"
    table = pd.read_csv(f, index_col=0)
    for patient, row in table.iterrows():
        add(f"D02f.{patient}.normal_texture", f"CTM normal texture share of model-nonempty area, {patient}", row.normal, n=1, unit="slide", method="fixed texture model", status="descriptive", output_path=f, script=SCRIPTS / "d02f_ctm_summary.py")


def d04():
    out = OUT_ROOT / "d04_h2_nested"
    script = SCRIPTS / "d04_h2_nested.py"
    m = pd.read_csv(out / "nested_cox_models.csv")
    for _, row in m.iterrows():
        for term in ("rna_pt", "img_pt", "img_grade", "img_purity", "ridge_pt"):
            if pd.notna(row.get(f"HR_{term}")):
                add(f"D04.{slug(row.model)}.{term}", f"HR per SD for {term} in {row.model}", row[f"HR_{term}"], row[f"lo_{term}"], row[f"hi_{term}"], row.n, row.events, method="Cox, identical complete cases, conditional on OOF", status="exploratory", output_path=out / "nested_cox_models.csv", script=script)
        add(f"D04.{slug(row.model)}.c", f"In-sample C, {row.model}", row.c_in_sample, n=row.n, events=row.events, method="Cox", status="exploratory", output_path=out / "nested_cox_models.csv", script=script)
    d = pd.read_csv(out / "delta_c_contrasts.csv")
    for _, row in d.iterrows():
        add(f"D04.dc.{slug(row.contrast)}", f"Out-of-bag delta C: {row.contrast}", row.delta_c_oob_mean, row.ci_lo, row.ci_hi, row.n, row.events, method="500 bootstrap resamples, Cox layer only", status="exploratory", output_path=out / "delta_c_contrasts.csv", script=script)
        add(f"D04.lr.{slug(row.contrast)}", f"Conditional LR p: {row.contrast}", row.p_conditional, n=row.n, events=row.events, method="LR test treating OOF scores as fixed", status="exploratory", output_path=out / "delta_c_contrasts.csv", script=script)
    for _, row in pd.read_csv(out / "h2_sensitivities.csv").iterrows():
        add(f"D04.sens.{slug(row.model)}.{row.term}", f"HR for {row.term}, {row.model}", row.HR, row.lo, row.hi, row.n, row.events, method="Cox sensitivity", status="exploratory", output_path=out / "h2_sensitivities.csv", script=script)
    for _, row in pd.read_csv(out / "competing_explanations_recovery.csv").iterrows():
        add(f"D04.recovery.{slug(row.predictor)}", f"Spearman with RNA PT, {row.predictor}", row.spearman, row.ci_lo, row.ci_hi, row.n, method="site-fold OOF, site-cluster bootstrap", status="exploratory", output_path=out / "competing_explanations_recovery.csv", script=script)
        add(f"D04.recovery_delta.{slug(row.predictor)}", f"MIL minus {row.predictor}, Spearman", row.delta_rho_image_mil_minus, row.delta_lo, row.delta_hi, row.n, method="paired site-cluster bootstrap", status="exploratory", output_path=out / "competing_explanations_recovery.csv", script=script)
    for _, row in pd.read_csv(out / "delta_c_site_cluster.csv").iterrows():
        add(f"D04.dc_site.{slug(row.contrast)}", f"Delta C with whole sites out of bag: {row.contrast}", row.delta_c_mean, row.ci_lo, row.ci_hi, row.n, row.events, method=f"{int(row.resamples)} site bootstrap resamples, sensitivity", status="exploratory", output_path=out / "delta_c_site_cluster.csv", script=SCRIPTS / "d04_site_cluster_dc.py")
    for _, row in pd.read_csv(out / "delta_c_unconditional.csv").iterrows():
        add(f"D04.dc_refit.{slug(row.contrast)}", f"Delta C with ridge image model refit in each site bootstrap: {row.contrast}", row.delta_c_mean, row.ci_lo, row.ci_hi, method=f"{int(row.resamples)} usable site bootstrap resamples", status="exploratory", output_path=out / "delta_c_unconditional.csv", script=SCRIPTS / "d10_unconditional_h2.py")
    for _, row in pd.read_csv(OUT_ROOT / "d02_verdict" / "index_sensitivity.csv").iterrows():
        add(f"D02.sens.{row.cohort}.{slug(row['index'])}.spearman", f"{row.cohort} Spearman PT with {row['index']}", row.spearman_pt, row.ci_lo, row.ci_hi, row.n, unit="tumor", method="post hoc, patient bootstrap", status="exploratory", output_path=OUT_ROOT / "d02_verdict" / "index_sensitivity.csv", script=SCRIPTS / "d02_index_sensitivity.py")
        add(f"D02.sens.{row.cohort}.{slug(row['index'])}.hr", f"{row.cohort} adjusted PT HR with {row['index']} in the model", row.hr_pt_adjusted, row.hr_lo, row.hr_hi, row.cox_n, row.cox_events, method="Cox, post hoc", status="exploratory", output_path=OUT_ROOT / "d02_verdict" / "index_sensitivity.csv", script=SCRIPTS / "d02_index_sensitivity.py")
    for _, row in pd.read_csv(OUT_ROOT / "d02_verdict" / "pt_gene_vs_umod.csv").iterrows():
        add(f"D02.umod.{row.cohort}.{row.gene}", f"{row.cohort} Spearman of {row.gene} with UMOD", row.spearman_with_umod, unit="tumor", method="post hoc", status="exploratory", output_path=OUT_ROOT / "d02_verdict" / "pt_gene_vs_umod.csv", script=SCRIPTS / "d02_index_sensitivity.py")
    for _, row in pd.read_csv(OUT_ROOT / "d02_verdict" / "index_vs_absolute.csv").iterrows():
        add(f"D02.absolute.{row.variable}", f"Spearman of {row.variable} with ABSOLUTE purity", row.spearman_with_absolute, row.ci_lo, row.ci_hi, row.n, unit="tumor", method="patient bootstrap", status="exploratory", output_path=OUT_ROOT / "d02_verdict" / "index_vs_absolute.csv", script=SCRIPTS / "d04_site_cluster_dc.py")
    s = json.loads((out / "d04_summary.json").read_text())
    add("D04.stack.gain", "Image ridge plus all baselines over all baselines, Spearman gain", s["stack_gain"]["delta"], s["stack_gain"]["lo"], s["stack_gain"]["hi"], s["stack_gain"]["n"], method="nested stacking, paired site-cluster bootstrap", status="exploratory", output_path=out / "d04_summary.json", script=script)
    add("D04.partial", "Partial Spearman image vs RNA PT after all baselines", s["partial_spearman_after_all_baselines"]["value"], s["partial_spearman_after_all_baselines"]["ci_lo"], s["partial_spearman_after_all_baselines"]["ci_hi"], s["partial_spearman_after_all_baselines"]["n"], method="in-sample residuals, site bootstrap", status="exploratory", output_path=out / "d04_summary.json", script=script)
    for _, row in pd.read_csv(out / "image_predicts_nephron_index.csv").iterrows():
        add(f"D04.image_index.{row.target}", f"Ridge image recovery of {row.target}", row.spearman, n=row.n, method="same site folds", status="exploratory", output_path=out / "image_predicts_nephron_index.csv", script=script)


def d07():
    out = OUT_ROOT / "d07_cptac"
    script = SCRIPTS / "d07_cptac.py"
    for _, row in pd.read_csv(out / "cptac_survival_estimates.csv").iterrows():
        invalid = "linear FPKM" in row.score
        add(f"D07.{slug(row.score)}.{slug(row.method)}", f"CPTAC HR, {row.score}, {row.method}", row.HR, row.lo, row.hi, row.n, row.events, method=row.method, status="invalid" if invalid else "exploratory", output_path=out / "cptac_survival_estimates.csv", script=script)
    for _, row in pd.read_csv(out / "axis_correlations_linear_vs_log.csv").iterrows():
        add(f"D30.axis.{row.axis}.linear", f"CPTAC PT~{row.axis}, repository linear scale", row.r_linear_repo, n=row.n, unit="tumor", method="Pearson", status="invalid", output_path=out / "axis_correlations_linear_vs_log.csv", script=script)
        add(f"D30.axis.{row.axis}.log2", f"CPTAC PT~{row.axis}, log2(TPM+1)", row.r_log2, n=row.n, unit="tumor", method="Pearson", status="exploratory", output_path=out / "axis_correlations_linear_vs_log.csv", script=script)
    for _, row in pd.read_csv(out / "phenotype_sensitivity.csv").iterrows():
        add(f"D07.flag.{slug(row.subset)}.{row.score}", f"CPTAC HR, {row.score}, {row.subset}", row.HR, row.lo, row.hi, row.n, row.events, method="Cox, post hoc subset", status="exploratory", output_path=out / "phenotype_sensitivity.csv", script=script)
    for _, row in pd.read_csv(out / "leave_one_out_range.csv").iterrows():
        add(f"D07.loo.{row.score}.min", f"Leave-one-out HR minimum, {row.score}", row.loo_hr_min, n=104, events=21, method="Cox", status="descriptive", output_path=out / "leave_one_out_range.csv", script=script)
        add(f"D07.loo.{row.score}.max", f"Leave-one-out HR maximum, {row.score}", row.loo_hr_max, n=104, events=21, method="Cox", status="descriptive", output_path=out / "leave_one_out_range.csv", script=script)
    add("D07.pre_head.hr", "CPTAC PT RNA adjusted HR in the pre-HEAD artifact (normals in the z-scoring)", 0.702, 0.423, 1.164, 104, 21, method="read from git show HEAD~1", status="superseded", output_path=out / "pre_head_cptac_external_report.md", script=script)
    agreement = json.loads((out / "scale_agreement.json").read_text())
    add("D30.pearson_linear_vs_log", "Pearson of linear and log PT score in CPTAC", agreement["pearson_linear_vs_log"], n=110, unit="tumor", method="Pearson", status="descriptive", output_path=out / "scale_agreement.json", script=script)


def d09_d11():
    out = OUT_ROOT / "d09_d11_ridge"
    script = SCRIPTS / "d09_d11_ridge.py"
    for _, row in pd.read_csv(out / "empirical_null_summary.csv").iterrows():
        code = f"{row.permutation}.{slug(row.statistic)}"
        add(f"D11.null.{code}.mean", f"Null mean, {row.permutation} permutation, {row.statistic}", row.null_mean, row.q025, row.q975, 510, method=f"{int(row.n_perm)} permutations through the full ridge pipeline", status="confirmed", output_path=out / "empirical_null_summary.csv", script=script)
        add(f"D11.null.{code}.sd", f"Null SD, {row.permutation}, {row.statistic}", row.null_sd, n=510, method="permutation", status="confirmed", output_path=out / "empirical_null_summary.csv", script=script)
        add(f"D11.null.{code}.p", f"Empirical p, {row.permutation}, {row.statistic}", row.p_empirical, n=510, method="(1+count)/(perms+1)", status="confirmed", output_path=out / "empirical_null_summary.csv", script=script)
        add(f"D11.null.{code}.z", f"Observed minus null mean in null SD units, {row.permutation}, {row.statistic}", row.z, n=510, method="permutation", status="confirmed", output_path=out / "empirical_null_summary.csv", script=script)
        add(f"D11.null.{code}.mil_percentile", f"Percentile of the saved MIL null rho -0.111 in this null, {row.permutation}", row.saved_mil_null_rho_percentile, n=510, method="permutation", status="confirmed", output_path=out / "empirical_null_summary.csv", script=script)
    for _, row in pd.read_csv(out / "leave_one_site_out.csv").iterrows():
        add(f"D09.loso.ridge.{row.site}", f"Ridge leave-one-site-out Spearman, site {row.site}", row.spearman, row.ci_lo, row.ci_hi, row.n, method="train on all other sites", status="confirmed", output_path=out / "leave_one_site_out.csv", script=script)
    s = json.loads((out / "ridge_summary.json").read_text())
    add("D09.ridge.ensemble", "Ridge ensemble Spearman, exact solver", s["ensemble_rho"], n=510, method="5 repeats", status="confirmed", output_path=out / "ridge_summary.json", script=script)
    add("D09.ridge.single_mean", "Ridge mean single-repeat Spearman", s["mean_single_repeat_rho"], n=510, method="5 repeats", status="confirmed", output_path=out / "ridge_summary.json", script=script)
    add("D09.ridge.loso_pooled", "Ridge leave-one-site-out pooled Spearman", s["loso_pooled_rho"], n=461, method="7 sites", status="confirmed", output_path=out / "ridge_summary.json", script=script)
    add("D10.ridge.random_partition", "Ridge Spearman over random site partitions", s["random_partition"]["rho_mean"], s["random_partition"]["q025"], s["random_partition"]["q975"], 510, method=f"{s['random_partition']['n']} random partitions, one repeat each", status="confirmed", output_path=out / "ridge_summary.json", script=script)
    add("D10.ridge.site_bootstrap", "Ridge Spearman, site bootstrap with complete refit (median)", s["site_bootstrap_refit"]["rho_median"], s["site_bootstrap_refit"]["q025"], s["site_bootstrap_refit"]["q975"], 510, method=f"{s['site_bootstrap_refit']['n']} resamples of 18 sites", status="confirmed", output_path=out / "ridge_summary.json", script=script)
    add("D09.equivalence", "Pearson of exact-solver and saved ridge OOF", s["equivalence"]["pearson_with_saved"], n=510, method="comparison", status="confirmed", output_path=out / "ridge_summary.json", script=script)
    mil = OUT_ROOT / "d09_d11_mil_refits"
    script_m = SCRIPTS / "mil_summary.py"
    if (mil / "mil_summary.json").exists():
        summary = json.loads((mil / "mil_summary.json").read_text())
        for key, value in summary.items():
            add(f"D10.mil.{key}", f"MIL refit summary: {key}", value, n=510, method="executed training source; see README", status="confirmed", output_path=mil / "mil_summary.json", script=script_m)
        for _, row in pd.read_csv(mil / "seed_replicates.csv").iterrows():
            add(f"D10.mil.seed{int(row.replicate)}.rho", f"MIL ensemble Spearman, replicate {int(row.replicate)}", row.ensemble_rho, n=510, method=row.source, status="confirmed", output_path=mil / "seed_replicates.csv", script=script_m)
        for _, row in pd.read_csv(mil / "leave_one_site_out_mil.csv").iterrows():
            add(f"D09.loso.mil.{row.site}", f"MIL leave-one-site-out Spearman, site {row.site}", row.rho_mean_prediction, row.rho_rep_min, row.rho_rep_max, row.n, method="3 seeds, mean prediction; bounds are per-seed min and max", status="confirmed", output_path=mil / "leave_one_site_out_mil.csv", script=script_m)
        for _, row in pd.read_csv(mil / "mil_permutation_rho.csv").iterrows():
            add(f"D11.mil.perm{int(row.permutation)}", f"MIL shuffled-label Spearman, permutation {int(row.permutation)}", row.rho, n=510, method="repeat-0 folds", status="confirmed", output_path=mil / "mil_permutation_rho.csv", script=script_m)
        repro = json.loads((mil / "repro_check.json").read_text())
        add("D10.mil.repro_max_abs_diff", "Maximum absolute difference, refit of saved fold 0", repro["max_abs_diff"], unit="patient", method="executed source, same seed", status="confirmed", output_path=mil / "repro_check.json", script=SCRIPTS / "mil_refits.py")


def others():
    # D12.
    out = OUT_ROOT / "d12_coupling"
    script = SCRIPTS / "d12_coupling.py"
    for _, row in pd.read_csv(out / "coupling_pairs.csv").iterrows():
        add(f"D12.{slug(row.pair)}.rna", f"RNA r, {row.pair}", row.rna_r, n=510, method="Pearson", status="confirmed", output_path=out / "coupling_pairs.csv", script=script)
        add(f"D12.{slug(row.pair)}.ridge", f"Independent ridge image r, {row.pair}", row.ridge_independent_r, n=510, method="Pearson of OOF", status="exploratory", output_path=out / "coupling_pairs.csv", script=script)
        add(f"D12.{slug(row.pair)}.diff", f"Image minus RNA r interval lower bound, {row.pair}", row.difference_lo, n=510, method="site bootstrap", status="exploratory", output_path=out / "coupling_pairs.csv", script=script)
        add(f"D12.{slug(row.pair)}.diff_hi", f"Image minus RNA r interval upper bound, {row.pair}", row.difference_hi, n=510, method="site bootstrap", status="exploratory", output_path=out / "coupling_pairs.csv", script=script)
        if pd.notna(row.get("mil_shared_trunk_r")):
            add(f"D12.{slug(row.pair)}.shared", f"Shared-trunk MIL r, {row.pair}", row.mil_shared_trunk_r, n=510, method="saved abmil-multi OOF", status="superseded", output_path=out / "coupling_pairs.csv", script=script)
    s = json.loads((out / "d12_summary.json").read_text())
    for key in ("calibration_slope", "calibration_intercept", "calibration_r", "n_uncoupled_pairs", "uncoupled_median_abs_image_r", "uncoupled_p90_abs_image_r"):
        add(f"D12.{key}", f"Random gene-set control: {key}", s[key], n=s["n_sets"], unit="gene set pair", method="ridge OOF", status="exploratory", output_path=out / "d12_summary.json", script=script)
    pair_table = pd.read_csv(out / "coupling_pairs.csv").set_index("pair")
    mil_heads = pd.read_csv(out / "mil_independent_heads.csv").set_index("head")
    add("D12.pt_fao.diff_ridge", "Independent ridge minus RNA r, PT~FAO", pair_table.loc["pt~fao", "ridge_independent_r"] - pair_table.loc["pt~fao", "rna_r"], n=510, method="rule threshold 0.15", status="exploratory", output_path=out / "coupling_pairs.csv", script=script)
    add("D12.pt_fao.diff_mil", "Independent MIL heads minus RNA r, PT~FAO", mil_heads.loc["fao", "independent_mil_r_with_pt"] - mil_heads.loc["fao", "rna_r_with_pt"], n=510, method="rule threshold 0.15", status="exploratory", output_path=out / "mil_independent_heads.csv", script=script)
    add("D12.pt_fao.calibration", "Control-line expected image r at the PT~FAO RNA r", pair_table.loc["pt~fao", "calibration_predicted_image_r"], n=s["n_sets"], unit="gene set pair", method="ridge OOF", status="exploratory", output_path=out / "coupling_pairs.csv", script=script)
    recovery = pd.read_csv(out / "ridge_independent_recovery.csv")
    for _, row in recovery.iterrows():
        add(f"D12.ridge_recovery.{row.target}", f"Independent ridge recovery, {row.target}", row.rho_recovery, n=510, method="same site folds", status="exploratory", output_path=out / "ridge_independent_recovery.csv", script=script)
    if (out / "mil_independent_heads.csv").exists():
        for _, row in pd.read_csv(out / "mil_independent_heads.csv").iterrows():
            add(f"D12.mil.{row['head']}.r", f"Independent MIL head r with PT head, {row['head']}", row.independent_mil_r_with_pt, n=510, method="single-output MIL, 10 fits", status="exploratory", output_path=out / "mil_independent_heads.csv", script=script)
            add(f"D12.mil.{row['head']}.rho", f"Independent MIL recovery, {row['head']}", row.recovery_rho, n=510, method="single-output MIL, 10 fits", status="exploratory", output_path=out / "mil_independent_heads.csv", script=script)
    # D14.
    out = OUT_ROOT / "d14_pt_definitions"
    script = SCRIPTS / "d14_pt_definitions.py"
    for _, row in pd.read_csv(out / "pt_definitions.csv").iterrows():
        add(f"D14.{slug(row.definition)}.tcga", f"TCGA HR, {row.definition}", row.tcga_hr, row.tcga_lo, row.tcga_hi, row.tcga_n, row.tcga_events, method="Cox M3 covariates", status="exploratory", output_path=out / "pt_definitions.csv", script=script)
        add(f"D14.{slug(row.definition)}.cptac", f"CPTAC HR, {row.definition}", row.cptac_hr, row.cptac_lo, row.cptac_hi, row.cptac_n, row.cptac_events, method="Cox, log2(TPM+1)", status="exploratory", output_path=out / "pt_definitions.csv", script=script)
        add(f"D14.{slug(row.definition)}.image", f"Ridge image recovery, {row.definition}", row.image_rho_ridge, n=510, method="same site folds", status="exploratory", output_path=out / "pt_definitions.csv", script=script)
        add(f"D14.{slug(row.definition)}.r", f"Pearson with frozen score, TCGA, {row.definition}", row.pearson_with_frozen_tcga, n=533, unit="tumor", method="Pearson", status="descriptive", output_path=out / "pt_definitions.csv", script=script)
    for _, row in pd.read_csv(out / "pt_gene_wise_hr.csv").iterrows():
        add(f"D14.gene.{row.gene}.tcga", f"TCGA HR for {row.gene} alone", row.tcga_hr, row.tcga_lo, row.tcga_hi, 483, 164, method="Cox M3 covariates", status="descriptive", output_path=out / "pt_gene_wise_hr.csv", script=script)
    joint = pd.read_csv(out / "subscore_joint_model.csv", index_col=0)
    for term, row in joint.iterrows():
        add(f"D14.joint.{term}", f"Joint model HR, {term} sub-score (post hoc split)", row.hr, row.lo, row.hi, 483, 164, method="Cox M3 covariates", status="exploratory", output_path=out / "subscore_joint_model.csv", script=script)
    random_summary = json.loads((out / "random_set_summary.json").read_text())
    for key, value in random_summary.items():
        add(f"D14.random.{key}", f"Random gene-set control: {key}", value, n=random_summary["n_sets"] if "random" in key else "", method="post hoc negative control", status="exploratory", output_path=out / "random_set_summary.json", script=SCRIPTS / "d14_random_sets.py")
    add("D14.random.hr_interval", "Random gene-set HR, 95 percent range", random_summary["random_hr_median"], random_summary["random_hr_q025"], random_summary["random_hr_q975"], random_summary["n_sets"], unit="gene set", method="post hoc negative control", status="exploratory", output_path=out / "random_set_summary.json", script=SCRIPTS / "d14_random_sets.py")
    add("D14.random.pt_given_global", "PT HR conditional on the global score", random_summary["hr_pt_given_global"], random_summary["hr_pt_given_global_lo"], random_summary["hr_pt_given_global_hi"], random_summary["n"], random_summary["events"], method="Cox M3 covariates plus global score", status="exploratory", output_path=out / "random_set_summary.json", script=SCRIPTS / "d14_random_sets.py")
    add("D14.random.cptac_pt_given_global", "CPTAC PT HR conditional on the global score", random_summary["cptac_hr_pt_given_global"], random_summary["cptac_hr_pt_given_global_lo"], random_summary["cptac_hr_pt_given_global_hi"], 104, 21, method="Cox", status="exploratory", output_path=out / "random_set_summary.json", script=SCRIPTS / "d14_random_sets.py")
    # D15.
    out = OUT_ROOT / "d15_module_axes"
    script = REPO / "ccrcc_analysis" / "module_axes.py"
    for _, row in pd.read_csv(out / "module_axes.csv").iterrows():
        add(f"D15.{row.axis}.adj_fixed", f"PT~{row.axis} adjusted, no mirror", row.r_adj_fixed, n=row.n, unit="tumor", method="partial Pearson", status="descriptive", output_path=out / "module_axes.csv", script=script)
        add(f"D15.{row.axis}.amp_leave_out", f"PT~{row.axis} adjusted, leave-axis-out amplitude", row.r_adj_amplitude_leave_out, n=row.n, unit="tumor", method="partial Pearson", status="descriptive", output_path=out / "module_axes.csv", script=script)
        add(f"D15.{row.axis}.adj_original", f"PT~{row.axis} adjusted, original covariate", row.r_adj, n=row.n, unit="tumor", method="partial Pearson", status="superseded" if row.axis in ("immune", "stromal") else "descriptive", output_path=out / "module_axes.csv", script=script)
        add(f"D15.{row.axis}.amp_self", f"PT~{row.axis} adjusted, self-inclusive amplitude", row.r_adj_amplitude, n=row.n, unit="tumor", method="partial Pearson", status="superseded", output_path=out / "module_axes.csv", script=script)
    # D16.
    out = OUT_ROOT / "d16_two_axis"
    script = SCRIPTS / "d19_d20_d16.py"
    for _, row in pd.read_csv(out / "two_axis_models.csv").dropna(subset=["HR"]).iterrows():
        add(f"D16.{slug(row.model)}.{slug(row.term)}", f"HR {row.term}, {row.model}", row.HR, row.lo, row.hi, row.n, row.events, method="Cox M3 covariates", status="descriptive", output_path=out / "two_axis_models.csv", script=script)
    # D18.
    out = OUT_ROOT / "d18_buttner"
    script = SCRIPTS / "d18_buttner.py"
    for _, row in pd.read_csv(out / "cox_models.csv").iterrows():
        add(f"D18.{slug(row.model)}.{row.term}", f"HR {row.term}, {row.model}", row.HR, row.lo, row.hi, row.n, row.events, method="Cox M3 covariates", status="exploratory", output_path=out / "cox_models.csv", script=script)
    for _, row in pd.read_csv(out / "equivalence_contrasts.csv").iterrows():
        add(f"D18.dc.{slug(row.contrast)}", f"OOB delta C, {row.contrast}", row["mean"], row.ci95_lo, row.ci95_hi, row.n, row.events, method="400 resamples", status="exploratory", output_path=out / "equivalence_contrasts.csv", script=script)
        add(f"D18.dc90lo.{slug(row.contrast)}", f"90 percent lower bound, {row.contrast}", row.ci90_lo, n=row.n, events=row.events, method="400 resamples, margin 0.01", status="exploratory", output_path=out / "equivalence_contrasts.csv", script=script)
        add(f"D18.dc90hi.{slug(row.contrast)}", f"90 percent upper bound, {row.contrast}", row.ci90_hi, n=row.n, events=row.events, method="400 resamples, margin 0.01", status="exploratory", output_path=out / "equivalence_contrasts.csv", script=script)
    checks = pd.read_csv(out / "buttner_checks.csv", header=None, index_col=0)[1]
    for key, value in checks.items():
        add(f"D18.check.{key}", f"Buttner check: {key}", float(value), method="see script", status="descriptive", output_path=out / "buttner_checks.csv", script=script)
    # D19.
    out = OUT_ROOT / "d19_module_coordination"
    script = SCRIPTS / "d19_d20_d16.py"
    for _, row in pd.read_csv(out / "module_coordination_summary.csv").iterrows():
        code = f"{row.module}.{slug(row.design)}"
        add(f"D19.{code}.malignant", f"Malignant mean coordination, {row.module}, {row.design}", row.malignant_mean, n=7, unit="patient", method="mean |r|", status="descriptive", output_path=out / "module_coordination_summary.csv", script=script)
        add(f"D19.{code}.normal", f"Normal mean coordination, {row.module}, {row.design}", row.normal_mean, n=3, unit="donor", method="mean |r|", status="descriptive", output_path=out / "module_coordination_summary.csv", script=script)
        add(f"D19.{code}.above", f"Malignant units above all normal, {row.module}, {row.design}", row.malignant_above_all_normal, n=7, unit="patient", method="count", status="descriptive", output_path=out / "module_coordination_summary.csv", script=script)
        add(f"D19.{code}.p", f"Exact one-sided p, {row.module}, {row.design}", row.exact_p_one_sided, n=10, unit="patient/donor", method="exact MWU", status="descriptive", output_path=out / "module_coordination_summary.csv", script=script)
    for _, row in pd.read_csv(out / "saved_panel_reproduction.csv").iterrows():
        status = "superseded" if row.module == "glycolysis" else "descriptive"
        add(f"D19.saved.{row.module}.malignant", f"Saved-panel malignant mean, {row.module}", row.malignant_mean, n=7, unit="patient", method="reproduces the artifact", status=status, output_path=out / "saved_panel_reproduction.csv", script=script)
        add(f"D19.saved.{row.module}.normal", f"Saved-panel normal mean, {row.module}", row.normal_mean, n=3, unit="donor", method="reproduces the artifact", status=status, output_path=out / "saved_panel_reproduction.csv", script=script)
        add(f"D19.saved.{row.module}.p", f"Saved-panel exact p, {row.module}", row.exact_p, n=10, unit="patient/donor", method="reproduces the artifact", status=status, output_path=out / "saved_panel_reproduction.csv", script=script)
    # D20.
    out = OUT_ROOT / "d20_purity_models"
    for _, row in pd.read_csv(out / "pt_hr_by_purity_handling.csv").iterrows():
        add(f"D20.{slug(row.model)}", f"PT HR, {row.model}", row.HR, row.lo, row.hi, row.n, row.events, method="Cox", status="exploratory", output_path=out / "pt_hr_by_purity_handling.csv", script=script)
    missing = pd.read_csv(out / "absolute_missingness.csv", header=None, index_col=0)[1]
    for key, value in missing.items():
        add(f"D20.missing.{key}", f"ABSOLUTE missingness: {key}", float(value), method="descriptive", status="descriptive", output_path=out / "absolute_missingness.csv", script=script)
    # D08.
    out = OUT_ROOT / "d08_network"
    script = SCRIPTS / "d08_network.py"
    for _, row in pd.read_csv(out / "contrast_counts.csv").iterrows():
        add(f"D08.{row.contrast}.rewired", f"Rewired genes on disk, {row.contrast}", row.rewired, n=row.genes, unit="gene", method="count from results CSV", status="confirmed", output_path=out / "contrast_counts.csv", script=script)
        add(f"D08.{row.contrast}.silent", f"Silent shifters on disk, {row.contrast}", row.silent_shifters, n=row.genes, unit="gene", method="count from results CSV", status="confirmed", output_path=out / "contrast_counts.csv", script=script)
        add(f"D08.{row.contrast}.readme_rewired", f"Rewired genes stated in README, {row.contrast}", row.readme_rewired, unit="gene", method="README table", status="superseded", output_path=out / "contrast_counts.csv", script=script)
        add(f"D08.{row.contrast}.readme_silent", f"Silent shifters stated in README, {row.contrast}", row.readme_silent, unit="gene", method="README table", status="superseded", output_path=out / "contrast_counts.csv", script=script)
    for _, row in pd.read_csv(out / "immune_enrichment.csv").iterrows():
        add(f"D08.enrich.{slug(row.list)}.{row.marker_set}.or", f"Odds ratio, {row.list} in {row.marker_set} markers", row.odds_ratio, n=row.universe, unit="gene", method="hypergeometric", status="exploratory", output_path=out / "immune_enrichment.csv", script=script)
        add(f"D08.enrich.{slug(row.list)}.{row.marker_set}.overlap", f"Overlap, {row.list} and {row.marker_set} markers", row.overlap, n=row.universe, unit="gene", method="hypergeometric", status="exploratory", output_path=out / "immune_enrichment.csv", script=script)
        add(f"D08.enrich.{slug(row.list)}.{row.marker_set}.q", f"q, {row.list} in {row.marker_set} markers", row.q, n=row.universe, unit="gene", method="BH", status="exploratory", output_path=out / "immune_enrichment.csv", script=script)
    summary = json.loads((out / "d08_summary.json").read_text())["benchmark_head"]
    for key in ("benchmark_score", "auroc", "sensitivity", "null_fpr", "de_fcr", "comp_fcr"):
        add(f"D08.benchmark.{key}", f"Benchmark at HEAD: {key}", summary[key], unit="simulation", method="benchmark.evaluate()", status="confirmed", output_path=out / "d08_summary.json", script=script)
    for key, value in (("benchmark_score", 0.5684), ("sensitivity", 0.3333), ("null_fpr", 0.0230)):
        add(f"D08.readme.{key}", f"Benchmark value in README: {key}", value, unit="simulation", method="README table", status="superseded", output_path=REPO / "README.md", script="")
    for _, row in pd.read_csv(out / "split_half_stability.csv").iterrows():
        add(f"D08.split{int(row.split)}.jaccard", f"Jaccard of rewired calls between random halves, split {int(row.split)}", row.jaccard_rewired, unit="gene", method="grade contrast", status="exploratory", output_path=out / "split_half_stability.csv", script=script)
    half = pd.read_csv(out / "split_half_stability.csv")
    add("D08.split.mean_jaccard", "Mean Jaccard of rewired calls between random halves", half.jaccard_rewired.mean(), n=len(half), unit="split", method="grade contrast", status="exploratory", output_path=out / "split_half_stability.csv", script=script)
    add("D08.split.max_jaccard", "Maximum Jaccard of rewired calls between random halves", half.jaccard_rewired.max(), n=len(half), unit="split", method="grade contrast", status="exploratory", output_path=out / "split_half_stability.csv", script=script)
    add("D08.split.max_calls", "Maximum rewired calls in a half", max(half.rewired_a.max(), half.rewired_b.max()), n=len(half), unit="split", method="grade contrast", status="exploratory", output_path=out / "split_half_stability.csv", script=script)
    # Misc.
    out = OUT_ROOT / "misc_verification"
    script = SCRIPTS / "misc_verification.py"
    d21 = json.loads((out / "d21_tile_sampling.json").read_text())
    for key in ("fraction_min", "fraction_max", "spearman_fraction_vs_abs_residual", "spearman_fraction_vs_rna_pt", "spearman_fraction_vs_image_pt"):
        add(f"D21.{key}", f"Tile sampling: {key}", d21[key], n=d21["n"], method="embedding log", status="descriptive", output_path=out / "d21_tile_sampling.json", script=script)
    d25 = json.loads((out / "d25_label_standardization.json").read_text())
    for key in ("mean_fold_rho_fold_safe", "mean_fold_rho_transductive", "max_abs_fold_difference"):
        add(f"D25.{key}", f"Label standardization: {key}", d25[key], n=510, method="ridge, 25 folds", status="confirmed", output_path=out / "d25_label_standardization.json", script=script)
    d26 = json.loads((out / "d26_selection.json").read_text())
    for key in ("manifest_patients", "excluded", "pt_mean_included", "pt_mean_excluded", "mwu_p", "event_rate_included", "event_rate_excluded"):
        add(f"D26.{key}", f"Slide selection: {key}", d26[key], n=d26["rna_patients"], method="manifest versus labels", status="confirmed", output_path=out / "d26_selection.json", script=script)
    d27 = json.loads((out / "d27_blinding.json").read_text())
    add("D27.tracked_owner_files", "Owner-only packet files tracked in git", d27["tracked_owner_files"], unit="file", method="git ls-files", status="confirmed", output_path=out / "d27_blinding.json", script=script)
    add("D27.reviewer_features", "Features in the 25 reviewer annotation files", d27["reviewer_annotations_features"], n=d27["reviewer_geojson_files"], unit="file", method="GeoJSON count", status="confirmed", output_path=out / "d27_blinding.json", script=script)
    # Regenerated CPTAC correlations and classifier concordance (D30, D17).
    rerun = OUT_ROOT / "d30_rerun"
    for claim_id, description, value, n, path in (("D30.adj.immotion_angio.log2", "CPTAC PT~IMmotion angiogenesis, adjusted, log2(TPM+1)", 0.471, 109, rerun / "published_alignment" / "published_alignment_report.md"),
                                                  ("D30.adj.immotion_angio.linear", "CPTAC PT~IMmotion angiogenesis, adjusted, repository linear scale", 0.060, 109, ART / "published_alignment_report.md"),
                                                  ("D30.endothelial.log2", "CPTAC PT~endothelial, adjusted, log2(TPM+1)", 0.446, 109, rerun / "therapeutic_axes" / "therapeutic_axes_report.md"),
                                                  ("D30.endothelial.linear", "CPTAC PT~endothelial, adjusted, repository linear scale", 0.024, 109, ART / "therapeutic_axes_report.md"),
                                                  ("D30.ari.log2", "TCGA to CPTAC cluster ARI, log2(TPM+1)", 0.46, 110, OUT_ROOT / "d17_regenerated" / "classifier_states" / "classifier_states_report.md"),
                                                  ("D30.ari.linear", "TCGA to CPTAC cluster ARI, repository linear scale", 0.33, 110, ART / "classifier_states_report.md")):
        add(claim_id, description, value, n=n, unit="tumor", method="read from the report at output_path", status="invalid" if "linear" in claim_id else "exploratory", output_path=path, script=REPO / "ccrcc_analysis" / "cptac_io.py")
    for _, row in pd.read_csv(out / "d29_margin_sensitivity.csv").iterrows():
        add(f"D29.{row.contrast}.{row.margin_sd}", f"Silent shifters recomputed at margin {row.margin_sd} SD, {row.contrast}", row.silent_shifter_recomputed, unit="gene", method="saved rewiring calls, TOST recomputed", status="exploratory", output_path=out / "d29_margin_sensitivity.csv", script=script)
    # Originals on record.
    original = [("orig.H1.spearman", "Saved MIL H1 Spearman", 0.4789, 0.4103, 0.5390, 510, "", "confirmed", XPS / "h1_recovery.csv"),
                ("orig.H1.r2", "Saved MIL H1 R2", 0.2408, "", "", 510, "", "confirmed", XPS / "h1_recovery.csv"),
                ("orig.H1.ridge", "Saved ridge Spearman", 0.457, "", "", 510, "", "confirmed", XPS / "ridge_recovery.csv"),
                ("orig.H1.null_rho", "Saved single shuffled-label MIL Spearman", -0.111, -0.214, -0.025, 510, "", "confirmed", XPS / "null_recovery.csv"),
                ("orig.H3.pt_fao_image", "Saved multi-head image PT~FAO r", 0.9163, "", "", 510, "", "superseded", XPS / "oof_abmil-multi.csv"),
                ("orig.D01.rewired", "Saved patient-level rewired genes", 491, "", "", 10, "", "invalid", ART / "scrna_patient_level_report.md"),
                ("orig.D01.split_naive", "Saved panel-split naive fraction", 0.601, "", "", 10, "", "invalid", ART / "scrna_panel_split_report.md"),
                ("orig.D01.split_split", "Saved panel-split split fraction", 0.527, "", "", 10, "", "invalid", ART / "scrna_panel_split_report.md"),
                ("orig.cptac.linear", "HEAD CPTAC no-FBP1 RNA adjusted HR", 0.586, 0.347, 0.990, 104, 21, "invalid", ART / "cptac_external_report.md"),
                ("orig.tcga.m3", "TCGA PT HR M3, HEAD", 0.637, 0.551, 0.736, 483, 164, "exploratory", ART / "survival_full_report.md"),
                ("orig.tcga.m5", "TCGA PT HR within M5 (PT, HIF/glycolysis, FBP1), HEAD", 0.637, 0.492, 0.825, 483, 164, "exploratory", ART / "survival_full_report.md"),
                ("orig.provenance.hr", "PROVENANCE headline HR", 0.644, 0.554, 0.749, 529, 173, "superseded", REPO / "PROVENANCE.md"),
                ("orig.audit.cptac_shift", "Audit: CPTAC normals above tumors in tumor SD, computed on the linear score", 8.9, "", "", 75, "", "invalid", REPO / "research_review/03_statistical_defects.md"),
                ("orig.audit.bound", "Audit first-order bound", 0.11, "", "", 110, "", "invalid", REPO / "research_review/03_statistical_defects.md"),
                ("orig.audit.lso", "Audit: leave-self-out rewired genes", 0, "", "", 10, "", "descriptive", REPO / "research_review/03_statistical_defects.md"),
                ("orig.audit.null_proxy_mean", "Audit ridge null proxy mean, fixed alpha", -0.017, -0.135, 0.091, 510, "", "superseded", REPO / "research_review/03_statistical_defects.md")]
    for claim_id, description, value, lo, hi, n, events, status, path in original:
        add(claim_id, description, value, lo, hi, n, events, method="original on record", status=status, output_path=path, script="")


def stage2():
    """Stage 2 (Section IV.B): third cohort, sites, axes, flag and swap, extras, slide texture. Everything is exploratory unless a dated spec fixed it and the source is deterministic."""
    # S2A
    out = OUT_ROOT / "s2a_third_cohort"
    script = SCRIPTS / "s2a_third_cohort.py"
    est = pd.read_csv(out / "survival_estimates.csv")
    for _, r in est.iterrows():
        status = "confirmed" if (r.cohort == "E-MTAB-1980" and r.score == "PT 10 genes" and r.method == "Cox unpenalized") else ("exploratory" if r.cohort == "E-MTAB-1980" else "confirmed")
        add(f"S2A.{slug(r.cohort)}.{slug(r.score)}.{slug(r.method)}", f"{r.cohort} HR per SD, {r.score}, {r.method}", r.HR, r.lo, r.hi, r.n, r.events, method=r.method, status=status, output_path=out / "survival_estimates.csv", script=script)
        if pd.notna(r.get("ph_p_score")):
            add(f"S2A.{slug(r.cohort)}.{slug(r.score)}.{slug(r.method)}.ph", f"{r.cohort} PH test p, {r.score}, {r.method}", r.ph_p_score, n=r.n, events=r.events, method="Schoenfeld, rank", status="exploratory", output_path=out / "survival_estimates.csv", script=script)
        if pd.notna(r.get("c")):
            add(f"S2A.{slug(r.cohort)}.{slug(r.score)}.{slug(r.method)}.c", f"{r.cohort} in-sample C, {r.score}, {r.method}", r.c, n=r.n, events=r.events, method="Cox", status="exploratory", output_path=out / "survival_estimates.csv", script=script)
        add(f"S2A.{slug(r.cohort)}.{slug(r.score)}.{slug(r.method)}.epv", f"{r.cohort} events per parameter, {r.score}, {r.method}", r.events_per_parameter, n=r.n, events=r.events, method="events over parameters", status="descriptive", output_path=out / "survival_estimates.csv", script=script)
    decision = json.loads((out / "decision.json").read_text())
    for key in ("tcga_hr_same_form", "q_vs_tcga", "q_vs_tcga_p", "loo_hr_min", "loo_hr_max"):
        add(f"S2A.decision.{key}", f"E-MTAB-1980 decision output: {key}", decision[key], n=decision["n"], events=decision["events"], method="spec S2A", status="exploratory", output_path=out / "decision.json", script=script)
    for _, r in pd.read_csv(out / "joint_pt_distal.csv").iterrows():
        add(f"S2A.joint.{slug(r.cohort)}.{r.term}", f"{r.cohort} joint model HR, {r.term}", r.HR, r.lo, r.hi, r.n, r.events, method="Cox with PT and distal comparator", status="exploratory", output_path=out / "joint_pt_distal.csv", script=script)
        add(f"S2A.joint.{slug(r.cohort)}.r", f"{r.cohort} Pearson PT with distal comparator on the joint-model patients", r.r_pt_distal, n=r.n, unit="tumor", method="Pearson", status="descriptive", output_path=out / "joint_pt_distal.csv", script=script)
    for _, r in pd.read_csv(out / "pooled_exploratory.csv").iterrows():
        code = f"S2A.pooled.{slug(r.score)}.{r.method}"
        add(code + ".hk", f"Pooled HR, {r.score}, {r.method}, Hartung-Knapp interval", r.HR, r.lo_hk, r.hi_hk, n=r.k, unit="cohort", method="inverse variance, exploratory", status="exploratory", output_path=out / "pooled_exploratory.csv", script=script)
        add(code + ".wald", f"Pooled HR, {r.score}, {r.method}, Wald interval", r.HR, r.lo_wald, r.hi_wald, n=r.k, unit="cohort", method="inverse variance, exploratory", status="exploratory", output_path=out / "pooled_exploratory.csv", script=script)
        add(code + ".pi", f"Pooled HR prediction interval, {r.score}, {r.method}", r.HR, r.pi_lo, r.pi_hi, n=r.k, unit="cohort", method="t on k-2 df, exploratory", status="exploratory", output_path=out / "pooled_exploratory.csv", script=script)
        add(code + ".tau2", f"tau squared, {r.score}, {r.method}", r.tau2, r.tau2_lo, r.tau2_hi, n=r.k, unit="cohort", method="Q-profile interval", status="exploratory", output_path=out / "pooled_exploratory.csv", script=script)
        add(code + ".I2", f"I squared, {r.score}, {r.method}", r.I2, n=r.k, unit="cohort", method="generalized", status="exploratory", output_path=out / "pooled_exploratory.csv", script=script)
        add(code + ".Q", f"Q, {r.score}, {r.method}", r.Q, n=r.k, unit="cohort", method="Cochran", status="exploratory", output_path=out / "pooled_exploratory.csv", script=script)
        add(code + ".Qp", f"Q p, {r.score}, {r.method}", r.Q_p, n=r.k, unit="cohort", method="chi square", status="exploratory", output_path=out / "pooled_exploratory.csv", script=script)
    r = pd.read_csv(out / "nephron_index_conditional.csv").iloc[0]
    add("S2A.index.spearman", "E-MTAB-1980 Spearman PT with nephron index", r.spearman_pt_index, r.rho_lo, r.rho_hi, r.n_rho, unit="tumor", method="2000 patient bootstrap", status="exploratory", output_path=out / "nephron_index_conditional.csv", script=script)
    add("S2A.index.hr", "E-MTAB-1980 PT HR with nephron index in the model", r.hr_adj, r.hr_adj_lo, r.hr_adj_hi, r.n, r.events, method="Cox", status="exploratory", output_path=out / "nephron_index_conditional.csv", script=script)
    add("S2A.index.attenuation", "E-MTAB-1980 log-HR attenuation by nephron index", r.attenuation, n=r.n, events=r.events, method="same patients", status="exploratory", output_path=out / "nephron_index_conditional.csv", script=script)
    for _, r in pd.read_csv(out / "pt_axes_emtab.csv").iterrows():
        add(f"S2A.axis.{slug(r.axis)}", f"E-MTAB-1980 Pearson PT with {r.axis}", r.r, r.lo, r.hi, r.n, unit="tumor", method="2000 patient bootstrap, gene z recomputed", status="exploratory", output_path=out / "pt_axes_emtab.csv", script=script)
    for _, r in pd.read_csv(out / "frozen_tcga_model_transport.csv").iterrows():
        code = f"S2A.frozen.{slug(r.cohort)}"
        add(code + ".delta_c", f"{r.cohort} delta C from frozen TCGA coefficients", r.delta_c, r.delta_lo, r.delta_hi, r.n, r.events, method="2000 patient bootstrap", status="exploratory", output_path=out / "frozen_tcga_model_transport.csv", script=script)
        add(code + ".c_clinical", f"{r.cohort} C, frozen clinical model", r.c_clinical_frozen, n=r.n, events=r.events, method="concordance", status="exploratory", output_path=out / "frozen_tcga_model_transport.csv", script=script)
        add(code + ".c_full", f"{r.cohort} C, frozen model with PT", r.c_full_frozen, n=r.n, events=r.events, method="concordance", status="exploratory", output_path=out / "frozen_tcga_model_transport.csv", script=script)
        add(code + ".slope", f"{r.cohort} calibration slope of the frozen model", r.calibration_slope, r.slope_lo, r.slope_hi, r.n, r.events, method="Cox on the linear predictor", status="exploratory", output_path=out / "frozen_tcga_model_transport.csv", script=script)
    r = pd.read_csv(out / "oob_delta_c_emtab.csv").iloc[0]
    add("S2A.oob_delta_c", "E-MTAB-1980 out-of-bag delta C, PT beyond clinical", r.delta_c, r.lo, r.hi, r.n, r.events, method=f"{int(r.resamples)} usable resamples", status="exploratory", output_path=out / "oob_delta_c_emtab.csv", script=script)
    rs = json.loads((out / "random_set_summary.json").read_text())
    add("S2A.random.median", "Random 10-gene score HR median, E-MTAB-1980", rs["median_hr"], rs["q025"], rs["q975"], n=rs["reps"], unit="gene set", method="2000 random sets, adjusted Cox", status="exploratory", output_path=out / "random_set_summary.json", script=script)
    add("S2A.random.pt_percentile", "PT HR percentile among random sets", rs["pt_percentile"], n=rs["reps"], unit="gene set", method="empirical", status="exploratory", output_path=out / "random_set_summary.json", script=script)
    add("S2A.random.comparator_percentile", "Distal comparator HR percentile among random sets", rs["comparator_percentile"], n=rs["reps"], unit="gene set", method="empirical", status="exploratory", output_path=out / "random_set_summary.json", script=script)
    for _, r in pd.read_csv(out / "flag_rate_matched.csv").iterrows():
        add(f"S2A.flag.{slug(r.subset)}", f"E-MTAB-1980 PT HR, {r.subset}", r.HR, r.lo, r.hi, r.n, r.events, method="Cox, descriptive", status="descriptive", output_path=out / "flag_rate_matched.csv", script=script)
    d = json.loads((out / "descriptive.json").read_text())
    for key in ("auc_pt_ccA", "logrank_p_tertiles", "median_followup_alive_months", "stage_high_share", "grade_high_share"):
        add(f"S2A.descriptive.{key}", f"E-MTAB-1980 descriptive: {key}", d[key], n=d["km_n"], unit="tumor", method="descriptive", status="descriptive", output_path=out / "descriptive.json", script=script)
    for _, r in pd.read_csv(out / "khalil_abstract_values.csv").iterrows():
        add(f"S2A.khalil.{slug(r.quantity)}", f"Khalil and Hamdan 2026: {r.quantity}", r.value, unit="cohort", method="read from the PubMed abstract, not recomputed", status="descriptive", output_path=out / "khalil_abstract_values.csv", script="")
    for deaths, power in ((20, 0.49), (25, 0.58)):
        add(f"S2A.power.{deaths}", f"Power for a true HR of 0.65 per SD at {deaths} deaths, two-sided 5 percent, written in the specification before outcomes were read", power, events=deaths, method="Phi(0.431 sqrt(E) - 1.96)", status="descriptive", output_path=OUT_ROOT / "s2a_third_cohort" / "SPEC_2026-11-05_S2A.md", script="")
    # S2B
    out = OUT_ROOT / "s2b_site_heterogeneity"
    script = SCRIPTS / "s2b_site_heterogeneity.py"
    for _, r in pd.read_csv(out / "site_spearman.csv").iterrows():
        add(f"S2B.site.{r.predictor}.{r.site}", f"Within-site Spearman, {r.predictor}, site {r.site}", r.spearman, n=r.n, method="saved site-held-out predictions", status="exploratory", output_path=out / "site_spearman.csv", script=script)
    for _, r in pd.read_csv(out / "site_hr_lp.csv").iterrows():
        add(f"S2B.hr.{r.site}", f"PT HR within site {r.site}, with fixed clinical linear predictor", r.HR, r.lo, r.hi, r.n, r.deaths, method="Cox", status="exploratory", output_path=out / "site_hr_lp.csv", script=script)
    for _, r in pd.read_csv(out / "site_hr_full_covariates.csv").iterrows():
        add(f"S2B.hr_full.{r.site}", f"PT HR within site {r.site}, all covariates free", r.HR, r.lo, r.hi, r.n, r.deaths, method="Cox", status="exploratory", output_path=out / "site_hr_full_covariates.csv", script=script)
        add(f"S2B.hr_full_firth.{r.site}", f"PT HR within site {r.site}, all covariates free, Firth", r.HR_firth, n=r.n, events=r.deaths, method="Firth", status="exploratory", output_path=out / "site_hr_full_covariates.csv", script=script)
    for _, r in pd.read_csv(out / "meta_results.csv").iterrows():
        code = f"S2B.meta.{slug(r.analysis)}.{r.method}"
        add(code + ".hk", f"{r.analysis}, {r.method}, Hartung-Knapp", r.estimate, r.lo_hk, r.hi_hk, n=r.k, unit="site", method="random effects", status="exploratory", output_path=out / "meta_results.csv", script=script)
        add(code + ".wald", f"{r.analysis}, {r.method}, Wald", r.estimate, r.lo_wald, r.hi_wald, n=r.k, unit="site", method="random effects", status="exploratory", output_path=out / "meta_results.csv", script=script)
        add(code + ".pi", f"{r.analysis}, {r.method}, prediction interval", r.estimate, r.pi_lo, r.pi_hi, n=r.k, unit="site", method="t on k-2 df", status="exploratory", output_path=out / "meta_results.csv", script=script)
        add(code + ".tau2", f"{r.analysis}, {r.method}, tau squared", r.tau2, r.tau2_lo, r.tau2_hi, n=r.k, unit="site", method="Q-profile interval", status="exploratory", output_path=out / "meta_results.csv", script=script)
        add(code + ".I2", f"{r.analysis}, {r.method}, I squared", r.I2, n=r.k, unit="site", method="generalized", status="exploratory", output_path=out / "meta_results.csv", script=script)
        add(code + ".Q", f"{r.analysis}, {r.method}, Q", r.Q, n=r.k, unit="site", method="Cochran", status="exploratory", output_path=out / "meta_results.csv", script=script)
        add(code + ".Qp", f"{r.analysis}, {r.method}, Q p", r.Q_p, n=r.k, unit="site", method="chi square", status="exploratory", output_path=out / "meta_results.csv", script=script)
    one = json.loads((out / "labels.json").read_text())["one_stage"]
    add("S2B.one_stage.all", "PT HR, site strata, all 483 patients", one["hr_common_all_sites"], one["lo"], one["hi"], one["n_all"], one["events_all"], method="stratified Cox", status="exploratory", output_path=out / "labels.json", script=script)
    add("S2B.one_stage.eligible", "PT HR, site strata, eligible sites", one["hr_common_eligible"], n=one["n_eligible"], events=one["events_eligible"], method="stratified Cox", status="exploratory", output_path=out / "labels.json", script=script)
    add("S2B.one_stage.lr", "LR statistic, PT by site interaction", one["lr_interaction"], n=one["n_eligible"], events=one["events_eligible"], method=f"chi square on {one['lr_df']} df", status="exploratory", output_path=out / "labels.json", script=script)
    add("S2B.one_stage.lr_p", "LR p, PT by site interaction", one["lr_p"], n=one["n_eligible"], events=one["events_eligible"], method=f"chi square on {one['lr_df']} df", status="exploratory", output_path=out / "labels.json", script=script)
    for _, r in pd.read_csv(out / "post_hoc_leave_one_site_out.csv").iterrows():
        code = f"S2B.posthoc.{slug(r.analysis)}.{r.left_out}"
        add(code, f"Post hoc, {r.analysis}, without {r.left_out}", r.estimate, r.lo_hk, r.hi_hk, n=r.k, unit="site", method="REML, Hartung-Knapp, post hoc", status="exploratory", output_path=out / "post_hoc_leave_one_site_out.csv", script=SCRIPTS / "s2b_post_hoc.py")
        add(code + ".I2", f"Post hoc I squared, {r.analysis}, without {r.left_out}", r.I2, n=r.k, unit="site", method="post hoc", status="exploratory", output_path=out / "post_hoc_leave_one_site_out.csv", script=SCRIPTS / "s2b_post_hoc.py")
    # S2C
    out = OUT_ROOT / "s2c_module_axes"
    script = SCRIPTS / "s2c_module_axes.py"
    for _, r in pd.read_csv(out / "axes_intervals.csv").iterrows():
        code = f"S2C.{r.cohort}.{r.axis}.{r.version}"
        add(code, f"{r.cohort} PT with {r.axis}, version {r.version}", r.r, r.lo, r.hi, r.n, unit="tumor", method="Pearson or partial, 2000 patient bootstrap", status="exploratory", output_path=out / "axes_intervals.csv", script=script)
        add(code + ".sim", f"{r.cohort} PT with {r.axis}, version {r.version}, simultaneous interval", r.r, r.sim_lo, r.sim_hi, r.n, unit="tumor", method="max studentized bootstrap in family", status="exploratory", output_path=out / "axes_intervals.csv", script=script)
        add(code + ".q_by", f"{r.cohort} PT with {r.axis}, version {r.version}, BY q", r.q_by, n=r.n, unit="tumor", method="BY in family", status="exploratory", output_path=out / "axes_intervals.csv", script=script)
    for _, r in pd.read_csv(out / "random_reference.csv").iterrows():
        code = f"S2C.random.{r.cohort}.{r.axis}"
        add(code, f"{r.cohort} random-set r with PT, size {r.set_size}", r.random_median, r.random_q025, r.random_q975, n=2000, unit="gene set", method="random sets, mean log2 TPM at least 1", status="exploratory", output_path=out / "random_reference.csv", script=script)
        add(code + ".pct", f"{r.cohort} percentile of observed r for {r.axis} among random sets", r.percentile, n=2000, unit="gene set", method="empirical", status="exploratory", output_path=out / "random_reference.csv", script=script)
    t = pd.read_csv(out / "axes_intervals.csv")
    for family, c in t.groupby("family").sim_c.first().items():
        add(f"S2C.sim_c.{family}", f"Simultaneous critical value, family {family}", c, n=int((t.family == family).sum()), unit="test", method="95th percentile of max studentized deviation", status="exploratory", output_path=out / "axes_intervals.csv", script=script)
    # S2D
    out = OUT_ROOT / "s2d_flag_swap"
    script = SCRIPTS / "s2d_flag_swap.py"
    for _, r in pd.read_csv(out / "sensitivity_results.csv").iterrows():
        add(f"S2D.{slug(r.result)}.{slug(r.set)}", f"{r.result}, {r.set}", r.estimate, r.lo, r.hi, r.n, r.events if pd.notna(r.events) else "", method=f"post hoc sensitivity; read {r.read}", status="exploratory", output_path=out / "sensitivity_results.csv", script=script)
    for _, r in pd.read_csv(out / "flag_driver_mutations.csv").iterrows():
        add(f"S2D.driver.{r.gene}.flagged", f"{r.gene} nonsilent share, flagged TCGA tumors", r.flagged_share, n=r.flagged_profiled, unit="tumor", method="somatic table", status="descriptive", output_path=out / "flag_driver_mutations.csv", script=script)
        add(f"S2D.driver.{r.gene}.unflagged", f"{r.gene} nonsilent share, unflagged TCGA tumors", r.unflagged_share, n=r.unflagged_profiled, unit="tumor", method="somatic table", status="descriptive", output_path=out / "flag_driver_mutations.csv", script=script)
        add(f"S2D.driver.{r.gene}.or", f"{r.gene} odds ratio, flagged versus unflagged", r.odds_ratio, unit="tumor", method="Fisher exact", status="descriptive", output_path=out / "flag_driver_mutations.csv", script=script)
        add(f"S2D.driver.{r.gene}.p", f"{r.gene} Fisher exact p, flagged versus unflagged", r.p, unit="tumor", method="Fisher exact", status="descriptive", output_path=out / "flag_driver_mutations.csv", script=script)
    e = json.loads((out / "swap_and_flag_evidence.json").read_text())
    for key in ("median_dna_vaf", "cohort_median_dna_vaf", "cohort_median_nonsilent_calls", "absolute_purity", "pt_01A_score", "pt_percentile_01A"):
        add(f"S2D.swap.{key}", f"TCGA-CW-5591 evidence: {key}", e[key], n=1, unit="patient", method="descriptive", status="descriptive", output_path=out / "swap_and_flag_evidence.json", script=script)
    for sample in ("tpm_01A", "tpm_11A"):
        for gene, value in e[sample].items():
            add(f"S2D.swap.{sample}.{gene}", f"TCGA-CW-5591 {sample} {gene} TPM", value, n=1, unit="sample", method="descriptive", status="descriptive", output_path=out / "swap_and_flag_evidence.json", script=script)
    if e["vhl_call"]:
        add("S2D.swap.vhl_vaf", "TCGA-CW-5591 VHL stop gained VAF in the 01A WXS", e["vhl_call"][0]["dna_vaf"], n=1, unit="patient", method="somatic table", status="descriptive", output_path=out / "swap_and_flag_evidence.json", script=script)
    # S2E
    out = OUT_ROOT / "s2e_extra"
    script = SCRIPTS / "s2e_extra.py"
    for _, r in pd.read_csv(out / "protein_axes.csv").iterrows():
        add(f"S2E.protein.{slug(r.axis)}.{slug(r.version)}", f"CPTAC protein PT with {r.axis}, {r.version}", r.r, r.lo, r.hi, r.n, unit="tumor", method="2000 patient bootstrap", status="exploratory", output_path=out / "protein_axes.csv", script=script)
    for _, r in pd.read_csv(out / "rna_protein_gene_spearman.csv").iterrows():
        add(f"S2E.rna_protein.{r.gene}", f"CPTAC RNA-protein Spearman, {r.gene}", r.spearman_rna_protein, n=r.n, unit="tumor", method="Spearman", status="descriptive", output_path=out / "rna_protein_gene_spearman.csv", script=script)
    for _, r in pd.read_csv(out / "malignant_cell_pt_fao.csv").iterrows():
        add(f"S2E.cells.{r.patient}.rho", f"Within malignant cells PT with FAO, {r.patient}", r.spearman_pt_fao, r.random_q025, r.random_q975, r.cells, unit="cell within one patient", method="matched random 9-gene sets give the interval", status="exploratory", output_path=out / "malignant_cell_pt_fao.csv", script=script)
        add(f"S2E.cells.{r.patient}.random_median", f"Matched random median, {r.patient}", r.random_median, n=1000, unit="gene set", method="decile-matched random sets", status="exploratory", output_path=out / "malignant_cell_pt_fao.csv", script=script)
        add(f"S2E.cells.{r.patient}.pct", f"Percentile among matched random sets, {r.patient}", r.percentile, n=1000, unit="gene set", method="empirical", status="exploratory", output_path=out / "malignant_cell_pt_fao.csv", script=script)
        add(f"S2E.cells.{r.patient}.excess", f"Excess over the matched random median, {r.patient}", r.excess, n=r.cells, unit="cell within one patient", method="observed minus random median", status="exploratory", output_path=out / "malignant_cell_pt_fao.csv", script=script)
    s = json.loads((out / "malignant_cell_summary.json").read_text())
    for key in ("sign_test_p", "median_excess", "between_patient_spearman_pt_fao", "median_observed", "median_random"):
        add(f"S2E.cells.summary.{key}", f"Within malignant cells: {key}", s[key], n=s["patients"], method="patient is the unit", status="exploratory", output_path=out / "malignant_cell_summary.json", script=script)
    for _, r in pd.read_csv(out / "full_resolution_covariates.csv").iterrows():
        code = f"S2E.res.{slug(r.cohort)}.{slug(r.model)}"
        add(code, f"{r.cohort} PT HR, {r.model}", r.hr_categorical, r.lo, r.hi, r.n, r.events, method="Cox, categorical grade and stage", status="exploratory", output_path=out / "full_resolution_covariates.csv", script=script)
        add(code + ".binary", f"{r.cohort} PT HR, binary covariates, same patients as {r.model}", r.hr_binary_same_patients, r.lo_binary, r.hi_binary, r.n, r.events, method="Cox", status="exploratory", output_path=out / "full_resolution_covariates.csv", script=script)
    for _, r in pd.read_csv(out / "curated_endpoints.csv").iterrows():
        add(f"S2E.cdr.{slug(r.endpoint)}.{slug(r.model)}", f"TCGA PT HR, {r.endpoint}, {r.model}", r.HR, r.lo, r.hi, r.n, r.events, method="Cox", status="exploratory", output_path=out / "curated_endpoints.csv", script=script)
    agree = json.loads((out / "os_agreement_with_cdr.json").read_text())
    for key in ("os_event_agree", "os_time_within_30d", "median_abs_diff"):
        add(f"S2E.cdr.agree.{key}", f"Repository OS against CDR OS: {key}", agree[key], n=agree["both"], method="agreement", status="descriptive", output_path=out / "os_agreement_with_cdr.json", script=script)
    for _, r in pd.read_csv(OUT_ROOT / "s2_triage" / "grandqc_verification.csv").iterrows():
        add(f"S2.grandqc.{slug(r.metric)}", f"GrandQC 76-case recomputation, {r.metric}", r.recomputed, n=r.n, method="Spearman from saved OOF predictions", status="descriptive", output_path=OUT_ROOT / "s2_triage" / "grandqc_verification.csv", script=SCRIPTS / "s2_triage.py")
    add("S2.stage1.nnls_gate", "NNLS held-out-donor benign PT Spearman, quoted in the triage", json.loads((OUT_ROOT / "d02e_nnls" / "nnls_gates.json").read_text())["benign_pt_spearman"], method="stage 1", status="invalid", output_path=OUT_ROOT / "d02e_nnls" / "nnls_gates.json", script=SCRIPTS / "d02e_nnls.py")
    # S2F, when complete.
    out = OUT_ROOT / "s2f_slide_texture"
    script = SCRIPTS / "s2f_analysis.py"
    if (out / "s2f_summary.json").exists():
        f = json.loads((out / "s2f_summary.json").read_text())
        for key, value in f.items():
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                add(f"S2F.summary.{key}", f"Slide texture summary: {key}", value, n=f["slides_classified"], unit="slide", method="CTM at embedded tiles, 16 slides, descriptive", status="descriptive", output_path=out / "s2f_summary.json", script=script)
        for _, r in pd.read_csv(out / "texture_correlations.csv").iterrows():
            add(f"S2F.corr.{slug(r.pair)}", f"Spearman, {r.pair}", r.rho, r.lo, r.hi, r.n, method="site-cluster bootstrap, 16 slides, descriptive", status="descriptive", output_path=out / "texture_correlations.csv", script=script)
        for _, r in (pd.read_csv(out / "partial_spearman.csv") if (out / "partial_spearman.csv").exists() else pd.DataFrame()).iterrows():
            add(f"S2F.partial.{r.predictor}", f"Partial Spearman, {r.predictor} image PT with RNA PT, given normal and cancer share", r.partial_rho, r.lo, r.hi, r.n, method="site-cluster bootstrap", status="exploratory", output_path=out / "partial_spearman.csv", script=script)
            add(f"S2F.partial.{r.predictor}.crude", f"Crude Spearman, {r.predictor} image PT with RNA PT, same slides", r.crude_rho, n=r.n, method="Spearman", status="exploratory", output_path=out / "partial_spearman.csv", script=script)
        for _, r in (pd.read_csv(out / "tile_subset_ridge.csv") if (out / "tile_subset_ridge.csv").exists() else pd.DataFrame()).iterrows():
            code = f"S2F.subset.{slug(r.condition)}"
            add(code, f"Ridge Spearman, {r.condition}", r.rho, r.lo, r.hi, r.n, method="exact ridge, original site folds restricted", status="exploratory", output_path=out / "tile_subset_ridge.csv", script=script)
            add(code + ".reference", f"Ridge Spearman, all tiles, same patients as {r.condition}", r.rho_all_tiles, r.lo_all, r.hi_all, r.n, method="exact ridge, original site folds restricted", status="exploratory", output_path=out / "tile_subset_ridge.csv", script=script)
            add(code + ".difference", f"Paired difference, {r.condition}", r.difference, r.diff_lo, r.diff_hi, r.n, method="site-cluster bootstrap", status="exploratory", output_path=out / "tile_subset_ridge.csv", script=script)
        for _, r in (pd.read_csv(out / "cox_with_normal_share.csv") if (out / "cox_with_normal_share.csv").exists() else pd.DataFrame()).iterrows():
            add(f"S2F.cox.{r.term}.base", f"HR, {r.term}, M3 covariates", r.hr_base, r.base_lo, r.base_hi, r.n, r.events, method="Cox", status="exploratory", output_path=out / "cox_with_normal_share.csv", script=script)
            add(f"S2F.cox.{r.term}.adj", f"HR, {r.term}, M3 covariates plus normal share", r.hr_adj, r.adj_lo, r.adj_hi, r.n, r.events, method="Cox", status="exploratory", output_path=out / "cox_with_normal_share.csv", script=script)
            add(f"S2F.cox.{r.term}.attenuation", f"Log-HR attenuation, {r.term}, by normal share", r.attenuation, n=r.n, events=r.events, method="same patients", status="exploratory", output_path=out / "cox_with_normal_share.csv", script=script)
            add(f"S2F.cox.{r.term}.share", f"HR per SD of normal share in the {r.term} model", r.hr_normal_share, r.share_lo, r.share_hi, r.n, r.events, method="Cox", status="exploratory", output_path=out / "cox_with_normal_share.csv", script=script)


def stage3():
    """Stage 3 (Section IV.C): hypoxia. Status follows SPEC_2026-11-05_S3.md: limbs and gate confirmed as run under the dated rule; Part E, flag labels and amendments exploratory."""
    root = OUT_ROOT / "hypoxia"

    def table(relative, prefix, ids, columns, status, method, script, unit="tumor", n_col="n", events_col=None, intervals=None, query=None):
        path = root / relative
        frame = pd.read_csv(path)
        if query is not None:
            frame = frame.query(query)
        intervals = intervals or {}
        for _, row in frame.iterrows():
            code = ".".join(slug(row[i]) for i in ids)
            for column in columns:
                if column not in frame.columns or pd.isna(row[column]):
                    continue
                value = row[column]
                if isinstance(value, (bool, np.bool_)):
                    continue
                lo, hi = intervals.get(column, (None, None))
                add(f"S3.{prefix}.{code}.{column}", f"{prefix}: {column} for {' '.join(str(row[i]) for i in ids)}", value, row[lo] if lo and pd.notna(row[lo]) else "", row[hi] if hi and pd.notna(row[hi]) else "", row[n_col] if n_col in frame.columns and pd.notna(row[n_col]) else "", row[events_col] if events_col and pd.notna(row[events_col]) else "", unit=unit, method=method, status=status, output_path=path, script=SCRIPTS / script)

    def flat(relative, prefix, status, method, script, unit="tumor"):
        path = root / relative
        def walk(key, value):
            if isinstance(value, dict):
                for k, v in value.items():
                    walk(f"{key}.{slug(k)}", v)
            elif isinstance(value, (int, float)) and not isinstance(value, bool):
                add(f"S3.{prefix}.{key}", f"{prefix}: {key}", float(value), unit=unit, method=method, status=status, output_path=path, script=SCRIPTS / script)
        walk("v", json.loads(path.read_text()))

    A = "s3a_axes.py"
    table("a_axes/gate_scores.csv", "gate", ["cohort", "score", "set"], ["r_pt", "A1_r2_on_pt", "A2_decile_sd_ratio", "ventile_sd_ratio", "A3_residual_reliability", "A4_percentile_in_RP", "RP_median_reliability", "RP_q975_reliability", "A5_r2_residual_on_composition", "vif", "genes_used", "genes_measured"], "confirmed", "spec Part A", A)
    table("a_axes/calibration_pt_with_scores.csv", "calibration", ["cohort", "score"], ["r", "percentile_RE", "RE_median", "RE_q025", "RE_q975", "percentile_RES", "RES_median", "partial_r_given_G", "percentile_partial_G", "partial_RE_median", "partial_RE_q025", "partial_RE_q975", "coherence", "coherence_RE_median", "r_score_G", "genes_used"], "confirmed", "spec Part B, patient bootstrap 2000, random sets matched on size and expression", A, intervals={"r": ("lo", "hi")})
    table("a_axes/pairwise_scores.csv", "pairwise", ["cohort", "a", "b"], ["shared", "r", "r_residual_pt", "r_shared_removed", "r_residual_pt_shared_removed"], "descriptive", "Pearson", A)
    table("a_axes/variance_explained.csv", "variance", ["cohort", "score", "term"], ["sequential", "unique"], "descriptive", "OLS R squared", A)
    table("a_axes/published_score_crosscheck.csv", "published", ["published"], ["spearman"], "descriptive", "Spearman", A)
    table("a_axes/hallmark_shared_genes.csv", "hallmark_shared", ["cohort"], ["r_pt_with_shared_genes", "r_pt_without_shared_genes"], "descriptive", "Pearson", A)
    flat("a_axes/gate_decision.json", "gate_summary", "descriptive", "spec Part A", A)
    table("a_axes/d15_hif_rows_for_reference.csv", "d15_reference", ["axis"], ["r_unadj", "r_adj_amplitude_leave_out", "r_adj_amplitude"], "confirmed", "stage 1 D15 output", "module_axes.py")
    B = "s3b_immune.py"
    table("c_immune/immune_partial.csv", "immune", ["cohort", "score", "outcome"], ["partial_r", "beta", "delta_r2", "r2_base", "p", "q", "RP_median", "RP_q025", "RP_q975", "percentile_RP", "excess_lo", "excess_hi", "genes_used"], "confirmed", "spec Part C", B, intervals={"partial_r": ("lo", "hi")})
    table("c_immune/immune_sensitivity.csv", "immune_sens", ["cohort", "score", "outcome", "sensitivity"], ["partial_r", "interaction_p"], "exploratory", "spec Part C sensitivities", B)
    table("c_immune/immune_coherent_reference.csv", "immune_rpc", ["cohort", "score", "outcome"], ["target_coherence", "RPC_median", "RPC_q025", "RPC_q975", "percentile_RPC"], "confirmed", "spec Part C, random sets matched also on coherence", B)
    D = "s3c_morphology.py"
    table("d_morphology/morphology_scores.csv", "morph", ["score"], ["r_with_pt", "direct_recovery_rho", "T1", "T2", "perm_mean_T1", "perm_mean_T2", "perm_q975_T1", "perm_q975_T2", "perm_p_T1", "perm_p_T2", "q_T1", "q_T2", "RP_median_T1", "RP_q975_T1", "percentile_RP_T1", "RP_median_T2", "RP_q975_T2", "percentile_RP_T2", "excess_T2", "T2_flagged_excluded", "T3"], "confirmed", "spec Part D, whole-site folds, ridge, fold-safe residuals", D, intervals={"T1": ("T1_lo", "T1_hi"), "T2": ("T2_lo", "T2_hi"), "excess_T2": ("excess_T2_lo", "excess_T2_hi"), "T3": ("T3_lo", "T3_hi")})
    table("d_morphology/morphology_coherent_reference.csv", "morph_rpc", ["score"], ["target_coherence", "RPC_median_T1", "RPC_q975_T1", "percentile_RPC_T1", "RPC_median_T2", "RPC_q975_T2", "percentile_RPC_T2"], "confirmed", "spec Part D", D)
    flat("d_morphology/morphology_decision.json", "morph_decision", "confirmed", "spec Part D", D)
    E = "s3d_pseudohypoxia.py"
    table("e_pseudohypoxia/genetic_terms.csv", "genetic", ["cohort", "set", "score", "term"], ["beta_sd", "q", "p", "vif", "delta_r2_all_terms", "carriers"], "exploratory", "spec Part E", E, intervals={"beta_sd": ("lo", "hi")})
    table("e_pseudohypoxia/mrna_copy_number.csv", "mrna_cn", ["cohort", "mrna", "copy_number"], ["spearman", "loss_share"], "exploratory", "Spearman", E)
    table("e_pseudohypoxia/necrosis_conditional.csv", "necrosis", ["cohort", "measure", "score"], ["partial_r", "q", "RP_median", "RP_q025", "RP_q975", "percentile_RP"], "exploratory", "spec Part E, conditional only; disclosed probe", E, intervals={"partial_r": ("lo", "hi")})
    table("e_pseudohypoxia/spp1_proxy.csv", "spp1", ["cohort", "score", "model"], ["partial_r", "RP_median", "RP_q025", "RP_q975", "percentile_RP"], "exploratory", "spec Part E", E)
    table("e_pseudohypoxia/isoform_description.csv", "isoform", ["cohort", "measure"], ["r_pt", "r_hallmark", "mean_difference_hif1a_loss", "p_hif1a_loss"], "descriptive", "Pearson; lists are small and from retrieved text", E)
    table("e_pseudohypoxia/emtab_cc_given_pt.csv", "ccb", ["score"], ["or_per_sd_given_pt", "p", "q"], "exploratory", "logistic regression given PT", E, intervals={"or_per_sd_given_pt": ("lo", "hi")})
    table("e_pseudohypoxia/rna_protein_genes.csv", "rna_protein_gene", ["gene"], ["spearman", "q", "patients_detected"], "descriptive", "Spearman, CPTAC", E)
    table("e_pseudohypoxia/protein_scores.csv", "protein", ["score"], ["r_rna_protein", "r_pt_protein", "random_median", "random_q025", "random_q975", "percentile_random", "partial_immune_given_pt", "proteins_measured"], "confirmed", "spec Part F, patient bootstrap 2000", E, intervals={"r_rna_protein": ("lo", "hi"), "r_pt_protein": ("lo_pt", "hi_pt"), "partial_immune_given_pt": ("partial_lo", "partial_hi")})
    flat("e_pseudohypoxia/pseudohypoxia_summary.json", "e_summary", "descriptive", "counts", E)
    F = "s3f_flag_labels.py"
    table("f_flag_labels/immune_partial_noflag.csv", "flag_immune", ["cohort", "score", "outcome"], ["partial_r", "q", "RP_median", "RP_q025", "RP_q975", "percentile_RP", "excess_lo", "excess_hi"], "exploratory", "flag defined post hoc in stage 1", F, intervals={"partial_r": ("lo", "hi")})
    table("f_flag_labels/morphology_noflag.csv", "flag_morph", ["score"], ["T1", "T2", "perm_p_T2", "RP_median_T2", "RP_q975_T2", "percentile_RP_T1", "percentile_RP_T2", "excess_T2", "q_T2"], "exploratory", "flag defined post hoc in stage 1", F, intervals={"excess_T2": ("excess_T2_lo", "excess_T2_hi")})
    flat("f_flag_labels/flag_decision.json", "flag_decision", "exploratory", "flag defined post hoc in stage 1", F)
    G = "s3e_survival.py"
    columns = ["score_m2_hr", "pt_m1_hr", "pt_m2_hr", "interaction_m3_hr", "dc_M1_M0", "dc_M2_M1", "dc_M3_M2", "q_score", "q_interaction", "RP_median_hr", "RP_q025_hr", "RP_q975_hr", "percentile_RP", "p_nonlinear_score", "p_nonlinear_pt", "ph_p_score", "ph_p_pt", "score_m2_flag_hr", "score_m2_stage4_hr", "firth_hr", "deaths_per_parameter_m2"]
    table("g_survival/survival_scores.csv", "survival", ["cohort", "score"], columns, "confirmed", "spec Part G, stage stratified Cox, paired out-of-bag delta C", G, events_col="events", intervals={"score_m2_hr": ("score_m2_lo", "score_m2_hi"), "pt_m1_hr": ("pt_m1_lo", "pt_m1_hi"), "pt_m2_hr": ("pt_m2_lo", "pt_m2_hi"), "interaction_m3_hr": ("interaction_m3_lo", "interaction_m3_hi"), "dc_M1_M0": ("dc_M1_M0_lo", "dc_M1_M0_hi"), "dc_M2_M1": ("dc_M2_M1_lo", "dc_M2_M1_hi"), "dc_M3_M2": ("dc_M3_M2_lo", "dc_M3_M2_hi"), "score_m2_flag_hr": ("score_m2_flag_lo", "score_m2_flag_hi"), "score_m2_stage4_hr": ("score_m2_stage4_lo", "score_m2_stage4_hi"), "firth_hr": ("firth_lo", "firth_hi")})
    H = "s3h_tile_clusters.py"
    table("h_tile_clusters/tile_cluster_scores.csv", "tile", ["score"], ["T1", "T2", "RP_median_T1", "RP_q975_T1", "percentile_RP_T1", "RP_median_T2", "RP_q975_T2", "percentile_RP_T2"], "descriptive", "fold-safe K-means shares, repeat 0, in no label", H)
    table("h_tile_clusters/pt_recovery_by_fold.csv", "tile_fold", ["fold"], ["rho_cluster_shares", "rho_mean_embedding", "alpha_cluster", "alpha_mean_embedding"], "descriptive", "within-fold Spearman", H, n_col="n_test")
    flat("h_tile_clusters/tile_cluster_summary.json", "tile_summary", "descriptive", "fold-safe K-means shares", H)
    P = "s3p_post_hoc.py"
    table("p_post_hoc/p1_global_factor_correlates.csv", "p1", ["cohort", "measure"], ["spearman_with_G"], "exploratory", "post hoc, amendment 1", P)
    flat("p_post_hoc/p1_global_factor.json", "p1_summary", "exploratory", "post hoc, amendment 1", P)
    table("p_post_hoc/p2_hallmark_immune.csv", "p2_immune", ["cohort", "hallmark_set"], ["partial_r_myeloid", "rank_abs"], "exploratory", "post hoc, amendment 1", P)
    table("p_post_hoc/p2_hallmark_images.csv", "p2_image", ["hallmark_set"], ["T1", "T2", "r_pt", "rank_T2"], "exploratory", "post hoc, amendment 1", P)
    flat("p_post_hoc/p2_read.json", "p2_read", "exploratory", "post hoc, amendment 1", P)
    table("p_post_hoc/p3_p4_splits.csv", "p3_p4", ["split", "part"], ["TCGA_partial_r", "TCGA_RP_median", "TCGA_RP_q975", "TCGA_percentile_RP", "CPTAC_partial_r", "CPTAC_RP_median", "CPTAC_RP_q975", "CPTAC_percentile_RP", "T1", "T2", "RP_median_T2", "RP_q975_T2", "percentile_RP_T2"], "exploratory", "post hoc, amendment 1", P)
    table("p_post_hoc/p5_image_composition_G.csv", "p5_image", ["score"], ["T3", "T3_RP_median", "T3_RP_q975", "T3_percentile_RP", "T2_given_G", "T2_given_G_RP_median", "T2_given_G_RP_q975", "T2_given_G_percentile_RP"], "exploratory", "post hoc, amendment 1", P)
    table("p_post_hoc/p5_immune_G.csv", "p5_immune", ["cohort"], ["partial_r_given_G", "RP_median", "RP_q025", "RP_q975", "percentile_RP"], "exploratory", "post hoc, amendment 1", P)
    table("p_post_hoc/p6_single_genes.csv", "p6", ["cohort", "gene"], ["r_with_pt", "random_median", "random_q025", "random_q975", "percentile"], "exploratory", "post hoc, amendment 1", P)
    table("p_post_hoc/p7_published_scores.csv", "p7", ["published"], ["spearman_raw", "spearman_given_G"], "exploratory", "post hoc, amendment 1", P)
    table("p_post_hoc/p8_protein_detection.csv", "p8", ["gene"], ["patients_detected"], "descriptive", "count", P)
    Q = "s3q_post_hoc2.py"
    table("p_post_hoc/p9_pt_hr_given_G.csv", "p9_hr", ["cohort", "model"], ["HR"], "exploratory", "post hoc, amendment 2", Q, events_col="events", intervals={"HR": ("lo", "hi")})
    table("p_post_hoc/p9_pt_axes_given_G.csv", "p9_axes", ["cohort", "axis", "statistic"], ["r"], "exploratory", "post hoc, amendment 2", Q, intervals={"r": ("lo", "hi")})
    table("p_post_hoc/p10_flag_excluded_given_G.csv", "p10", ["score"], ["T2_given_G", "T2_given_G_RP_median", "T2_given_G_RP_q975", "T2_given_G_percentile_RP", "T3", "T3_RP_median", "T3_RP_q975", "T3_percentile_RP"], "exploratory", "post hoc, amendment 2", Q)
    flat("crosscheck.json", "crosscheck", "descriptive", "independent recomputation", "s3_crosscheck.py")
    for code, value, label in (("A1", 0.70, "gate: R squared on PT, upper limit"), ("A2", 0.50, "gate: decile SD ratio, lower limit"), ("A3", 0.70, "gate: reliability, lower limit"), ("A4", 97.5, "gate and morphology: percentile limit"), ("minimal_r", 0.20, "immune: minimal partial r"), ("minimal_excess", 0.10, "morphology: excess limit"), ("validity", 0.05, "morphology: shuffled-label mean limit; q limit"), ("tol_pt", 0.03, "random sets: tolerance on r with PT"), ("tol_coh", 0.02, "random sets: tolerance on coherence"), ("p_spline", 0.01, "survival: spline entry P")):
        add(f"S3.spec.{code}", f"Specified threshold: {label}", value, unit="threshold", method="SPEC_2026-11-05_S3.md", status="descriptive", output_path=root / "SPEC_2026-11-05_S3.md", script=SCRIPTS / "s3_common.py")
    plan = root / "power_plan.csv"
    if plan.exists():
        table("power_plan.csv", "plan", ["purpose", "effect"], ["required_n", "effect_value", "power"], "descriptive", "Fisher z calculation, no data", "s3_power_plan.py", n_col="none")


def stage4():
    """Stage 4: adjudication of the independent check. New values are post hoc and exploratory unless deterministic. Values they replace stay in the registry with status superseded."""
    out = OUT_ROOT / "s4_adjudication"
    if not (out / "meta_recomputed.csv").exists():
        return
    A, B, Dd, E, G = (SCRIPTS / name for name in ("s4a_meta_recompute.py", "s4b_replay_immune.py", "s4d_sensitivities.py", "s4e_verdict_qualified.py", "s4c_gate_calibration.py"))
    superseded = set()
    note = "; superseded by S4 (Hartung-Knapp floored at 1, or Q-based I squared)"
    meta = pd.read_csv(out / "meta_recomputed.csv")
    for _, r in meta.iterrows():
        code = f"S4.meta.{slug(r.analysis)}.{r.method}"
        add(code + ".hk_trunc", f"{r.analysis}, {r.method}, Hartung-Knapp floored at 1", r.estimate, r.lo_hk_trunc, r.hi_hk_trunc, n=r.k, unit="site", method="random effects, modified Hartung-Knapp, post hoc correction", status="exploratory", output_path=out / "meta_recomputed.csv", script=A)
        add(code + ".I2_q", f"{r.analysis}, {r.method}, Q-based I squared, label {r.I2_q_label}", r.I2_q, n=r.k, unit="site", method="max(0, (Q - df) / Q), Higgins 2003", status="exploratory", output_path=out / "meta_recomputed.csv", script=A)
        add(code + ".hk_multiplier", f"{r.analysis}, {r.method}, Hartung-Knapp multiplier q", r.hk_multiplier, n=r.k, unit="site", method="weighted residual sum over k-1", status="descriptive", output_path=out / "meta_recomputed.csv", script=A)
        old = f"S2B.meta.{slug(r.analysis)}.{r.method}"
        superseded.add(old + ".I2")
        if r.hk_multiplier < 1:
            superseded.add(old + ".hk")
    loo = pd.read_csv(out / "loo_recomputed.csv")
    for _, r in loo.iterrows():
        code = f"S4.loo.{slug(r.analysis)}.{r.left_out}"
        add(code + ".hk_trunc", f"Post hoc, {r.analysis}, without {r.left_out}, Hartung-Knapp floored at 1", r.estimate, r.lo_hk_trunc, r.hi_hk_trunc, n=r.k, unit="site", method="REML, modified Hartung-Knapp, post hoc", status="exploratory", output_path=out / "loo_recomputed.csv", script=A)
        add(code + ".I2_q", f"Post hoc Q-based I squared, {r.analysis}, without {r.left_out}", r.I2_q, n=r.k, unit="site", method="Higgins 2003, post hoc", status="exploratory", output_path=out / "loo_recomputed.csv", script=A)
        old = f"S2B.posthoc.{slug(r.analysis)}.{r.left_out}"
        superseded.add(old + ".I2")
        if r.hk_multiplier < 1:
            superseded.add(old)
    pooled = pd.read_csv(out / "pooled_recomputed.csv")
    for _, r in pooled.iterrows():
        code = f"S4.pooled.{slug(r.score)}.{r.method}"
        add(code + ".hk_trunc", f"Pooled HR, {r.score}, {r.method}, Hartung-Knapp floored at 1", r.HR, r.lo_hk_trunc, r.hi_hk_trunc, n=r.k, unit="cohort", method="inverse variance, modified Hartung-Knapp, exploratory", status="exploratory", output_path=out / "pooled_recomputed.csv", script=A)
        add(code + ".I2_q", f"Q-based I squared, {r.score}, {r.method}", r.I2_q, n=r.k, unit="cohort", method="Higgins 2003", status="exploratory", output_path=out / "pooled_recomputed.csv", script=A)
        add(code + ".hk_multiplier", f"Hartung-Knapp multiplier q, {r.score}, {r.method}", r.hk_multiplier, n=r.k, unit="cohort", method="weighted residual sum over k-1", status="descriptive", output_path=out / "pooled_recomputed.csv", script=A)
        old = f"S2A.pooled.{slug(r.score)}.{r.method}"
        superseded.add(old + ".I2")
        if r.hk_multiplier < 1:
            superseded.add(old + ".hk")
    # D10: percentiles from sets matched on size only, where stage 3 has an expression-matched counterpart.
    reference = pd.read_csv(OUT_ROOT / "s2c_module_axes" / "random_reference.csv")
    calibrated = set(pd.read_csv(OUT_ROOT / "hypoxia" / "a_axes" / "calibration_pt_with_scores.csv").score)
    for _, r in reference.iterrows():
        if r.axis in calibrated:
            superseded.update({f"S2C.random.{r.cohort}.{r.axis}", f"S2C.random.{r.cohort}.{r.axis}.pct"})
    for claim in CLAIMS:
        if claim["claim_id"] in superseded:
            claim["status"] = "superseded"
            claim["method"] = f"{claim['method']}{note}" if not claim["claim_id"].startswith("S2C.") else f"{claim['method']}; superseded by the expression-matched R-E percentile of stage 3"
    # D9 replay.
    r = json.loads((out / "c_immune_replay_summary.json").read_text())
    add("S4.replay.columns_compared", "Part C replay: numeric and label columns compared", r["columns_compared"], unit="column", method="replay of s3b_immune.py, same seeds", status="confirmed", output_path=out / "c_immune_replay_summary.json", script=B)
    add("S4.replay.columns_within", "Part C replay: columns within tolerance", r["columns_within_tolerance"], unit="column", method="replay of s3b_immune.py, same seeds", status="confirmed", output_path=out / "c_immune_replay_summary.json", script=B)
    add("S4.replay.largest_abs_diff", "Part C replay: largest absolute difference", r["largest_abs_diff"], unit="value", method="replay of s3b_immune.py, same seeds", status="confirmed", output_path=out / "c_immune_replay_summary.json", script=B)
    # P11.
    p = out / "p11_gate_calibration"
    s = json.loads((p / "p11_summary.json").read_text())
    for key in ("curated_pass_both", "curated_pass_TCGA", "curated_pass_CPTAC", "curated_limit", "n_sets"):
        add(f"S4.p11.{key}", f"Gate over Hallmark sets: {key}", s[key], unit="gene set", method="s3a_axes.gate_row, post hoc", status="exploratory", output_path=p / "p11_summary.json", script=G)
    for cohort, share in s["random_share_passing"].items():
        add(f"S4.p11.random_share.{cohort}", f"Share of 200 R-P Hallmark sets meeting A1, A2, A3 and A5, {cohort}", share, n=200, unit="gene set", method="post hoc", status="exploratory", output_path=p / "p11_summary.json", script=G)
        for key, value in s["random_medians"][cohort].items():
            add(f"S4.p11.random_median.{cohort}.{key}", f"Median {key} in 200 R-P Hallmark sets, {cohort}", value, n=200, unit="gene set", method="post hoc", status="exploratory", output_path=p / "p11_summary.json", script=G)
    add("S4.p11.random_limit", "Reading limit fixed in advance: share of random sets passing", s["random_limit"], unit="threshold", method="SPEC_2026-11-05_S4.md", status="descriptive", output_path=out / "SPEC_2026-11-05_S4.md", script=G)
    curated = pd.read_csv(p / "curated_gate_rows.csv")
    for _, r in curated.iterrows():
        for column in ("A1_r2_on_pt", "A2_decile_sd_ratio", "A3_residual_reliability", "A4_percentile_in_RP", "A5_r2_residual_on_composition"):
            if pd.notna(r[column]):
                add(f"S4.p11.curated.{r.cohort}.{slug(r.score)}.{column}", f"Gate over Hallmark sets: {column}, {r.score}, {r.cohort}", r[column], n=r.n, unit="tumor", method="s3a_axes.gate_row, post hoc", status="exploratory", output_path=p / "curated_gate_rows.csv", script=G)
    # P13 and P14.
    for _, r in pd.read_csv(out / "p13_buffa_without_aldoa.csv").iterrows():
        code = f"S4.p13.{slug(r.cohort)}.{slug(r.statistic)}"
        add(code + ".r_50_51", f"Pearson of the 50-gene and 51-gene Buffa scores, {r.cohort}, read with {r.statistic}", r.r_50_51, unit="tumor", method="post hoc", status="exploratory", output_path=out / "p13_buffa_without_aldoa.csv", script=Dd)
        add(code + ".value_51", f"{r.statistic}, 51-gene Buffa, {r.cohort}", r.value_51, unit="tumor", method="post hoc", status="exploratory", output_path=out / "p13_buffa_without_aldoa.csv", script=Dd)
        add(code + ".value_50", f"{r.statistic}, 50-gene Buffa, {r.cohort}", r.value_50, unit="tumor", method="post hoc", status="exploratory", output_path=out / "p13_buffa_without_aldoa.csv", script=Dd)
        add(code + ".abs_change", f"Absolute change, {r.statistic}, {r.cohort}", r.abs_change, unit="tumor", method="post hoc; reading limit 0.01", status="exploratory", output_path=out / "p13_buffa_without_aldoa.csv", script=Dd)
    for _, r in pd.read_csv(out / "p14_interaction_spline_pt.csv").iterrows():
        code = f"S4.p14.{r.score}"
        add(code + ".hr", f"PT by {r.score} interaction HR with a spline for PT, TCGA", r.hr_spline_pt, r.lo_spline_pt, r.hi_spline_pt, r.n, r.events, method="stage-stratified Cox, post hoc", status="exploratory", output_path=out / "p14_interaction_spline_pt.csv", script=Dd)
        add(code + ".p", f"P, PT by {r.score} interaction with a spline for PT, TCGA", r.p_spline_pt, n=r.n, events=r.events, method="Wald, post hoc", status="exploratory", output_path=out / "p14_interaction_spline_pt.csv", script=Dd)
        add(code + ".q", f"q across the seven interaction terms with a spline for PT, {r.score}", r.q_spline_pt, n=r.n, events=r.events, method="BH, post hoc family of 7", status="exploratory", output_path=out / "p14_interaction_spline_pt.csv", script=Dd)
    # Manifest counts, when built.
    inventory = OUT_ROOT / "s4_manifest" / "manifest_numbers.csv"
    if inventory.exists():
        for _, r in pd.read_csv(inventory).iterrows():
            add(f"S4.manifest.{r.key}", r.description, r.value, unit=r.unit, method="counted from the working tree", status="descriptive", output_path=inventory, script=SCRIPTS / "s4f_manifest.py")


def main():
    if REGISTRY.exists():
        REGISTRY.unlink()
    d01_keep = []
    # Re-run per-script claims that were written directly.
    for fn in (d01, d02, d04, d07, d09_d11, others, stage2, stage3, stage4):
        fn()
    upsert_claims(CLAIMS)
    # The D01 and D02c scripts wrote their own headline claims during their runs; add them again here.
    t = pd.read_csv(OUT_ROOT / "d01_scrna_reference" / "d01_estimator_comparison.csv")
    out = OUT_ROOT / "d01_scrna_reference"
    script = SCRIPTS / "d01_leave_self_out.py"
    rows = []
    for i, row in t.iterrows():
        status = "invalid" if i == 0 else "descriptive"
        rows.append(dict(claim_id=f"D01.v{i}.rewired_genes", description=f"Rewired genes, {row.estimator}", value=float(row.rewired_q10), n=10, unit_of_analysis="patient/donor", method="exact one-sided MWU, BH q<=0.10 over 800 genes", status=status, output_path=out / "d01_estimator_comparison.csv", script=script))
        rows.append(dict(claim_id=f"D01.v{i}.rewired_after_unit_shift", description=f"Rewired after unit shift removed, {row.estimator}", value=float(row.rewired_q10_after_unit_shift_removed), n=10, unit_of_analysis="patient/donor", method="exact MWU on unit-normalized R", status="descriptive", output_path=out / "d01_estimator_comparison.csv", script=script))
        rows.append(dict(claim_id=f"D01.v{i}.mean_rewiring_malignant", description=f"Mean rewiring, malignant, {row.estimator}", value=float(row.mean_rewiring_malignant), n=7, unit_of_analysis="patient", method="sum |delta Fisher z| over skeleton", status=status, output_path=out / "d01_estimator_comparison.csv", script=script))
        rows.append(dict(claim_id=f"D01.v{i}.mean_rewiring_normal", description=f"Mean rewiring, normal, {row.estimator}", value=float(row.mean_rewiring_normal), n=3, unit_of_analysis="donor", method="sum |delta Fisher z| over skeleton", status=status, output_path=out / "d01_estimator_comparison.csv", script=script))
    split = pd.read_csv(out / "d01_panel_split.csv")
    for _, row in split.iterrows():
        code = slug(row.design)
        rows.append(dict(claim_id=f"D01.split.{code}.original", description=f"Panel-split rewired fraction, {row.design}, original reference", value=float(row.original_fraction), n=10, unit_of_analysis="patient/donor", method="scrna_panel_split.py", status="invalid", output_path=out / "d01_panel_split.csv", script=script))
        rows.append(dict(claim_id=f"D01.split.{code}.lso", description=f"Panel-split rewired fraction, {row.design}, own donor excluded", value=float(row.leave_self_out_fraction), n=10, unit_of_analysis="patient/donor", method="own donor excluded", status="descriptive", output_path=out / "d01_panel_split.csv", script=script))
    c = OUT_ROOT / "d02c_scrna_pt"
    summary = pd.read_csv(c / "d02c_summary.csv", header=None, index_col=0)[1]
    rows.append(dict(claim_id="D02c.genes_passing_ambient_rule", description="PT genes of 10 with malignant mean at least 3-fold over the same-sample T and macrophage proxy in at least 5 of 7 patients", value=float(summary["genes_passing_ambient_rule"]), n=7, unit_of_analysis="patient", method="pseudobulk CP10K", status="exploratory", output_path=c / "pt_gene_summary.csv", script=SCRIPTS / "d02c_scrna_pt.py"))
    rows.append(dict(claim_id="D02c.share_cell_variance_between_patients", description="Share of malignant-cell PT score variance between patients", value=float(summary["share_cell_variance_between_patients"]), n=9139, unit_of_analysis="cell, grouped by 7 patients", method="sum of squares", status="descriptive", output_path=c / "d02c_summary.csv", script=SCRIPTS / "d02c_scrna_pt.py"))
    upsert_claims(rows)
    table = pd.read_csv(REGISTRY)
    print(len(table), table.status.value_counts().to_dict())
    missing = [p for p in table.output_path.dropna().unique() if not (REPO / p).exists()]
    print("missing outputs:", missing)


if __name__ == "__main__":
    main()
