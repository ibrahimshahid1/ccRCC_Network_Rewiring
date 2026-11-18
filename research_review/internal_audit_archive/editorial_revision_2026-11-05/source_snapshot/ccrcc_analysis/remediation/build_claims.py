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


def main():
    if REGISTRY.exists():
        REGISTRY.unlink()
    d01_keep = []
    # Re-run per-script claims that were written directly.
    for fn in (d01, d02, d04, d07, d09_d11, others):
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
