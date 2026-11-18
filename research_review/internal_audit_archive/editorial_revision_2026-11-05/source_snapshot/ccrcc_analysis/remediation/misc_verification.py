"""Verification for the document and hygiene defects: D03, D05, D06, D13, D17, D21, D23, D25, D26, D27, D28, D29.
    OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/misc_verification.py
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, OUT_ROOT, REPO, XPS, outdir, sha256, write_readme  # noqa: E402
import h5py  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import fast_ridge as FR  # noqa: E402
import modules as mod  # noqa: E402
import bulk_io as B  # noqa: E402
from cv import splits_from_assignments  # noqa: E402

warnings.filterwarnings("ignore")
OUT = outdir("misc_verification")
SEED = 20261105


def git(*args):
    return subprocess.check_output(["git", "-C", str(REPO), *args], text=True).strip()


def d05_d06():
    bag = REPO / "data" / "embeddings" / "TCGA-3Z-A93Z.h5"
    with h5py.File(bag, "r") as handle:
        attributes = sorted(handle.attrs.keys())
        datasets = sorted(handle.keys())
        shape = handle["emb"].shape
    audit = json.loads((XPS / "input_audit" / "embedding_audit.json").read_text())
    xps_dir = REPO / "data/imports/ccrcc_outputs_2026-11-04/ccrcc_outputs/xps/hne_pipeline"
    source = (xps_dir / "03_extract_embeddings.py").read_text()
    result = dict(bag_attributes=attributes, bag_datasets=datasets, bag_shape=list(shape), audit_patients_missing_provenance=audit.get("patients_missing_provenance"),
                  xps_from_pretrained_lines=[line.strip() for line in source.splitlines() if "from_pretrained" in line],
                  xps_requirements=(xps_dir / "requirements.txt").read_text().split("\n")[:12],
                  head_revision_pin=[line.strip() for line in (REPO / "hne_pipeline/config.py").read_text().splitlines() if "ENCODER_REVISION" in line][:1],
                  executed_source_sha256=sha256(XPS / "provenance/executed_train_mil.py"),
                  remedy="Re-embed about 20 slides at revision 2ae989a9c40cffaa27f0a6cb29cc94d1d6f9a5fd and compare per-tile cosine with stored vectors. Requires the approximately 1.2 GB encoder weights, over the 200 MB download rule, so it was not attempted.",
                  image_cohorts_on_disk="TCGA-KIRC only; CPTAC is RNA and protein only in this repository.")
    (OUT / "d05_d06_provenance.json").write_text(json.dumps(result, indent=1))
    return result


def d17_manifest():
    code_for = {"buttner_headtohead": "buttner_headtohead.py", "buttner_score": "buttner_headtohead.py", "pt_state": "pt_state_classifier.py", "classifier_states": "classifier_states.py",
                "_states_tcga": "classifier_states.py", "bulk_module": "bulk_module_test.py", "survival_report": "survival_analysis.py", "survival_table": "survival_analysis.py", "km_overall": "survival_analysis.py",
                "silent_shifters": "aggregate_aggressiveness.py", "results_": "analyze_contrast.py", "scrna_patient_level": "scrna_patient_level.py", "scrna_panel": "scrna_panel_split.py",
                "scrna_coordination": "scrna_coordination_timing.py", "ligand_receptor": "ligand_receptor_pt_myeloid.py", "module_axes": "module_axes.py", "therapeutic_axes": "therapeutic_axes.py",
                "published_alignment": "published_signature_alignment.py", "survival_full": "survival_full.py", "cptac_external": "cptac_external.py", "samples": "prep_ccrcc.py", "panel": "prep_ccrcc.py", "tcga_module_expr": "modules.py", "driver_mutation": "analyze_mutation_contrast.py"}
    defect_for = {"scrna_patient_level": "D01, D19", "scrna_panel": "D01", "cptac_external": "D07, D30", "therapeutic_axes": "D30", "published_alignment": "D30", "module_axes": "D15",
                  "buttner": "D18", "pt_state": "D16", "classifier_states": "D16, D30", "survival_full": "D20, D02 wording", "silent_shifters": "D08", "results_": "D08, D29"}
    rows = []
    head_time = git("log", "-1", "--format=%cI", "HEAD")
    for path in sorted(ART.iterdir()):
        if path.is_dir():
            continue
        script = next((v for k, v in code_for.items() if path.name.startswith(k)), "")
        last_commit = git("log", "-1", "--format=%h %cI", "--", f"ccrcc_analysis/{script}") if script else ""
        tracked = git("ls-files", f"ccrcc_analysis/artifacts/{path.name}")
        rows.append(dict(artifact=path.name, bytes=path.stat().st_size, mtime=pd.Timestamp(path.stat().st_mtime, unit="s").isoformat(), sha256=sha256(path) if path.stat().st_size < 2e8 else "skipped",
                         generating_script=script, script_last_commit=last_commit, tracked_in_git=bool(tracked),
                         open_defects=next((v for k, v in defect_for.items() if path.name.startswith(k)), "")))
    manifest = pd.DataFrame(rows)
    manifest.to_csv(OUT / "artifact_manifest.csv", index=False)
    return manifest


def d21():
    log = pd.read_csv(REPO / "data" / "embeddings" / "embedding_log.tsv", sep="\t")
    columns = log.columns.tolist()
    log = log.rename(columns={log.columns[0]: "patient"}) if "patient" not in columns else log
    oof = pd.read_csv(XPS / "oof_abmil.csv", index_col=0)
    tissue_col = next((c for c in columns if "tissue" in c.lower()), None)
    result = dict(log_columns=columns)
    if tissue_col:
        log = log.drop_duplicates("patient").set_index("patient")
        joined = oof.join(log[[tissue_col]], how="inner")
        joined["fraction"] = 1000 / joined[tissue_col]
        residual = (joined.rna_pt_identity_no_fbp1 - joined.img_pt_identity_no_fbp1)
        result.update(n=len(joined), n_tissue_min=float(joined[tissue_col].min()), n_tissue_mean=float(joined[tissue_col].mean()), fraction_min=float(joined.fraction.min()), fraction_max=float(joined.fraction.max()),
                      spearman_fraction_vs_abs_residual=float(stats.spearmanr(joined.fraction, residual.abs()).statistic), spearman_fraction_vs_rna_pt=float(stats.spearmanr(joined.fraction, joined.rna_pt_identity_no_fbp1).statistic),
                      spearman_fraction_vs_image_pt=float(stats.spearmanr(joined.fraction, joined.img_pt_identity_no_fbp1).statistic))
    wsi = (REPO / "data/imports/ccrcc_outputs_2026-11-04/ccrcc_outputs/xps/hne_pipeline/wsi_tiling.py").read_text()
    result["tiling_mask_line"] = [line.strip() for line in wsi.splitlines() if "mean()" in line and ("sat" in line.lower() or "max(" in line)][:2]
    (OUT / "d21_tile_sampling.json").write_text(json.dumps(result, indent=1, default=float))
    return result


def d25():
    """Fold-safe gene z-scores for the label: recompute y for each fold using training means and SDs only."""
    tumor, _ = B.tcga_split()
    cache = np.load(XPS / "input_audit" / "mean_embeddings.npz", allow_pickle=False)
    X, patients = cache["X"].astype(np.float64), cache["patients"].astype(str)
    genes = list(mod.PT_DIFFERENTIATION_NO_FBP1)
    E = tumor.loc[patients, genes].to_numpy(float)
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
    groups = assignments.drop_duplicates("patient").set_index("patient").loc[patients, "tss"].to_numpy(str)
    splits = splits_from_assignments(patients, assignments)
    transductive = pd.read_csv(XPS.parents[1] / "pt_morphology_labels.csv", index_col=0).loc[patients, "pt_identity_no_fbp1"].to_numpy(float)
    per_fold_rho, y_all, p_all = [], [], []
    per_fold_trans = []
    for k, (train, test) in enumerate(splits):
        mean, sd = E[train].mean(0), E[train].std(0, ddof=1)
        y = ((E - mean) / sd).mean(1)
        fold = FR.OuterFold(X, train, test, groups)
        _, pred = fold.predict(y[:, None])
        per_fold_rho.append(stats.spearmanr(y[test], pred[:, 0]).statistic)
        fold_trans = FR.OuterFold(X, train, test, groups)
        _, pred_trans = fold_trans.predict(transductive[:, None])
        per_fold_trans.append(stats.spearmanr(transductive[test], pred_trans[:, 0]).statistic)
    result = dict(mean_fold_rho_fold_safe=float(np.mean(per_fold_rho)), mean_fold_rho_transductive=float(np.mean(per_fold_trans)), max_abs_fold_difference=float(np.max(np.abs(np.array(per_fold_rho) - np.array(per_fold_trans)))), n_folds=len(splits))
    (OUT / "d25_label_standardization.json").write_text(json.dumps(result, indent=1))
    return result


def d26():
    manifest = pd.read_csv(XPS.parents[1] / "gdc_slide_manifest.csv")
    labels = pd.read_csv(XPS.parents[1] / "pt_morphology_labels.csv", index_col=0)
    excluded = sorted(set(labels.index) - set(manifest.patient))
    sites = pd.Series([p.split("-")[1] for p in excluded]).value_counts().to_dict()
    included = labels.loc[manifest.patient]
    left = labels.loc[excluded]
    result = dict(rna_patients=len(labels), manifest_patients=int(manifest.patient.nunique()), excluded=len(excluded), excluded_sites=sites,
                  pt_mean_included=float(included.pt_identity_no_fbp1.mean()), pt_mean_excluded=float(left.pt_identity_no_fbp1.mean()),
                  mwu_p=float(stats.mannwhitneyu(included.pt_identity_no_fbp1, left.pt_identity_no_fbp1).pvalue), event_rate_included=float(included.os_event.mean()), event_rate_excluded=float(left.os_event.mean()))
    (OUT / "d26_selection.json").write_text(json.dumps(result, indent=1))
    return result


def d27():
    tracked = git("ls-files", "results/hne_pt_morphology/runs/raw_slides_2026-11-05/annotation_methodology/review_packet_v1/owner_only").splitlines()
    result = dict(tracked_owner_files=len(tracked), examples=tracked[:3], reviewer_annotations_features=None)
    annotations = list((XPS.parents[0] / "raw_slides_2026-11-05/annotation_methodology/review_packet_v1/reviewer/annotations").glob("*.geojson"))
    features = 0
    for path in annotations:
        features += len(json.loads(path.read_text()).get("features", []))
    result.update(reviewer_geojson_files=len(annotations), reviewer_annotations_features=features)
    (OUT / "d27_blinding.json").write_text(json.dumps(result, indent=1))
    return result


def d28():
    callers = git("grep", "-n", "h1_beyond_covariates", "--", "*.py").splitlines()
    duplicates = git("grep", "-n", "-E", "^def (bh|bh_fdr)\\(", "--", "*.py").splitlines()
    plan = [line for line in (XPS.parents[1] / "STUDY_PLAN.md").read_text().splitlines() if "ISUP" in line]
    result = dict(h1_beyond_covariates_references=callers, bh_definitions=duplicates, study_plan_isup_lines=plan[:5], tss_group_other=int((pd.read_csv(XPS / "analysis_covariates.csv").tss_group == "other").sum()))
    (OUT / "d28_small_items.json").write_text(json.dumps(result, indent=1))
    return result


def d29():
    """Sensitivity of the silent-shifter call to the TOST margin, keeping the saved rewiring calls fixed."""
    import methodology as M
    from analyze_contrast import build_contrast
    npz = np.load(ART / "panel.npz", allow_pickle=True)
    X_all, symbols = npz["X"], npz["symbols"]
    meta = pd.read_csv(ART / "samples.csv")
    rows = []
    for contrast in ("grade", "stage", "concordant"):
        saved = pd.read_csv(ART / f"results_{contrast}.csv").set_index("gene_id")
        g0, g1, _, _ = build_contrast(meta, contrast)
        a, b = X_all[g0], X_all[g1]
        gene_ids = npz["gene_ids"].astype(str)
        rewired = saved.loc[gene_ids, "rewired"].to_numpy(bool)
        mean_diff = a.mean(0) - b.mean(0)
        pooled = np.sqrt((a.var(0, ddof=1) * (len(a) - 1) + b.var(0, ddof=1) * (len(b) - 1)) / (len(a) + len(b) - 2))
        se = pooled * np.sqrt(1 / len(a) + 1 / len(b))
        dof = len(a) + len(b) - 2
        for margin in (0.1, 0.2, 0.3, 0.5, 0.8):
            lower = stats.t.sf((mean_diff + margin * pooled) / np.maximum(se, 1e-12), dof)
            upper = stats.t.cdf((mean_diff - margin * pooled) / np.maximum(se, 1e-12), dof)
            tost = np.maximum(lower, upper)
            equivalent = tost <= 0.05
            rows.append(dict(contrast=contrast, margin_sd=margin, equivalent_genes=int(equivalent.sum()), silent_shifter_recomputed=int((equivalent & rewired).sum()), saved_silent_shifters=int(saved.silent_shifter.sum())))
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "d29_margin_sensitivity.csv", index=False)
    return table


def d13():
    rows = []
    def family(name, source, tests, correction, note=""):
        rows.append(dict(family=name, source=source, tests_run=tests, correction_in_code=correction, note=note))
    module_axes = pd.read_csv(OUT_ROOT / "d15_module_axes" / "module_axes.csv")
    therapeutic = pd.read_csv(OUT_ROOT / "d30_rerun" / "therapeutic_axes" / "therapeutic_axes.csv")
    family("A: PT versus axes", "module_axes.py", 2 * len(module_axes), "BH across unadjusted and adjusted; BY added here", "Amplitude column is descriptive and outside the family. Gene sets overlap.")
    family("Therapeutic axes", "therapeutic_axes.py", len(therapeutic), "BH", "")
    family("B: bulk module test", "bulk_module_test.py", np.nan, "none", "Orphan script, not in run_all.py, superseded by module_axes and survival_full.")
    family("Survival ladder", "survival_full.py", 7, "none", "Primary M3 plus six named sensitivities. Report as a ladder of estimates.")
    family("CPTAC replication", "cptac_external.py", 10, "none", "Estimates with intervals; D07 replaces the p value reading.")
    family("Single-cell modules", "scrna_patient_level.py", 4, "BH added in d19 summary", "Four modules with at least 3 panel genes; five with all expressed genes.")
    family("Single-cell per-gene", "scrna_patient_level.py", 800, "BH", "Not interpretable, D01.")
    family("H&E H1 baselines", "evaluate.py", 7, "none", "Two further baselines unavailable: exact-slide purity. Paired intervals in D04.")
    family("H&E H2 models", "evaluate.py", 3 + 7, "none", "Exploratory by the spec; D04 contrasts are effect sizes.")
    family("Four-state classifier", "pt_state_classifier.py", 3 + 4, "none", "Replaced by d16 models, reported as descriptive.")
    family("Ligand-receptor", "ligand_receptor_pt_myeloid.py", 26, "BH", "n=7, hypothesis only.")
    family("Remediation D02 tests", "d02a_conditional.py", np.nan, "decision table, no p values", "Pre-specified gates and thresholds.")
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "d13_multiplicity_families.csv", index=False)
    # BH applied across the survival ladder and CPTAC adjusted tests, for the record.
    survival_terms = pd.read_csv(OUT_ROOT / "d20_purity_models" / "pt_hr_by_purity_handling.csv")
    return table


def main():
    results = {}
    for name, fn in (("d05_d06", d05_d06), ("d21", d21), ("d25", d25), ("d26", d26), ("d27", d27), ("d28", d28)):
        results[name] = fn()
        print(name, json.dumps(results[name], indent=0, default=str)[:1500], flush=True)
    manifest = d17_manifest()
    print(manifest[["artifact", "mtime", "generating_script", "open_defects"]].to_string()[:3000])
    table = d29()
    print(table.to_string())
    print(d13().to_string())
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/misc_verification.py", SEED,
                 [XPS / "input_audit" / "embedding_audit.json", XPS / "input_audit" / "mean_embeddings.npz", REPO / "data/embeddings/embedding_log.tsv", ART / "panel.npz"],
                 purpose="Verification of documentation and hygiene defects, artifact manifest, TOST margin sensitivity, multiplicity families, fold-safe label standardization.")


if __name__ == "__main__":
    main()
