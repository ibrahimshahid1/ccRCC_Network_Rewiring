"""S2F step 2: what the tile texture classes say about image recovery of the RNA PT score. Spec: SPEC_2026-11-05_S2F.md.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2f_analysis.py
"""
from __future__ import annotations

import json
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, REPO, XPS, outdir, sha256, write_readme  # noqa: E402
import h5py  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from scipy import stats  # noqa: E402

import fast_ridge as FR  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
OUT = outdir("s2f_slide_texture")
SPEC_SHA256 = "9562ebcdcee51727dce754135d4e702c94895a062ca517473b3acbd7282e8fa0"
TILES = OUT / "tiles"
EMB = REPO / "data" / "embeddings"
CLASSES = ("empty", "blood", "cancer", "normal", "stroma", "other")
PLAN = REPO / "results" / "hne_pt_morphology" / "runs" / "raw_slides_2026-11-05" / "available_slide_plan.csv"
COV = ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"]
MIN_CANCER = 100
MIN_NORMAL = 20
RECEIPTS = REPO / "results" / "hne_pt_morphology" / "runs" / "raw_slides_2026-11-05" / "gdc_working_copies" / "working_copy_receipts.json"
LOCAL = {row["patient"] for row in json.loads(RECEIPTS.read_text())}


def site_boot(values_fn, sites, reps=2000, seed=SEED):
    rng = np.random.default_rng(seed)
    unique = np.unique(sites)
    index = {s: np.flatnonzero(sites == s) for s in unique}
    out = []
    for _ in range(reps):
        i = np.concatenate([index[s] for s in rng.choice(unique, len(unique))])
        out.append(values_fn(i))
    return np.asarray(out, float)


def spearman_row(label, a, b, sites):
    keep = np.isfinite(a) & np.isfinite(b)
    a, b, s = a[keep], b[keep], sites[keep]
    rho = float(stats.spearmanr(a, b).statistic)
    boot = site_boot(lambda i: stats.spearmanr(a[i], b[i]).statistic, s)
    lo, hi = np.nanpercentile(boot, [2.5, 97.5])
    return dict(pair=label, rho=rho, lo=float(lo), hi=float(hi), n=int(keep.sum()), sites=int(len(np.unique(s))))


def rank_residual(y, X):
    design = np.column_stack([np.ones(len(y))] + [stats.rankdata(c) for c in X.T])
    y = stats.rankdata(y)
    return y - design @ np.linalg.lstsq(design, y, rcond=None)[0]


def partial_spearman(a, b, X):
    return float(np.corrcoef(rank_residual(a, X), rank_residual(b, X))[0, 1])


def restricted_oof(X, y, patients, assignments):
    """Exact ridge on the original site folds restricted to these patients; ensemble over 5 repeats."""
    subset = assignments[assignments.patient.isin(patients)]
    position = {p: i for i, p in enumerate(patients)}
    groups = subset.drop_duplicates("patient").set_index("patient").loc[patients, "tss"].to_numpy(str)
    total, count = np.zeros(len(y)), np.zeros(len(y))
    for _, repeat in subset.groupby("repeat", sort=True):
        fold = repeat.set_index("patient").loc[patients, "fold"].to_numpy()
        for value in sorted(np.unique(fold)):
            test = np.flatnonzero(fold == value)
            train = np.flatnonzero(fold != value)
            if set(groups[train]) & set(groups[test]):
                raise ValueError("Site crosses a restricted fold")
            outer = FR.OuterFold(X, train, test, groups)
            _, prediction = outer.predict(y[:, None])
            total[test] += prediction[:, 0]
            count[test] += 1
    if (count == 0).any():
        raise ValueError("A patient has no prediction")
    return total / count


def compare(condition, reference, y, sites):
    rho_c, rho_r = stats.spearmanr(y, condition).statistic, stats.spearmanr(y, reference).statistic
    boot = site_boot(lambda i: (stats.spearmanr(y[i], condition[i]).statistic, stats.spearmanr(y[i], reference[i]).statistic), sites)
    diff = boot[:, 0] - boot[:, 1]
    return dict(rho=float(rho_c), lo=float(np.nanpercentile(boot[:, 0], 2.5)), hi=float(np.nanpercentile(boot[:, 0], 97.5)), rho_all_tiles=float(rho_r), lo_all=float(np.nanpercentile(boot[:, 1], 2.5)), hi_all=float(np.nanpercentile(boot[:, 1], 97.5)), difference=float(rho_c - rho_r), diff_lo=float(np.nanpercentile(diff, 2.5)), diff_hi=float(np.nanpercentile(diff, 97.5)))


def cox_pair(frame, term):
    d = frame[[term, "normal_share"] + COV + ["os_time", "os_event"]].dropna()
    d = d[d.os_time > 0].copy()
    for column in (term, "normal_share", "age", "purity_absolute"):
        d[column] = (d[column] - d[column].mean()) / d[column].std(ddof=0)
    base = CoxPHFitter().fit(d.drop(columns="normal_share"), "os_time", "os_event").summary.loc[term]
    adjusted = CoxPHFitter().fit(d, "os_time", "os_event").summary
    a = adjusted.loc[term]
    share = adjusted.loc["normal_share"]
    return dict(term=term, n=len(d), events=int(d.os_event.sum()), hr_base=float(np.exp(base["coef"])), base_lo=float(np.exp(base["coef lower 95%"])), base_hi=float(np.exp(base["coef upper 95%"])), hr_adj=float(np.exp(a["coef"])), adj_lo=float(np.exp(a["coef lower 95%"])), adj_hi=float(np.exp(a["coef upper 95%"])),
                attenuation=float(1 - a["coef"] / base["coef"]), hr_normal_share=float(np.exp(share["coef"])), share_lo=float(np.exp(share["coef lower 95%"])), share_hi=float(np.exp(share["coef upper 95%"])))


def main():
    if sha256(OUT / "SPEC_2026-11-05_S2F.md") != SPEC_SHA256:
        raise SystemExit("Specification changed; write an amendment instead.")
    log = pd.read_csv(OUT / "slide_log.csv").drop_duplicates("patient", keep="last")
    plan = pd.read_csv(PLAN)
    plan = plan[plan.usable_raw.astype(str).str.lower() == "true"]
    done = [p for p in plan.patient if (TILES / f"{p}.npz").exists()]
    oof = pd.read_csv(XPS / "oof_abmil.csv", index_col=0)
    ridge = pd.read_csv(OUT_ROOT / "d09_d11_ridge" / "fast_ridge_oof.csv", index_col=0).fast_ridge_ensemble
    tumor = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", index_col=0)
    records = pd.read_csv(OUT_ROOT / "d02b_slide_records" / "patient_slide_table.csv").set_index("patient")
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})

    rows, means = [], {}
    for patient in done:
        data = np.load(TILES / f"{patient}.npz")
        probabilities, labels = data["probabilities"], data["probabilities"].argmax(1)
        with h5py.File(EMB / f"{patient}.h5", "r") as handle:
            embeddings = handle["emb"][:].astype(np.float64)
            if not np.array_equal(handle["coords"][:], data["coords"]):
                raise ValueError(f"Coordinates differ for {patient}")
        row = dict(patient=patient, tiles=len(labels), p_normal_mean=float(probabilities[:, 3].mean()), p_cancer_mean=float(probabilities[:, 2].mean()))
        for k, name in enumerate(CLASSES):
            row[f"{name}_share"] = float((labels == k).mean())
        rows.append(row)
        cancer, normal = labels == 2, labels == 3
        means[patient] = dict(all=embeddings.mean(0), no_normal=embeddings[~normal].mean(0), cancer=embeddings[cancer].mean(0) if cancer.sum() else None, normal=embeddings[normal].mean(0) if normal.sum() else None, n_cancer=int(cancer.sum()), n_normal=int(normal.sum()))
    table = pd.DataFrame(rows).set_index("patient")
    table["tss"] = oof.tss.astype(str).reindex(table.index)
    table["rna_pt"] = oof.rna_pt_identity_no_fbp1.reindex(table.index)
    table["mil_pt"] = oof.img_pt_identity_no_fbp1.reindex(table.index)
    table["ridge_pt"] = ridge.reindex(table.index)
    table["nephron_index"] = tumor.I_log.reindex(table.index)
    table["f_cons"] = tumor.f_cons.reindex(table.index)
    table["flag"] = tumor.flag_non_ccrcc_phenotype.reindex(table.index)
    table["top_percent_normal"] = records.top_percent_normal_cells.reindex(table.index)
    table["bottom_percent_normal"] = records.get("bottom_percent_normal_cells", pd.Series(dtype=float)).reindex(table.index)
    table["mean_percent_normal"] = table[["top_percent_normal", "bottom_percent_normal"]].mean(axis=1)
    for column in COV + ["os_time", "os_event"]:
        table[column] = oof[column].reindex(table.index) if column in oof.columns else tumor[column].reindex(table.index)
    table.to_csv(OUT / "slide_texture_table.csv")
    sites = table.tss.to_numpy(str)

    # A. distribution.
    summary = dict(slides_planned=int(len(plan)), slides_classified=int(len(table)), md5_ok=int(log.md5_ok.astype(str).eq("True").sum()), md5_mismatch=int(log.md5_ok.astype(str).eq("False").sum()), md5_not_checked=int(log.md5_ok.astype(str).eq("not_checked").sum()), errors=int((log.error.notna() & ~log.error.astype(str).str.contains("Unsupported or missing image file")).sum()), sites=int(table.tss.nunique()),
                   median_normal_share=float(table.normal_share.median()), p90_normal_share=float(table.normal_share.quantile(0.9)), max_normal_share=float(table.normal_share.max()), slides_any_normal=int((table.normal_share > 0).sum()), slides_ge5pct_normal=int((table.normal_share >= 0.05).sum()), slides_ge20pct_normal=int((table.normal_share >= 0.20).sum()),
                   median_cancer_share=float(table.cancer_share.median()), p10_cancer_share=float(table.cancer_share.quantile(0.1)), median_stroma_share=float(table.stroma_share.median()), median_other_share=float(table.other_share.median()), median_blood_share=float(table.blood_share.median()), median_empty_share=float(table.empty_share.median()),
                   slides_ge_100_cancer=int(sum(m["n_cancer"] >= MIN_CANCER for m in means.values())), slides_ge_20_normal=int(sum(m["n_normal"] >= MIN_NORMAL for m in means.values())), tta_slides=int(pd.to_numeric(log.tta_label_agreement, errors="coerce").notna().sum()), tta_agreement_mean=float(pd.to_numeric(log.tta_label_agreement, errors="coerce").mean()), tta_agreement_min=float(pd.to_numeric(log.tta_label_agreement, errors="coerce").min()), median_seconds=float(pd.to_numeric(log.seconds, errors="coerce").median()))

    # B. correlations.
    pairs = [("normal share vs RNA PT", "normal_share", "rna_pt"), ("normal share vs MIL image PT", "normal_share", "mil_pt"), ("normal share vs ridge image PT", "normal_share", "ridge_pt"), ("normal share vs nephron index", "normal_share", "nephron_index"), ("normal share vs f_cons", "normal_share", "f_cons"), ("normal share vs frozen-section percent normal", "normal_share", "mean_percent_normal"),
             ("soft normal mean vs MIL image PT", "p_normal_mean", "mil_pt"), ("soft normal mean vs RNA PT", "p_normal_mean", "rna_pt"), ("cancer share vs RNA PT", "cancer_share", "rna_pt"), ("cancer share vs MIL image PT", "cancer_share", "mil_pt"), ("cancer share vs ridge image PT", "cancer_share", "ridge_pt"), ("stroma share vs RNA PT", "stroma_share", "rna_pt"), ("stroma share vs MIL image PT", "stroma_share", "mil_pt"), ("other share vs MIL image PT", "other_share", "mil_pt"), ("MIL image PT vs RNA PT", "mil_pt", "rna_pt"), ("ridge image PT vs RNA PT", "ridge_pt", "rna_pt")]
    correlations = pd.DataFrame([spearman_row(label, table[a].to_numpy(float), table[b].to_numpy(float), sites) for label, a, b in pairs])
    correlations.to_csv(OUT / "texture_correlations.csv", index=False)

    if len(table) < 60:
        # Volume lost; descriptive only, as the amendment states. No partial correlation, tile-subset ridge, Cox or label.
        log_all = pd.read_csv(OUT / "slide_log.csv")
        missing_rows = int(log_all.error.astype(str).str.contains("Unsupported or missing image file").sum())
        summary.update(decision="not determined, too few slides", spec_sha256=SPEC_SHA256, missing_file_rows=missing_rows, slides_on_drive_completed=int(len([p for p in table.index if p not in LOCAL])), slides_local_copies=int(len([p for p in table.index if p in LOCAL])))
        (OUT / "s2f_summary.json").write_text(json.dumps(summary, indent=1))
        for stale in ("partial_spearman.csv", "tile_subset_ridge.csv", "cox_with_normal_share.csv"):
            if (OUT / stale).exists():
                raise SystemExit(f"Unexpected file {stale}")
        write_readme(OUT, "OMP_NUM_THREADS=4 .venv/bin/python -I ccrcc_analysis/remediation/s2f_slide_texture.py --device mps --md5-first 9 --tta-first 9 --order-seed 20261105 --max-total 100 --max-hours 4 --max-slide-seconds 900; OMP_NUM_THREADS=4 .venv/bin/python -I ccrcc_analysis/remediation/s2f_slide_texture.py --device mps --local-only --tta-first 0; OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2f_analysis.py", SEED,
                     [PLAN, XPS / "oof_abmil.csv", OUT_ROOT / "d09_d11_ridge" / "fast_ridge_oof.csv", OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", OUT_ROOT / "d02b_slide_records" / "patient_slide_table.csv", REPO / "data" / "external" / "renal_texture_models" / "resnet18_tissue_classification.pth", OUT / "SPEC_2026-11-05_S2F.md", OUT / "AMENDMENT_2026-11-05_S2F_device.md", OUT / "AMENDMENT_2026-11-05_S2F_drive.md", OUT / "AMENDMENT_2026-11-05_S2F_volume_lost.md"],
                     purpose="Renal texture classes of the embedded tiles. Incomplete: the external drive was lost after 9 slides. Descriptive only, no decision label.",
                     notes="CTM was trained on TCGA-KIRC tiles among others; normal means normal renal texture and does not isolate proximal tubule. The 188 rows with a missing-file error in slide_log.csv record the lost volume, not damaged slides.")
        pd.set_option("display.width", 240, "display.max_columns", 40, "display.max_colwidth", 60)
        print(json.dumps(summary, indent=1)); print(correlations.round(3).to_string())
        print(table[["tss", "cancer_share", "normal_share", "stroma_share", "other_share", "blood_share", "empty_share", "rna_pt", "mil_pt", "nephron_index", "mean_percent_normal"]].round(3).to_string())
        return
    # C. partial Spearman on normal and cancer share.
    covariates = table[["normal_share", "cancer_share"]].to_numpy(float)
    partial_rows = []
    for name, column in (("MIL", "mil_pt"), ("ridge", "ridge_pt")):
        a, b = table[column].to_numpy(float), table.rna_pt.to_numpy(float)
        point = partial_spearman(a, b, covariates)
        boot = site_boot(lambda i: partial_spearman(a[i], b[i], covariates[i]), sites)
        lo, hi = np.nanpercentile(boot, [2.5, 97.5])
        partial_rows.append(dict(predictor=name, partial_rho=point, lo=float(lo), hi=float(hi), crude_rho=float(stats.spearmanr(a, b).statistic), n=len(a)))
    partial = pd.DataFrame(partial_rows)
    partial.to_csv(OUT / "partial_spearman.csv", index=False)

    # D. tile-subset ridge on identical patients.
    patients_all = [p for p in table.index]
    y_all = table.rna_pt.to_numpy(float)
    X_all = np.stack([means[p]["all"] for p in patients_all])
    X_none = np.stack([means[p]["no_normal"] for p in patients_all])
    reference = restricted_oof(X_all, y_all, patients_all, assignments)
    no_normal = restricted_oof(X_none, y_all, patients_all, assignments)
    subset_rows = [dict(condition="normal-texture tiles removed", n=len(patients_all), **compare(no_normal, reference, y_all, sites))]
    cancer_patients = [p for p in patients_all if means[p]["n_cancer"] >= MIN_CANCER]
    y_c = table.loc[cancer_patients, "rna_pt"].to_numpy(float)
    site_c = table.loc[cancer_patients, "tss"].to_numpy(str)
    ref_c = restricted_oof(np.stack([means[p]["all"] for p in cancer_patients]), y_c, cancer_patients, assignments)
    cancer_only = restricted_oof(np.stack([means[p]["cancer"] for p in cancer_patients]), y_c, cancer_patients, assignments)
    subset_rows.append(dict(condition=f"cancer-texture tiles only, slides with at least {MIN_CANCER}", n=len(cancer_patients), **compare(cancer_only, ref_c, y_c, site_c)))
    normal_patients = [p for p in patients_all if means[p]["n_normal"] >= MIN_NORMAL]
    if len(normal_patients) >= 30 and len(set(table.loc[normal_patients, "tss"])) >= 4:
        y_n = table.loc[normal_patients, "rna_pt"].to_numpy(float)
        site_n = table.loc[normal_patients, "tss"].to_numpy(str)
        try:
            ref_n = restricted_oof(np.stack([means[p]["all"] for p in normal_patients]), y_n, normal_patients, assignments)
            normal_only = restricted_oof(np.stack([means[p]["normal"] for p in normal_patients]), y_n, normal_patients, assignments)
            subset_rows.append(dict(condition=f"normal-texture tiles only, slides with at least {MIN_NORMAL} (descriptive)", n=len(normal_patients), **compare(normal_only, ref_n, y_n, site_n)))
        except ValueError as error:
            summary["normal_only_not_fit"] = str(error)
    else:
        summary["normal_only_not_fit"] = f"{len(normal_patients)} slides with at least {MIN_NORMAL} normal tiles; too few to fit across sites"
    subsets = pd.DataFrame(subset_rows)
    subsets.to_csv(OUT / "tile_subset_ridge.csv", index=False)

    # E. Cox with normal share.
    cox = pd.DataFrame([cox_pair(table, "rna_pt"), cox_pair(table, "mil_pt")])
    cox.to_csv(OUT / "cox_with_normal_share.csv", index=False)

    # Decision rule.
    corr_mil = correlations[correlations.pair == "normal share vs MIL image PT"].iloc[0]
    tracks = (corr_mil.rho >= 0.30 and corr_mil.lo > 0)
    falls = any((row.difference <= -0.10 and row.diff_hi < 0) for row in subsets.iloc[:2].itertuples())
    ok_intervals = all(row.lo > 0 for row in subsets.iloc[:2].itertuples()) and all(row.diff_lo <= 0 <= row.diff_hi or row.diff_lo > 0 for row in subsets.iloc[:2].itertuples())
    if len(table) < 60:
        label = "not determined, too few slides"
    elif tracks or falls:
        label = "image score tracks visible normal tissue"
    elif ok_intervals:
        label = "no evidence that visible normal tissue drives image recovery"
    else:
        label = "not determined"
    summary.update(decision=label, spec_sha256=SPEC_SHA256)
    (OUT / "s2f_summary.json").write_text(json.dumps(summary, indent=1))
    write_readme(OUT, "OMP_NUM_THREADS=4 .venv/bin/python -I ccrcc_analysis/remediation/s2f_slide_texture.py; OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2f_analysis.py", SEED,
                 [PLAN, XPS / "oof_abmil.csv", XPS / "cv_assignments.csv", OUT_ROOT / "d09_d11_ridge" / "fast_ridge_oof.csv", OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", OUT_ROOT / "d02b_slide_records" / "patient_slide_table.csv", REPO / "data" / "external" / "renal_texture_models" / "resnet18_tissue_classification.pth", OUT / "SPEC_2026-11-05_S2F.md"],
                 purpose="Renal texture classes of the embedded tiles and their relation to image recovery of RNA PT. Spec: SPEC_2026-11-05_S2F.md.",
                 notes="Raw slides are on /Volumes/DATA/ccrcc_data/wsi and were read only, each checked against the GDC md5. CTM was trained on TCGA-KIRC tiles among others; normal means normal renal texture and does not isolate proximal tubule.")
    pd.set_option("display.width", 240, "display.max_columns", 40, "display.max_colwidth", 60)
    print(json.dumps(summary, indent=1)); print(correlations.round(3).to_string()); print(partial.round(3).to_string()); print(subsets.round(3).to_string()); print(cox.round(3).to_string())


if __name__ == "__main__":
    main()
