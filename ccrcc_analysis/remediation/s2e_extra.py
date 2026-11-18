"""S2E: protein-level axes, within-malignant-cell PT with FAO, full-resolution grade and stage, curated TCGA endpoints.
Spec: SPEC_2026-11-05_S2E.md.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2e_extra.py
"""
from __future__ import annotations

import json
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, CPTAC, OUT_ROOT, REPO, SCRNA, outdir, sha256, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from scipy import stats  # noqa: E402

import cptac_external as CE  # noqa: E402
import modules as mod  # noqa: E402
import nephron_index as NI  # noqa: E402
import sc_raw  # noqa: E402
from cptac_io import load_omic  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
BOOT = 2000
OUT = outdir("s2e_extra")
SPEC_SHA256 = "e51e4d42e0a0ab2220005427f828563092ae9fecd71f8e49afb767176390f568"
CDR = REPO / "data" / "external" / "tcga_cdr_2026-11-05" / "TCGA-CDR-SupplementalTableS1.xlsx"
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
FAO, MYELOID = list(mod.FATTY_ACID_OXIDATION), list(mod.MYELOID_INFLAMMATION)
COV4 = ["age", "sex_male", "grade_high", "stage_high"]


def z(series):
    return (series - series.mean()) / series.std(ddof=0)


# E1 ------------------------------------------------------------------------------------------------------------------
def protein_scores(values, genes):
    present = [g for g in genes if g in values.columns]
    frame = values[present]
    return ((frame - frame.mean(0)) / (frame.std(0) + 1e-9)).mean(axis=1, skipna=True)


def residual(y, X):
    design = np.column_stack([np.ones(len(y)), X])
    return y - design @ np.linalg.lstsq(design, y, rcond=None)[0]


def e1_protein():
    genes = sorted(set(PT) | set(FAO) | set(MYELOID) | set(mod.IMMUNE) | set(mod.STROMAL))
    protein, present = load_omic("proteomics.csv", genes)
    rows = []
    sets = {"FAO": FAO, "myeloid inflammation": MYELOID}
    rng = np.random.default_rng(SEED)
    n = len(protein)
    draws = [rng.integers(0, n, n) for _ in range(BOOT)]
    for name, axis in sets.items():
        def stat(frame, partial):
            a, b = protein_scores(frame, PT).to_numpy(float), protein_scores(frame, axis).to_numpy(float)
            if partial:
                imm = protein_scores(frame, [g for g in mod.IMMUNE if g not in axis]).to_numpy(float)
                stro = protein_scores(frame, [g for g in mod.STROMAL if g not in axis]).to_numpy(float)
                X = np.column_stack([imm, stro])
                keep = np.isfinite(a) & np.isfinite(b) & np.isfinite(X).all(1)
                a, b = residual(a[keep], X[keep]), residual(b[keep], X[keep])
            else:
                keep = np.isfinite(a) & np.isfinite(b)
                a, b = a[keep], b[keep]
            return float(np.corrcoef(a, b)[0, 1])
        for partial in (False, True):
            values = [stat(protein.iloc[i], partial) for i in draws]
            point = stat(protein, partial)
            lo, hi = np.nanpercentile(values, [2.5, 97.5])
            read = "replicated at protein level" if name == "FAO" and lo > 0 else ("replicated at protein level" if name != "FAO" and hi < 0 else "not replicated at protein level")
            rows.append(dict(axis=name, version="partial on protein immune and stromal" if partial else "unadjusted", r=point, lo=float(lo), hi=float(hi), n=n, pt_proteins=sum(g in present for g in PT), axis_proteins=sum(g in present for g in axis), axis_genes=len(axis), read=read))
    rna = NI.load_cohort("CPTAC")["tumor_log"]
    gene_rows = []
    for gene in PT + FAO:
        if gene in protein.columns and gene in rna.columns:
            pair = pd.concat([protein[gene].rename("p"), rna[gene].rename("r")], axis=1).dropna()
            gene_rows.append(dict(gene=gene, set="PT" if gene in PT else "FAO", n=len(pair), spearman_rna_protein=float(stats.spearmanr(pair.p, pair.r).statistic)))
    pd.DataFrame(gene_rows).to_csv(OUT / "rna_protein_gene_spearman.csv", index=False)
    result = pd.DataFrame(rows)
    result.to_csv(OUT / "protein_axes.csv", index=False)
    return result, pd.DataFrame(gene_rows)


# E2 ------------------------------------------------------------------------------------------------------------------
def rank_columns(values):
    return stats.rankdata(values, axis=0)


def e2_malignant_cells():
    annotation = sc_raw.load_annotations()
    annotation = annotation[(annotation.dataset == "ccRCC") & (annotation.anno == "Tumor")].reset_index(drop=True)
    counts, aligned, symbols = sc_raw.load_counts(annotation)
    normalized = sc_raw.cp10k(counts).tocsr()
    logged = normalized.copy()
    logged.data = np.log1p(logged.data)
    # One symbol can appear twice in 10x features; the first occurrence is used, as in the rest of the repository.
    first = {}
    for i, s in enumerate(symbols):
        first.setdefault(str(s), i)
    pt_idx, fao_idx = [first[g] for g in PT if g in first], [first[g] for g in FAO if g in first]
    overall_mean = np.asarray(normalized.mean(axis=0)).ravel()
    pool_mask = overall_mean > 0
    pool_mask[pt_idx + fao_idx] = False
    edges = np.quantile(overall_mean[pool_mask], np.linspace(0, 1, 11))
    decile = np.clip(np.digitize(overall_mean, edges[1:-1]), 0, 9)
    pool_by_decile = {d: np.flatnonzero(pool_mask & (decile == d)) for d in range(10)}
    matched_deciles = decile[fao_idx]
    rng = np.random.default_rng(SEED)
    rows, patient_rows = [], []
    for patient in sorted(aligned.patient.unique()):
        cells = np.flatnonzero(aligned.patient.to_numpy() == patient)
        submatrix = logged[cells]
        means = np.asarray(submatrix.mean(axis=0)).ravel()
        squares = np.asarray(submatrix.multiply(submatrix).mean(axis=0)).ravel()
        sds = np.sqrt(np.maximum(squares - means ** 2, 0)) * np.sqrt(len(cells) / max(1, len(cells) - 1))

        def score(index):
            dense = submatrix[:, index].toarray()
            usable = sds[index] > 0
            if not usable.any():
                return np.zeros(len(cells)), 0
            return ((dense[:, usable] - means[index][usable]) / sds[index][usable]).mean(1), int(usable.sum())

        pt_score, pt_used = score(pt_idx)
        fao_score, fao_used = score(fao_idx)
        pt_rank = stats.rankdata(pt_score)
        observed = stats.spearmanr(pt_score, fao_score).statistic
        library = np.asarray(counts[cells].sum(axis=1)).ravel()
        random_values = np.empty(1000)
        for k in range(1000):
            draw = [int(rng.choice(pool_by_decile[int(d)])) for d in matched_deciles]
            s, _ = score(draw)
            if np.ptp(s) == 0:
                random_values[k] = 0.0
                continue
            random_values[k] = stats.spearmanr(pt_rank, s).statistic
        rows.append(dict(patient=patient, cells=len(cells), pt_genes_used=pt_used, fao_genes_used=fao_used, spearman_pt_fao=float(observed), random_median=float(np.median(random_values)), random_q025=float(np.percentile(random_values, 2.5)), random_q975=float(np.percentile(random_values, 97.5)),
                         percentile=float((random_values <= observed).mean() * 100), excess=float(observed - np.median(random_values)), spearman_pt_depth=float(stats.spearmanr(pt_score, library).statistic), spearman_fao_depth=float(stats.spearmanr(fao_score, library).statistic)))
        patient_rows.append(dict(patient=patient, pt_mean=float(pt_score.mean()), fao_raw_cp10k_mean=float(np.asarray(normalized[cells][:, fao_idx].mean(axis=0)).ravel().mean()), pt_raw_cp10k_mean=float(np.asarray(normalized[cells][:, pt_idx].mean(axis=0)).ravel().mean())))
        print(patient, rows[-1], flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "malignant_cell_pt_fao.csv", index=False)
    positive = int((table.excess > 0).sum())
    p = float(stats.binomtest(positive, len(table), 0.5).pvalue)
    between = pd.DataFrame(patient_rows)
    between.to_csv(OUT / "malignant_cell_patient_means.csv", index=False)
    summary = dict(patients=len(table), positive_excess=positive, sign_test_p=p, median_excess=float(table.excess.median()), read="present within malignant cells" if positive == len(table) else "not shown",
                   between_patient_spearman_pt_fao=float(stats.spearmanr(between.pt_raw_cp10k_mean, between.fao_raw_cp10k_mean).statistic), median_observed=float(table.spearman_pt_fao.median()), median_random=float(table.random_median.median()))
    (OUT / "malignant_cell_summary.json").write_text(json.dumps(summary, indent=1))
    return table, summary


# E3 ------------------------------------------------------------------------------------------------------------------
def categorical_design(frame, columns):
    out = frame.copy()
    created = []
    for column in columns:
        levels = sorted(out[column].dropna().unique())
        for level in levels[1:]:
            name = f"{column}_{level}"
            out[name] = (out[column] == level).astype(float).where(out[column].notna())
            created.append(name)
    return out.drop(columns=columns), created


def merge_sparse(frame, column):
    """Merge a level with no death into the adjacent level (toward the middle of the ordered scale)."""
    merges = []
    while True:
        counts = frame.groupby(column).os_event.sum()
        levels = sorted(counts.index)
        sparse = [l for l in levels if counts[l] == 0]
        if not sparse or len(levels) <= 2:
            return frame, merges
        level = sparse[0]
        target = levels[levels.index(level) + 1] if levels.index(level) < len(levels) / 2 else levels[levels.index(level) - 1]
        frame = frame.copy()
        frame[column] = frame[column].replace(level, target)
        merges.append(f"{column} {level} into {target}")


def fit_categorical(frame, base_terms, label, cohort):
    d = frame[["pt", "grade4", "stage4", "os_time", "os_event"] + base_terms].dropna()
    d = d[d.os_time > 0].copy()
    d, merges_g = merge_sparse(d, "grade4")
    d, merges_s = merge_sparse(d, "stage4")
    binary = d.copy()
    binary["grade_high"] = (binary.grade4 >= 3).astype(float)
    binary["stage_high"] = (binary.stage4 >= 3).astype(float)
    for column in ("pt", "age") + (("purity_absolute",) if "purity_absolute" in base_terms else ()):
        d[column], binary[column] = z(d[column]), z(binary[column])
    full, created = categorical_design(d, ["grade4", "stage4"])
    s = CoxPHFitter().fit(full[["pt"] + base_terms + created + ["os_time", "os_event"]], "os_time", "os_event").summary.loc["pt"]
    b = CoxPHFitter().fit(binary[["pt"] + base_terms + ["grade_high", "stage_high", "os_time", "os_event"]], "os_time", "os_event").summary.loc["pt"]
    hr, lo, hi = float(np.exp(s["coef"])), float(np.exp(s["coef lower 95%"])), float(np.exp(s["coef upper 95%"]))
    hr_b, lo_b, hi_b = float(np.exp(b["coef"])), float(np.exp(b["coef lower 95%"])), float(np.exp(b["coef upper 95%"]))
    status_changed = (hi < 1) != (hi_b < 1)
    return dict(cohort=cohort, model=label, n=len(d), events=int(d.os_event.sum()), hr_categorical=hr, lo=lo, hi=hi, hr_binary_same_patients=hr_b, lo_binary=lo_b, hi_binary=hi_b, difference=hr - hr_b, parameters=1 + len(base_terms) + len(created), merges="; ".join(merges_g + merges_s), read="robust" if abs(hr - hr_b) <= 0.1 and not status_changed else "sensitive")


def stage_group_from_tnm(tnm):
    text = str(tnm)
    t, n, m = text[text.index("T") + 1], text[text.index("N") + 1], text[text.index("M") + 1]
    if m == "1" or t == "4" or n == "2":
        return 4.0
    if t == "3" or n == "1":
        return 3.0
    return 2.0 if t == "2" else 1.0


def e3_full_resolution():
    samples = pd.read_csv(ART / "samples.csv")
    samples = samples[samples.sample_type == "tumor"].copy()
    samples["patient"] = ["-".join(str(b).split("-")[:3]) for b in samples.barcode]
    samples = samples.drop_duplicates("patient").set_index("patient")
    surv = pd.read_csv(ART / "survival_full_table.csv", index_col=0)
    tumor = NI.load_cohort("TCGA")["tumor_log"]
    t = surv[["age", "sex_male", "purity_absolute", "os_time", "os_event"]].copy()
    t["pt"] = mod.module_score(tumor, PT).reindex(t.index)
    t["grade4"] = samples["grade"].astype(str).str.upper().str.strip().map({"G1": 1.0, "G2": 2.0, "G3": 3.0, "G4": 4.0}).reindex(t.index)
    t["stage4"] = samples["stage"].astype(str).map({"Stage I": 1.0, "Stage II": 2.0, "Stage III": 3.0, "Stage IV": 4.0}).reindex(t.index)
    raw = pd.read_csv(CPTAC / "clinical.csv").set_index("Patient_ID")
    c = CE.clinical()[["age", "sex_male", "os_time", "os_event"]].copy()
    c["pt"] = mod.module_score(NI.load_cohort("CPTAC")["tumor_log"], PT).reindex(c.index)
    c["grade4"] = raw["histologic_grade"].astype(str).str.extract(r"(G\d)")[0].map({"G1": 1.0, "G2": 2.0, "G3": 3.0, "G4": 4.0}).reindex(c.index)
    c["stage4"] = raw["tumor_stage_pathological"].astype(str).map({"Stage I": 1.0, "Stage II": 2.0, "Stage III": 3.0, "Stage IV": 4.0}).reindex(c.index)
    e = pd.read_csv(OUT_ROOT / "s2a_third_cohort" / "emtab1980_patient_table.csv", index_col=0)
    e["grade4"] = e.grade_raw.map({"1": 1.0, "2": 2.0, "3": 3.0, "4": 4.0, 1: 1.0, 2: 2.0, 3: 3.0, 4: 4.0})
    e["stage4"] = e.tnm.map(stage_group_from_tnm)
    rows = [fit_categorical(t, ["age", "sex_male", "purity_absolute"], "M3 covariates, 4-level grade and stage", "TCGA"),
            fit_categorical(t, ["age", "sex_male"], "no purity, 4-level grade and stage", "TCGA"),
            fit_categorical(c, ["age", "sex_male"], "4-level grade and stage", "CPTAC"),
            fit_categorical(e, ["age", "sex_male"], "4-level grade and stage", "E-MTAB-1980")]
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "full_resolution_covariates.csv", index=False)
    return table


# E4 ------------------------------------------------------------------------------------------------------------------
def e4_cdr():
    raw = pd.read_excel(CDR, sheet_name="TCGA-CDR", index_col=0)
    kirc = raw[raw["type"] == "KIRC"].set_index("bcr_patient_barcode")
    surv = pd.read_csv(ART / "survival_full_table.csv", index_col=0)
    tumor = NI.load_cohort("TCGA")["tumor_log"]
    cov5 = COV4 + ["purity_absolute"]
    table = surv[cov5 + ["os_time", "os_event"]].copy()
    table["pt"] = mod.module_score(tumor, PT).reindex(table.index)
    for column in ("OS", "OS.time", "DSS", "DSS.time", "PFI", "PFI.time"):
        table[column] = pd.to_numeric(kirc[column], errors="coerce").reindex(table.index)
    both = table.dropna(subset=["os_time", "os_event", "OS", "OS.time"])
    agreement = dict(patients_repo=len(table), patients_in_cdr=int(table.index.isin(kirc.index).sum()), both=len(both), os_event_agree=float((both.os_event == both["OS"]).mean()), os_event_disagree=int((both.os_event != both["OS"]).sum()), os_time_within_30d=float(((both.os_time - both["OS.time"]).abs() <= 30).mean()), os_time_disagree_over_30d=int(((both.os_time - both["OS.time"]).abs() > 30).sum()), median_abs_diff=float((both.os_time - both["OS.time"]).abs().median()))
    rows = []
    for endpoint, time_col, event_col in (("OS repository", "os_time", "os_event"), ("OS CDR", "OS.time", "OS"), ("DSS CDR", "DSS.time", "DSS"), ("PFI CDR", "PFI.time", "PFI")):
        for covariates, label in ((cov5, "M3 covariates"), (COV4, "no purity")):
            d = table[["pt"] + covariates + [time_col, event_col]].dropna().rename(columns={time_col: "T", event_col: "E"})
            d = d[d["T"] > 0].copy()
            for column in ["pt", "age"] + (["purity_absolute"] if "purity_absolute" in covariates else []):
                d[column] = z(d[column])
            s = CoxPHFitter().fit(d, "T", "E").summary.loc["pt"]
            hi = float(np.exp(s["coef upper 95%"]))
            rows.append(dict(endpoint=endpoint, model=label, n=len(d), events=int(d.E.sum()), HR=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=hi, read="robust" if hi < 1 else "sensitive"))
    result = pd.DataFrame(rows)
    result.to_csv(OUT / "curated_endpoints.csv", index=False)
    (OUT / "os_agreement_with_cdr.json").write_text(json.dumps(agreement, indent=1))
    return result, agreement


def main():
    spec = OUT / "SPEC_2026-11-05_S2E.md"
    if sha256(spec) != SPEC_SHA256:
        raise SystemExit("Specification changed; write an amendment instead.")
    pd.set_option("display.width", 240, "display.max_columns", 40, "display.max_colwidth", 60)
    protein, genewise = e1_protein()
    print(protein.round(3).to_string()); print(genewise.round(3).to_string(), flush=True)
    table3 = e3_full_resolution()
    print(table3.round(3).to_string(), flush=True)
    cdr, agreement = e4_cdr()
    print(cdr.round(3).to_string()); print(agreement, flush=True)
    cells, summary = e2_malignant_cells()
    print(cells.round(3).to_string()); print(summary, flush=True)
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2e_extra.py", SEED,
                 [CPTAC / "proteomics.csv", CPTAC / "transcriptomics.csv", CPTAC / "clinical.csv", ART / "survival_full_table.csv", ART / "samples.csv", CDR, SCRNA / "GSE159115_ccRCC_anno.csv.gz", OUT_ROOT / "s2a_third_cohort" / "emtab1980_patient_table.csv", spec],
                 purpose="Runnable triage items that can change a claim. Spec: SPEC_2026-11-05_S2E.md.",
                 notes="CDR source: https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81 with receipt in data/external/tcga_cdr_2026-11-05/RECEIPT.csv.")


if __name__ == "__main__":
    main()
