"""S2D: sensitivity of the main results to the phenotype flag and to the possible TCGA-CW-5591 tumor/normal swap.
Spec: SPEC_2026-11-05_S2D.md. Exploratory throughout: flag and swap were defined post hoc in stage 1.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2d_flag_swap.py
"""
from __future__ import annotations

import json
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, OUT_ROOT, REPO, TCGA, XPS, outdir, sha256, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from lifelines.utils import concordance_index  # noqa: E402
from scipy import stats  # noqa: E402

import cptac_external as CE  # noqa: E402
import fast_ridge as FR  # noqa: E402
import modules as mod  # noqa: E402
import nephron_index as NI  # noqa: E402
from analyze_mutation_contrast import SILENT_EFFECTS  # noqa: E402
from cv import splits_from_assignments  # noqa: E402
from s2a_third_cohort import boot_pearson, firth_row  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
OUT = outdir("s2d_flag_swap")
SPEC_SHA256 = "299eccb3cddd7e14df1bb483c696ff23334ec93896a74f1ff9e62d0e56a16bd9"
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
FAO, MYELOID = list(mod.FATTY_ACID_OXIDATION), list(mod.MYELOID_INFLAMMATION)
COV4 = ["age", "sex_male", "grade_high", "stage_high"]
COV5 = COV4 + ["purity_absolute"]
SWAP = "TCGA-CW-5591"
DRIVERS = ["VHL", "PBRM1", "BAP1", "SETD2"]
B_DC = 500


def z(values):
    values = np.asarray(values, float)
    return (values - np.nanmean(values)) / np.nanstd(values)


def cox_set(frame, score, covariates):
    d = frame[[score] + covariates + ["os_time", "os_event"]].dropna()
    d = d[d.os_time > 0].copy()
    d[score] = z(d[score])
    for column in ("age", "purity_absolute"):
        if column in d:
            d[column] = z(d[column])
    s = CoxPHFitter().fit(d, "os_time", "os_event").summary.loc[score]
    return dict(n=len(d), events=int(d.os_event.sum()), estimate=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"])))


def site_cluster_spearman(y, x, sites, reps=2000, seed=SEED):
    rng = np.random.default_rng(seed)
    unique = np.unique(sites)
    index = {s: np.flatnonzero(sites == s) for s in unique}
    values = []
    for _ in range(reps):
        i = np.concatenate([index[s] for s in rng.choice(unique, len(unique))])
        values.append(stats.spearmanr(y[i], x[i]).statistic)
    lo, hi = np.nanpercentile(values, [2.5, 97.5])
    return float(stats.spearmanr(y, x).statistic), float(lo), float(hi)


def delta_c_set(d, seed=SEED, reps=B_DC):
    """Same procedure as D04: fixed z-scores, identical resamples across contrasts, Cox layer only."""
    models = dict(M0=[], M1=["rna_pt"], M2=["img_pt"], M3=["rna_pt", "img_pt"])
    contrasts = [("RNA PT beyond clinical and ABSOLUTE", "M1", "M0"), ("image PT beyond clinical and ABSOLUTE", "M2", "M0"), ("image PT beyond RNA PT", "M3", "M1")]
    rng = np.random.default_rng(seed)
    n = len(d)
    deltas = {label: [] for label, _, _ in contrasts}
    for _ in range(reps):
        sample = rng.integers(0, n, n)
        oob = np.setdiff1d(np.arange(n), np.unique(sample))
        train, test = d.iloc[sample], d.iloc[oob]
        if test.os_event.sum() < 3:
            continue
        c = {}
        for name, terms in models.items():
            model = CoxPHFitter().fit(train[COV5 + terms + ["os_time", "os_event"]], "os_time", "os_event")
            c[name] = concordance_index(test.os_time, -model.predict_partial_hazard(test), test.os_event)
        for label, full, reduced in contrasts:
            deltas[label].append(c[full] - c[reduced])
    return [dict(contrast=label, n=n, events=int(d.os_event.sum()), estimate=float(np.mean(v)), lo=float(np.percentile(v, 2.5)), hi=float(np.percentile(v, 97.5)), resamples=len(v)) for label, v in deltas.items()]


def tcga_sets(tumor, normal):
    flag = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", index_col=0).flag_non_ccrcc_phenotype.astype(bool)
    flagged = flag[flag].index.tolist()
    barcode = [b for b in normal.index if b.startswith(SWAP)]
    if len(barcode) != 1:
        raise ValueError(f"Expected one normal for {SWAP}: {barcode}")
    swapped = tumor.copy()
    swapped.loc[SWAP] = normal.loc[barcode[0]].reindex(tumor.columns).to_numpy()
    sets = {"A all tumors": tumor, "B flagged excluded": tumor.drop(index=flagged), "C TCGA-CW-5591 excluded": tumor.drop(index=SWAP), "D TCGA-CW-5591 uses -11A RNA": swapped,
            "E flagged excluded, TCGA-CW-5591 uses -11A RNA": swapped.drop(index=[p for p in flagged if p != SWAP])}
    return sets, flagged, barcode[0]


def driver_table(flagged, tumor_index):
    raw = pd.read_csv(TCGA / "TCGA-KIRC.somaticmutation_wxs.tsv.gz", sep="\t", low_memory=False)
    raw["patient"] = ["-".join(s.split("-")[:3]) for s in raw["sample"]]
    raw["silent"] = raw.effect.astype(str).str.lower().isin(SILENT_EFFECTS)
    profiled = set(raw.patient) & set(tumor_index)
    rows = []
    for gene in DRIVERS:
        hits = raw[(raw.gene == gene) & ~raw.silent]
        mutated = set(hits.patient)
        a = len([p for p in profiled if p in flagged and p in mutated])
        b = len([p for p in profiled if p in flagged and p not in mutated])
        c = len([p for p in profiled if p not in flagged and p in mutated])
        d = len([p for p in profiled if p not in flagged and p not in mutated])
        oddsratio, p = stats.fisher_exact([[a, b], [c, d]])
        rows.append(dict(gene=gene, flagged_mutated=a, flagged_profiled=a + b, unflagged_mutated=c, unflagged_profiled=c + d, flagged_share=a / max(1, a + b), unflagged_share=c / max(1, c + d), odds_ratio=float(oddsratio), p=float(p)))
    per_patient = raw[~raw.silent].groupby("patient").size()
    swap_calls = raw[raw.patient == SWAP]
    swap = dict(patient=SWAP, samples_in_wxs=sorted(swap_calls["sample"].unique().tolist()), nonsilent_calls=int(per_patient.get(SWAP, 0)), cohort_median_nonsilent_calls=float(per_patient.median()),
                median_dna_vaf=float(swap_calls.dna_vaf.median()) if len(swap_calls) else None, cohort_median_dna_vaf=float(raw.groupby("patient").dna_vaf.median().median()),
                vhl_call=swap_calls.loc[swap_calls.gene == "VHL", ["Amino_Acid_Change", "effect", "dna_vaf"]].to_dict("records"))
    return pd.DataFrame(rows), swap


def main():
    spec = OUT / "SPEC_2026-11-05_S2D.md"
    if sha256(spec) != SPEC_SHA256:
        raise SystemExit("Specification changed; write an amendment instead.")
    tcga, cptac = NI.load_cohort("TCGA"), NI.load_cohort("CPTAC")
    tumor, normal = tcga["tumor_log"].astype(float), tcga["normal_log"].astype(float)
    sets, flagged, swap_barcode = tcga_sets(tumor, normal)
    surv = pd.read_csv(ART / "survival_full_table.csv", index_col=0)
    # H1 inputs.
    cache = np.load(XPS / "input_audit" / "mean_embeddings.npz", allow_pickle=False)
    X_all, patients_all = cache["X"].astype(np.float64), cache["patients"].astype(str)
    oof = pd.read_csv(XPS / "oof_abmil.csv", index_col=0).loc[patients_all]
    predictors = pd.read_csv(OUT_ROOT / "d04_h2_nested" / "ridge_image_predictors_oof.csv", index_col=0)
    ridge = pd.read_csv(OUT_ROOT / "d09_d11_ridge" / "fast_ridge_oof.csv", index_col=0).fast_ridge_ensemble
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
    in_image = {p: p in set(patients_all) for p in [SWAP]}
    flagged_in_image = sorted(set(flagged) & set(patients_all))

    rows = []
    d04_table = oof.rename(columns={"img_pt_identity_no_fbp1": "img_pt", "rna_pt_identity_no_fbp1": "rna_pt"}).join(predictors[["img_grade"]])
    computed_sets = {}
    for name, expression in sets.items():
        pt = mod.module_score(expression, PT)
        frame = surv.reindex(expression.index)[COV5 + ["os_time", "os_event"]].copy()
        frame["pt"] = pt
        rows.append(dict(result="TCGA PT HR, M3 covariates", set=name, **cox_set(frame, "pt", COV5)))
        rows.append(dict(result="TCGA PT HR, no purity", set=name, **cox_set(frame, "pt", COV4)))
        for axis, genes in (("FAO", FAO), ("myeloid inflammation", MYELOID)):
            b = boot_pearson(expression[sorted(set(PT + genes))], PT, genes)
            rows.append(dict(result=f"TCGA PT with {axis}, Pearson", set=name, n=b["n"], events=np.nan, estimate=b["r"], lo=b["lo"], hi=b["hi"]))
        # H1 restricted to retained patients. Patient labels recomputed in this set.
        keep = [p for p in patients_all if p in expression.index]
        y = pt.loc[keep].to_numpy(float)
        sites = oof.loc[keep, "tss"].astype(str).to_numpy()
        for label, values in (("H1 MIL ensemble, restricted", oof.loc[keep, "img_pt_identity_no_fbp1"].to_numpy(float)), ("H1 ridge ensemble, restricted", ridge.loc[keep].to_numpy(float))):
            rho, lo, hi = site_cluster_spearman(y, values, sites)
            rows.append(dict(result=label, set=name, n=len(keep), events=np.nan, estimate=rho, lo=lo, hi=hi))
        # Identical patient sets and labels give identical H1 and delta C, so C, D and E reuse earlier sets when nothing relevant changed.
        signature = (tuple(keep), np.round(y, 8).tobytes())
        if signature in computed_sets:
            for row in computed_sets[signature]:
                rows.append(dict(row, set=name))
            print(name, "H1 refit and delta C identical to", computed_sets[signature][0]["set"], flush=True)
            continue
        stored = []
        positions = np.array([np.flatnonzero(patients_all == p)[0] for p in keep])
        subset_assign = assignments[assignments.patient.isin(keep)]
        splits = splits_from_assignments(np.array(keep), subset_assign)
        groups = subset_assign.drop_duplicates("patient").set_index("patient").loc[keep, "tss"].to_numpy(str)
        folds = FR.build_folds(X_all[positions], splits, groups)
        oof_refit = FR.oof_matrix(folds, y[:, None], 5).mean(0)[:, 0]
        rho, lo, hi = site_cluster_spearman(y, oof_refit, sites)
        refit_row = dict(result="H1 ridge, complete refit in the set", set=name, n=len(keep), events=np.nan, estimate=rho, lo=lo, hi=hi)
        rows.append(refit_row)
        stored.append(refit_row)
        # Nested delta C on the D04 complete cases.
        d = d04_table.loc[keep].copy()
        d["rna_pt"] = y
        d = d[COV5 + ["os_time", "os_event", "rna_pt", "img_pt", "img_grade", "img_purity"]].dropna()
        d = d[d.os_time > 0].copy()
        for column in ("rna_pt", "img_pt", "age", "purity_absolute"):
            d[column] = z(d[column])
        for row in delta_c_set(d):
            contrast = row.pop("contrast")
            row.pop("resamples")
            out = dict(result=f"Delta C, {contrast}", set=name, **row)
            rows.append(out)
            stored.append(out)
        computed_sets[signature] = stored
        print(name, "done", flush=True)

    # CPTAC.
    clin = CE.clinical()
    c_table = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "tumor_table_CPTAC.csv", index_col=0)
    c_flag = c_table.flag_non_ccrcc_phenotype.astype(bool)
    c_flagged = c_flag[c_flag].index.tolist()
    c_expr = cptac["tumor_log"].astype(float)
    firth_rows = []
    for name, expression in (("A all tumors", c_expr), ("B flagged excluded", c_expr.drop(index=[p for p in c_flagged if p in c_expr.index]))):
        frame = clin.reindex(expression.index)[COV4 + ["os_time", "os_event"]].copy()
        frame["pt"] = mod.module_score(expression, PT)
        rows.append(dict(result="CPTAC PT HR, 4 covariates", set=name, **cox_set(frame, "pt", COV4)))
        f = firth_row(frame, "CPTAC", "pt", "PT")
        firth_rows.append(dict(result="CPTAC PT HR, Firth", set=name, n=f["n"], events=f["events"], estimate=f["HR"], lo=f["lo"], hi=f["hi"]))
        for axis, genes in (("FAO", FAO), ("myeloid inflammation", MYELOID)):
            present = sorted(set([g for g in PT + genes if g in expression.columns]))
            b = boot_pearson(expression[present], PT, genes)
            rows.append(dict(result=f"CPTAC PT with {axis}, Pearson", set=name, n=b["n"], events=np.nan, estimate=b["r"], lo=b["lo"], hi=b["hi"]))
    rows += firth_rows
    results = pd.DataFrame(rows)

    # Reading rule, against set A of the same result.
    reads = []
    for result, part in results.groupby("result", sort=False):
        reference = part[part.set == "A all tumors"].iloc[0]
        null = 1.0 if "HR" in result else 0.0
        ref_excludes = not (reference.lo <= null <= reference.hi)
        for _, row in part.iterrows():
            excludes = not (row.lo <= null <= row.hi)
            inside = bool(reference.lo <= row.estimate <= reference.hi)
            reads.append(dict(result=result, set=row.set, inside_reference_interval=inside, null_status_changed=bool(excludes != ref_excludes), read="reference" if row.set == "A all tumors" else ("robust" if inside and excludes == ref_excludes else "sensitive")))
    reads = pd.DataFrame(reads)
    results = results.merge(reads, on=["result", "set"])
    results.to_csv(OUT / "sensitivity_results.csv", index=False)

    drivers, swap = driver_table(set(flagged), tumor.index)
    drivers.to_csv(OUT / "flag_driver_mutations.csv", index=False)
    swap.update(normal_barcode=swap_barcode, in_h1_image_cohort=in_image[SWAP], flagged_in_image_cohort=len(flagged_in_image), flagged_tcga=len(flagged), flagged_cptac=len(c_flagged), absolute_purity=float(surv.loc[SWAP, "purity_absolute"]) if pd.notna(surv.loc[SWAP, "purity_absolute"]) else None,
                in_m3_cohort=bool(surv.loc[SWAP, COV5 + ["os_time", "os_event"]].notna().all()), os_event=float(surv.loc[SWAP, "os_event"]), os_time=float(surv.loc[SWAP, "os_time"]))
    genes_show = ["CA9", "NDUFA4L2", "UMOD", "ALDOB", "SLC34A1", "LRP2", "AQP2", "SLC12A3"]
    swap["tpm_01A"] = {g: float(2 ** tumor.loc[SWAP, g] - 1) for g in genes_show}
    swap["tpm_11A"] = {g: float(2 ** normal.loc[swap_barcode, g] - 1) for g in genes_show}
    all_scores = mod.module_score(tumor, PT)
    swap["pt_01A_score"] = float(all_scores.loc[SWAP])
    swap["pt_percentile_01A"] = float((all_scores <= all_scores.loc[SWAP]).mean() * 100)
    records = pd.read_csv(OUT_ROOT / "d02b_slide_records" / "patient_slide_table.csv")
    swap["slide_records"] = records[records.patient == SWAP].dropna(axis=1).to_dict("records")
    (OUT / "swap_and_flag_evidence.json").write_text(json.dumps(swap, indent=1, default=str))
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2d_flag_swap.py", SEED,
                 [XPS / "oof_abmil.csv", XPS / "cv_assignments.csv", XPS / "input_audit" / "mean_embeddings.npz", OUT_ROOT / "d04_h2_nested" / "ridge_image_predictors_oof.csv", OUT_ROOT / "d09_d11_ridge" / "fast_ridge_oof.csv", ART / "survival_full_table.csv", OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", OUT_ROOT / "d02a_nephron_index" / "tumor_table_CPTAC.csv", TCGA / "TCGA-KIRC.somaticmutation_wxs.tsv.gz", spec],
                 purpose="Sensitivity of the main results to the phenotype flag and to the possible TCGA-CW-5591 swap. Spec: SPEC_2026-11-05_S2D.md.",
                 notes="MIL was not refit. Set A delta C uses the D04 seed and procedure and is compared with the D04 output in the report.")
    pd.set_option("display.width", 240, "display.max_columns", 40, "display.max_rows", 200, "display.max_colwidth", 56)
    print(results.round(4).to_string()); print(drivers.round(4).to_string()); print(json.dumps(swap, indent=1, default=str))


if __name__ == "__main__":
    main()
