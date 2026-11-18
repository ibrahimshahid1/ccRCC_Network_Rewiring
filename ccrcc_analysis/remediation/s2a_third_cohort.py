"""S2A: third-cohort RNA replication of the PT survival association in E-MTAB-1980. Spec: SPEC_2026-11-05_S2A.md.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2a_third_cohort.py
"""
from __future__ import annotations

import json
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, OUT_ROOT, REPO, outdir, sha256, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter, KaplanMeierFitter  # noqa: E402
from lifelines.statistics import multivariate_logrank_test, proportional_hazard_test  # noqa: E402
from lifelines.utils import concordance_index  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402

import cptac_external as CE  # noqa: E402
import firth_cox as FC  # noqa: E402
import meta_re as MR  # noqa: E402
import modules as mod  # noqa: E402
import nephron_index as NI  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
BOOT = 2000
OUT = outdir("s2a_third_cohort")
EXT = REPO / "data" / "external"
EXPR = EXT / "emtab1980_2026-11-05" / "ccRCC_exp_log_quantile_normalized.txt"
COMMENTS = EXT / "a_mexp_2183_comments_2026-11-05" / "A-MEXP-2183_comments.txt"
ADF = EXT / "a_mexp_2183_2026-11-05" / "A-MEXP-2183.adf.txt"
CLIN = EXT / "ccrcc_utokyo_2013_cbioportal_2026-11-05"
SUPP = EXT / "sato2013_supp1_2026-11-05" / "sato2013_supplementary_table1.xlsx"
PANGLAO = OUT_ROOT / "d14_pt_definitions" / "raw_enrichr" / "PanglaoDB_Augmented_2021.txt"
SPEC = OUT / "SPEC_2026-11-05_S2A.md"
SPEC_SHA256 = "2efacb550398fc98b0b7ecb0642ee6a64646820f090ab11c14217e20c7d6355b"
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
FAO = list(mod.FATTY_ACID_OXIDATION)
MYELOID = list(mod.MYELOID_INFLAMMATION)
COV = ["age", "sex_male", "grade_high", "stage_high"]


def distal_set():
    for line in PANGLAO.read_text().splitlines():
        parts = line.split("\t")
        if parts[0] == "Distal Tubule Cells":
            return [g.split(",")[0] for g in parts[2:] if g]
    raise KeyError("Distal Tubule Cells")


def stage_high_from_tnm(tnm):
    """0 when T1 or T2, N0 and M0; 1 otherwise. Stage I or II versus III or IV under AJCC 6th and 7th for these strings."""
    text = str(tnm)
    t = text[text.index("T") + 1]
    n = text[text.index("N") + 1]
    m = text[text.index("M") + 1]
    return 0.0 if t in "12" and n == "0" and m == "0" else 1.0


def load_clinical():
    patient = pd.DataFrame(json.loads((CLIN / "clinical_patient.json").read_text())).pivot(index="patientId", columns="clinicalAttributeId", values="value")
    sample = pd.DataFrame(json.loads((CLIN / "clinical_sample.json").read_text())).pivot(index="patientId", columns="clinicalAttributeId", values="value")
    out = pd.DataFrame(index=patient.index)
    out["os_time"] = pd.to_numeric(patient["FOLLOW_UP_TIME_MONTHS"], errors="coerce")
    out["os_event"] = patient["VITAL_STATUS"].map({"LIVING": 0.0, "DECEASED": 1.0})
    out["age"] = pd.to_numeric(patient["AGE"], errors="coerce")
    out["sex_male"] = patient["SEX"].map({"Male": 1.0, "Female": 0.0})
    out["grade_high"] = sample["GRADE"].map({"1": 0.0, "2": 0.0, "3": 1.0, "4": 1.0}).reindex(out.index)
    out["stage_high"] = sample["STAGE_AT_DIAGNOSIS"].map(stage_high_from_tnm).reindex(out.index)
    out["cluster"] = sample["GENE_EXPRESSION_CLUSTER"].reindex(out.index)
    out["tnm"] = sample["STAGE_AT_DIAGNOSIS"].reindex(out.index)
    out["grade_raw"] = sample["GRADE"].reindex(out.index)
    out.index = [i.replace("_", "-") for i in out.index]
    return out


def crosscheck_supplement(clin):
    """cBioPortal against Sato et al. Supplementary Table 1. Cross-check only, as the spec states."""
    raw = pd.read_excel(SUPP, sheet_name=0, header=1).dropna(subset=["sample ID"])
    raw = raw[raw["sample ID"].astype(str).str.match(r"^ccRCC-\d+$")].set_index("sample ID")
    rows = []
    for sample in clin.index:
        if sample not in raw.index:
            rows.append(dict(sample=sample, field="row", cbioportal="present", supplement="absent"))
            continue
        s, c = raw.loc[sample], clin.loc[sample]
        pairs = dict(sex=("M" if c.sex_male == 1 else "F", str(s["Sex"]).strip()), age=(c.age, float(s["Age"])), tnm=(str(c.tnm), str(s["Stage at diagnosis"]).strip()),
                     grade=(str(c.grade_raw), str(s["Fuhrman grade"]).strip()), outcome=("dead" if c.os_event == 1 else "alive", str(s["outcome"]).strip().lower()),
                     months=(c.os_time, float(s["observation period (month)"])), cluster=(str(c.cluster), str(s["gene expression profile"]).strip()))
        for field, (a, b) in pairs.items():
            if field == "cluster" and str(a) == "nan" and b in ("-", "nan"):
                continue
            if a != b:
                rows.append(dict(sample=sample, field=field, cbioportal=a, supplement=b))
    return pd.DataFrame(rows, columns=["sample", "field", "cbioportal", "supplement"]), len(raw)


def collapse_probes(per_probe, samples):
    """Spec rule: among distinct probes of a gene keep the one with the highest mean log2 intensity across tumors; ties go to the
    alphabetically first probe. `per_probe` has one row per probe, a `gene` column, and sample columns. Also returns the mean of probes."""
    means = per_probe[samples].mean(axis=1)
    table = pd.DataFrame(dict(probe=per_probe.index, gene=per_probe.gene.to_numpy(), mean_log2=means.to_numpy(), sd_log2=per_probe[samples].std(axis=1).to_numpy()))
    chosen = table.sort_values(["gene", "mean_log2", "probe"], ascending=[True, False, True]).drop_duplicates("gene")
    best = per_probe.loc[chosen.probe, samples].copy()
    best.index = chosen.gene.to_numpy()
    averaged = per_probe.groupby("gene")[samples].mean()
    return best.T, averaged.T, table, chosen


def load_expression():
    """Genes by tumors on log2. Returns (highest-mean-probe matrix, mean-of-probes matrix, probe table)."""
    frame = pd.read_csv(EXPR, sep="\t", dtype={"REF": str, "SystematicName": str}, encoding="latin-1", low_memory=False)
    samples = [c for c in frame.columns if c.startswith("ccRCC")]
    comments = pd.read_csv(COMMENTS, sep="\t", dtype=str, encoding="latin-1", low_memory=False).dropna(subset=["Comment[AEReporterName]"])
    genes = comments.drop_duplicates("Comment[AEReporterName]").set_index("Comment[AEReporterName]")["Comment[GeneName]"]
    lines = ADF.read_text(encoding="latin-1").split("\n")
    start = next(i for i, line in enumerate(lines) if line.startswith("Block Column"))
    adf = pd.read_csv(ADF, sep="\t", skiprows=start, dtype=str, encoding="latin-1", low_memory=False)
    controls = set(adf.loc[adf["Reporter Group[role]"].astype(str).str.lower() == "control", "Reporter Name"])
    frame = frame[~frame["REF"].isin(controls)].copy()
    per_probe = frame.groupby("REF")[samples].mean()
    per_probe["gene"] = per_probe.index.map(genes)
    per_probe = per_probe.dropna(subset=["gene"])
    per_probe = per_probe[per_probe.gene != per_probe.index]  # unannotated probes carry their own name as the gene name
    best, averaged, table, chosen = collapse_probes(per_probe, samples)
    return best, averaged, table, chosen, len(frame)


def z(series):
    return (series - series.mean()) / series.std(ddof=0)


def analysis_frame(table, score, covariates):
    d = table[[score] + covariates + ["os_time", "os_event"]].dropna()
    d = d[d.os_time > 0].copy()
    d[score] = z(d[score])
    if "age" in d:
        d["age"] = z(d.age)
    return d


def cox_row(frame, cohort, score, label, method="Cox unpenalized", covariates=COV, penalizer=0.0):
    d = analysis_frame(frame, score, covariates)
    model = CoxPHFitter(penalizer=penalizer, l1_ratio=0.0).fit(d, "os_time", "os_event")
    s = model.summary.loc[score]
    row = dict(cohort=cohort, score=label, method=method, n=len(d), events=int(d.os_event.sum()), events_per_parameter=float(d.os_event.sum() / (len(covariates) + 1)),
               log_hr=float(s["coef"]), se=float(s["se(coef)"]), HR=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"])), p=float(s["p"]), c=float(model.concordance_index_))
    if penalizer == 0.0:
        try:
            ph = proportional_hazard_test(model, d, time_transform="rank").summary["p"]
            row["ph_p_score"] = float(ph[score])
            row["ph_min_p"] = float(ph.min())
        except Exception:
            row["ph_p_score"] = np.nan
            row["ph_min_p"] = np.nan
    return row


def firth_row(frame, cohort, score, label, covariates=COV):
    d = analysis_frame(frame, score, covariates)
    beta, lo, hi, _ = FC.profile_interval(d[[score] + covariates].to_numpy(float), d.os_time.to_numpy(float), d.os_event.to_numpy(float), 0)
    return dict(cohort=cohort, score=label, method="Firth penalized, profile likelihood", n=len(d), events=int(d.os_event.sum()), events_per_parameter=float(d.os_event.sum() / (len(covariates) + 1)),
                log_hr=float(beta), se=np.nan, HR=float(np.exp(beta)), lo=float(np.exp(lo)), hi=float(np.exp(hi)))


def boot_pearson(genes_frame, set_a, set_b, seed=SEED, reps=BOOT):
    """Pearson of two module scores, with gene z-scores recomputed inside each patient resample."""
    a, b = [g for g in set_a if g in genes_frame.columns], [g for g in set_b if g in genes_frame.columns]
    A, B = genes_frame[a].to_numpy(float), genes_frame[b].to_numpy(float)
    rng = np.random.default_rng(seed)
    point = float(np.corrcoef(mod.module_score(genes_frame, a), mod.module_score(genes_frame, b))[0, 1])
    values = []
    n = len(A)
    for _ in range(reps):
        i = rng.integers(0, n, n)
        sa, sb = A[i], B[i]
        za = ((sa - sa.mean(0)) / (sa.std(0, ddof=1) + 1e-9)).mean(1)
        zb = ((sb - sb.mean(0)) / (sb.std(0, ddof=1) + 1e-9)).mean(1)
        values.append(np.corrcoef(za, zb)[0, 1])
    lo, hi = np.percentile(values, [2.5, 97.5])
    return dict(r=point, lo=float(lo), hi=float(hi), n=n, genes_a=len(a), genes_b=len(b), reps=reps)


def transported(frame_tcga_cov, frame_tcga_full, target, target_label, seed=SEED, reps=BOOT):
    """Frozen TCGA coefficients applied unchanged. Age is scaled with the TCGA mean and SD; PT is standardized within the target cohort."""
    d = target[["pt"] + COV + ["os_time", "os_event"]].dropna()
    d = d[d.os_time > 0].copy()
    d["pt_z"] = z(d.pt)
    age_mean, age_sd = frame_tcga_cov["age_mean"], frame_tcga_cov["age_sd"]
    d["age_scaled"] = (d.age - age_mean) / age_sd

    def lp(frame, coef):
        base = coef["age"] * frame.age_scaled + coef["sex_male"] * frame.sex_male + coef["grade_high"] * frame.grade_high + coef["stage_high"] * frame.stage_high
        return base + coef.get("pt", 0.0) * frame.pt_z

    clinical, full = frame_tcga_cov["coef"], frame_tcga_full["coef"]
    lp_clinical, lp_full = lp(d, clinical), lp(d, full)
    c_clinical = concordance_index(d.os_time, -lp_clinical, d.os_event)
    c_full = concordance_index(d.os_time, -lp_full, d.os_event)
    rng = np.random.default_rng(seed)
    deltas, n = [], len(d)
    for _ in range(reps):
        i = rng.integers(0, n, n)
        part = d.iloc[i]
        if part.os_event.sum() < 2:
            continue
        deltas.append(concordance_index(part.os_time, -lp(part, full), part.os_event) - concordance_index(part.os_time, -lp(part, clinical), part.os_event))
    slope_frame = pd.DataFrame(dict(lp=lp_full, os_time=d.os_time, os_event=d.os_event))
    slope = CoxPHFitter().fit(slope_frame, "os_time", "os_event").summary.loc["lp"]
    return dict(cohort=target_label, n=n, events=int(d.os_event.sum()), c_clinical_frozen=float(c_clinical), c_full_frozen=float(c_full), delta_c=float(c_full - c_clinical),
                delta_lo=float(np.percentile(deltas, 2.5)), delta_hi=float(np.percentile(deltas, 97.5)), share_positive=float((np.asarray(deltas) > 0).mean()),
                calibration_slope=float(slope["coef"]), slope_lo=float(slope["coef lower 95%"]), slope_hi=float(slope["coef upper 95%"]), reps=len(deltas))


def oob_delta_c(frame, seed=SEED, reps=500):
    d = analysis_frame(frame, "pt", COV)
    rng = np.random.default_rng(seed)
    n = len(d)
    deltas = []
    for _ in range(reps):
        sample = rng.integers(0, n, n)
        oob = np.setdiff1d(np.arange(n), np.unique(sample))
        train, test = d.iloc[sample], d.iloc[oob]
        if test.os_event.sum() < 3 or train.os_event.sum() < 6:
            continue
        try:
            reduced = CoxPHFitter().fit(train[COV + ["os_time", "os_event"]], "os_time", "os_event")
            full = CoxPHFitter().fit(train[["pt"] + COV + ["os_time", "os_event"]], "os_time", "os_event")
            deltas.append(concordance_index(test.os_time, -full.predict_partial_hazard(test), test.os_event) - concordance_index(test.os_time, -reduced.predict_partial_hazard(test), test.os_event))
        except Exception:
            continue
    deltas = np.asarray(deltas, float)
    return dict(n=n, events=int(d.os_event.sum()), resamples=len(deltas), delta_c=float(deltas.mean()), lo=float(np.percentile(deltas, 2.5)), hi=float(np.percentile(deltas, 97.5)), share_positive=float((deltas > 0).mean()))


def random_sets(genes_frame, table, chosen, reps=2000, seed=SEED):
    eligible = chosen.loc[chosen.mean_log2 >= chosen.mean_log2.median(), "gene"]
    eligible = sorted(set(eligible) - set(PT) - set(FAO) - set(mod.PT_IDENTITY))
    zmat = (genes_frame[eligible] - genes_frame[eligible].mean(0)) / (genes_frame[eligible].std(0) + 1e-9)
    d = table[COV + ["os_time", "os_event"]].dropna()
    d = d[d.os_time > 0].copy()
    d["age"] = z(d.age)
    zmat = zmat.loc[d.index].to_numpy(float)
    rng = np.random.default_rng(seed)
    hrs = np.full(reps, np.nan)
    for k in range(reps):
        columns = rng.choice(zmat.shape[1], 10, replace=False)
        frame = d.copy()
        frame["score"] = z(pd.Series(zmat[:, columns].mean(1), index=d.index))
        try:
            hrs[k] = float(np.exp(CoxPHFitter().fit(frame, "os_time", "os_event").params_["score"]))
        except Exception:
            continue
    return hrs, len(eligible)


def main():
    if sha256(SPEC) != SPEC_SHA256:
        raise SystemExit("Specification changed; write an amendment instead.")
    clin = load_clinical()
    best, averaged, probe_table, chosen, n_rows = load_expression()
    discrepancy, supp_rows = crosscheck_supplement(clin)
    discrepancy.to_csv(OUT / "clinical_crosscheck_discrepancies.csv", index=False)
    samples = best.index.tolist()
    clin = clin.reindex(samples)
    pd.DataFrame([dict(field=f, discrepancies=int((discrepancy.field == f).sum())) for f in ("row", "sex", "age", "tnm", "grade", "outcome", "months", "cluster")] + [dict(field="supplement rows", discrepancies=supp_rows)]).to_csv(OUT / "clinical_crosscheck_summary.csv", index=False)

    distal = distal_set()
    nephron = NI.all_frozen_genes()
    measured = pd.DataFrame([dict(set=name, genes=len(g), measured=sum(x in best.columns for x in g), missing=" ".join(x for x in g if x not in best.columns)) for name, g in
                             (("PT", PT), ("distal", distal), ("FAO", FAO), ("myeloid", MYELOID), ("nephron index", nephron))])
    measured.to_csv(OUT / "genes_measured.csv", index=False)
    probe_table[probe_table.gene.isin(PT)].sort_values(["gene", "mean_log2"], ascending=[True, False]).to_csv(OUT / "pt_probes.csv", index=False)

    table = clin.copy()
    table["pt"] = mod.module_score(best, PT)
    table["pt_probe_mean"] = mod.module_score(averaged, PT)
    table["distal"] = mod.module_score(best, distal)
    table["fao"] = mod.module_score(best, FAO)
    table["myeloid"] = mod.module_score(best, MYELOID)
    table["nephron_index"] = mod.module_score(best, nephron)
    table["ca9"], table["ndufa4l2"] = best["CA9"], best["NDUFA4L2"]
    table.to_csv(OUT / "emtab1980_patient_table.csv")

    # Primary and sparse-event sensitivities.
    rows = [cox_row(table, "E-MTAB-1980", "pt", "PT 10 genes")]
    rows.append(firth_row(table, "E-MTAB-1980", "pt", "PT 10 genes"))
    rows += [cox_row(table, "E-MTAB-1980", "pt", "PT 10 genes", method=f"Cox ridge penalizer {p}", penalizer=p) for p in (0.05, 0.2)]
    rows.append(cox_row(table, "E-MTAB-1980", "pt", "PT 10 genes", method="Cox unpenalized, univariate", covariates=[]))
    rows.append(cox_row(table, "E-MTAB-1980", "pt_probe_mean", "PT 10 genes, mean of probes"))
    rows.append(cox_row(table, "E-MTAB-1980", "distal", "Distal comparator"))
    rows.append(firth_row(table, "E-MTAB-1980", "distal", "Distal comparator"))
    rows.append(cox_row(table, "E-MTAB-1980", "distal", "Distal comparator", method="Cox unpenalized, univariate", covariates=[]))

    # Leave one event out.
    d = table[["pt"] + COV + ["os_time", "os_event"]].dropna()
    d = d[d.os_time > 0]
    loo = []
    for patient in d.index[d.os_event == 1]:
        part = d.drop(index=patient).copy()
        part["pt"], part["age"] = z(part.pt), z(part.age)
        loo.append(float(np.exp(CoxPHFitter().fit(part, "os_time", "os_event").params_["pt"])))

    # TCGA and CPTAC, same model form and the same comparator.
    tcga, cptac = NI.load_cohort("TCGA"), NI.load_cohort("CPTAC")
    surv = pd.read_csv(ART / "survival_full_table.csv", index_col=0)
    t = surv[COV + ["os_time", "os_event", "purity_absolute"]].copy()
    t["pt"], t["distal"] = mod.module_score(tcga["tumor_log"], PT).reindex(t.index), mod.module_score(tcga["tumor_log"], [g for g in distal if g in tcga["tumor_log"].columns]).reindex(t.index)
    c = CE.clinical()
    c = c[COV + ["os_time", "os_event"]].copy()
    c["pt"], c["distal"] = mod.module_score(cptac["tumor_log"], PT).reindex(c.index), mod.module_score(cptac["tumor_log"], [g for g in distal if g in cptac["tumor_log"].columns]).reindex(c.index)
    for name, frame in (("TCGA", t), ("CPTAC", c)):
        rows.append(cox_row(frame, name, "pt", "PT 10 genes"))
        rows.append(cox_row(frame, name, "distal", "Distal comparator"))
    results = pd.DataFrame(rows)

    # Joint PT and comparator, each cohort.
    joint_rows = []
    for name, frame in (("E-MTAB-1980", table), ("TCGA", t), ("CPTAC", c)):
        j = frame[["pt", "distal"] + COV + ["os_time", "os_event"]].dropna()
        j = j[j.os_time > 0].copy()
        for column in ("pt", "distal", "age"):
            j[column] = z(j[column])
        s = CoxPHFitter().fit(j, "os_time", "os_event").summary
        for term in ("pt", "distal"):
            joint_rows.append(dict(cohort=name, term=term, n=len(j), events=int(j.os_event.sum()), HR=float(np.exp(s.loc[term, "coef"])), lo=float(np.exp(s.loc[term, "coef lower 95%"])), hi=float(np.exp(s.loc[term, "coef upper 95%"])), r_pt_distal=float(j[["pt", "distal"]].corr().iloc[0, 1])))
    joint = pd.DataFrame(joint_rows)
    joint.to_csv(OUT / "joint_pt_distal.csv", index=False)
    labels = {}
    for name in ("E-MTAB-1980", "TCGA", "CPTAC"):
        p, q = joint[(joint.cohort == name) & (joint.term == "pt")].iloc[0], joint[(joint.cohort == name) & (joint.term == "distal")].iloc[0]
        labels[name] = "specific to PT over the distal set" if (p.hi < 1 or p.lo > 1) and (q.lo <= 1 <= q.hi) else "not separable from the distal set in this cohort"

    # Decision label.
    primary = results[(results.cohort == "E-MTAB-1980") & (results.score == "PT 10 genes") & (results.method == "Cox unpenalized")].iloc[0]
    firth = results[(results.cohort == "E-MTAB-1980") & (results.score == "PT 10 genes") & results.method.str.startswith("Firth")].iloc[0]
    tcga_pt = results[(results.cohort == "TCGA") & (results.score == "PT 10 genes")].iloc[0]
    cptac_pt = results[(results.cohort == "CPTAC") & (results.score == "PT 10 genes")].iloc[0]

    def label(hr, hi):
        return "replicated" if hr < 1 and hi < 1 else ("direction concordant, interval includes 1" if hr < 1 else "not replicated")

    two = MR.q_statistic([primary.log_hr, tcga_pt.log_hr], [primary.se ** 2, tcga_pt.se ** 2])
    decision = dict(spec_sha256=SPEC_SHA256, label_primary=label(primary.HR, primary.hi), label_firth=label(firth.HR, firth.hi), hr=primary.HR, lo=primary.lo, hi=primary.hi, n=int(primary.n), events=int(primary.events),
                    interval_contains_tcga_hr=bool(primary.lo <= tcga_pt.HR <= primary.hi), tcga_hr_same_form=tcga_pt.HR, q_vs_tcga=two[0], q_vs_tcga_p=two[2], loo_hr_min=min(loo), loo_hr_max=max(loo),
                    specificity_joint_labels=labels)

    # Nephron index, same patients.
    idx = table[["pt", "nephron_index"] + COV + ["os_time", "os_event"]].dropna()
    idx = idx[idx.os_time > 0].copy()
    rho = stats.spearmanr(table.pt, table.nephron_index).statistic
    rng = np.random.default_rng(SEED)
    boot = [stats.spearmanr(table.pt.iloc[i], table.nephron_index.iloc[i]).statistic for i in (rng.integers(0, len(table), len(table)) for _ in range(BOOT))]
    for column in ("pt", "nephron_index", "age"):
        idx[column] = z(idx[column])
    base = CoxPHFitter().fit(idx.drop(columns="nephron_index"), "os_time", "os_event").summary.loc["pt"]
    adjusted = CoxPHFitter().fit(idx, "os_time", "os_event").summary.loc["pt"]
    index_row = dict(spearman_pt_index=float(rho), rho_lo=float(np.percentile(boot, 2.5)), rho_hi=float(np.percentile(boot, 97.5)), n_rho=len(table), hr_base=float(np.exp(base["coef"])), hr_adj=float(np.exp(adjusted["coef"])),
                     hr_adj_lo=float(np.exp(adjusted["coef lower 95%"])), hr_adj_hi=float(np.exp(adjusted["coef upper 95%"])), attenuation=float(1 - adjusted["coef"] / base["coef"]), n=len(idx), events=int(idx.os_event.sum()))
    pd.DataFrame([index_row]).to_csv(OUT / "nephron_index_conditional.csv", index=False)

    # PT with FAO and myeloid.
    axis_rows = [dict(axis="FAO", **boot_pearson(best, PT, FAO)), dict(axis="myeloid inflammation", **boot_pearson(best, PT, MYELOID))]
    pd.DataFrame(axis_rows).to_csv(OUT / "pt_axes_emtab.csv", index=False)

    # Frozen TCGA model.
    tt = t[["pt"] + COV + ["os_time", "os_event"]].dropna()
    tt = tt[tt.os_time > 0].copy()
    age_mean, age_sd = float(tt.age.mean()), float(tt.age.std(ddof=0))
    tt["pt"], tt["age"] = z(tt.pt), (tt.age - age_mean) / age_sd
    frozen_clinical = dict(coef=CoxPHFitter().fit(tt.drop(columns="pt"), "os_time", "os_event").params_.to_dict(), age_mean=age_mean, age_sd=age_sd)
    frozen_full = dict(coef=CoxPHFitter().fit(tt, "os_time", "os_event").params_.to_dict())
    (OUT / "frozen_tcga_coefficients.json").write_text(json.dumps(dict(clinical=frozen_clinical, with_pt=frozen_full), indent=1))
    pd.DataFrame([transported(frozen_clinical, frozen_full, table, "E-MTAB-1980"), transported(frozen_clinical, frozen_full, c, "CPTAC")]).to_csv(OUT / "frozen_tcga_model_transport.csv", index=False)

    oob = oob_delta_c(table)
    pd.DataFrame([oob]).to_csv(OUT / "oob_delta_c_emtab.csv", index=False)

    # Random gene sets.
    hrs, n_eligible = random_sets(best, table, chosen)
    finite = hrs[np.isfinite(hrs)]
    random_summary = dict(reps=int(finite.size), eligible_genes=n_eligible, median_hr=float(np.median(finite)), q025=float(np.percentile(finite, 2.5)), q975=float(np.percentile(finite, 97.5)),
                          pt_hr=primary.HR, pt_percentile=float((finite <= primary.HR).mean() * 100), comparator_percentile=float((finite <= results[(results.cohort == "E-MTAB-1980") & (results.score == "Distal comparator") & (results.method == "Cox unpenalized")].HR.iloc[0]).mean() * 100))
    random_summary["pt_specific_against_random"] = bool(random_summary["pt_percentile"] < 2.5)
    np.save(OUT / "random_set_hr.npy", hrs)
    (OUT / "random_set_summary.json").write_text(json.dumps(random_summary, indent=1))

    # Flag, cluster, Kaplan-Meier.
    flagged = (table.ca9 < table.ca9.quantile(0.10)) & (table.ndufa4l2 < table.ndufa4l2.quantile(0.10))
    flag_rows = [dict(subset="all", **{k: cox_row(table, "E-MTAB-1980", "pt", "PT")[k] for k in ("n", "events", "HR", "lo", "hi")}),
                 dict(subset=f"excluding {int(flagged.sum())} tumors in the lowest decile of both CA9 and NDUFA4L2", **{k: cox_row(table[~flagged], "E-MTAB-1980", "pt", "PT")[k] for k in ("n", "events", "HR", "lo", "hi")})]
    pd.DataFrame(flag_rows).to_csv(OUT / "flag_rate_matched.csv", index=False)
    labelled = table.dropna(subset=["cluster"])
    auc = float(roc_auc_score(labelled.cluster == "ccA", labelled.pt))
    km = table[["pt", "os_time", "os_event"]].dropna()
    km = km[km.os_time > 0].copy()
    km["tertile"] = pd.qcut(km.pt, 3, labels=["low", "middle", "high"])
    logrank = multivariate_logrank_test(km.os_time, km.tertile, km.os_event)
    km.to_csv(OUT / "km_table.csv")
    descriptive = dict(auc_pt_ccA=auc, n_auc=len(labelled), ccA=int((labelled.cluster == "ccA").sum()), ccB=int((labelled.cluster == "ccB").sum()), logrank_p_tertiles=float(logrank.p_value), km_n=len(km), km_events=int(km.os_event.sum()),
                       median_followup_alive_months=float(km.loc[km.os_event == 0, "os_time"].median()),
                       deaths_in_table=int(clin.os_event.sum()), grade_undetermined=int(clin.grade_high.isna().sum()), stage_high_share=float(clin.stage_high.mean()), grade_high_share=float(clin.grade_high.mean()))
    (OUT / "descriptive.json").write_text(json.dumps(descriptive, indent=1))

    # Pooled, exploratory.
    pool_rows = []
    for score in ("PT 10 genes", "Distal comparator"):
        part = results[(results.score == score) & (results.method == "Cox unpenalized") & results.cohort.isin(["E-MTAB-1980", "TCGA", "CPTAC"])]
        y, v = part.log_hr.to_numpy(), (part.se.to_numpy()) ** 2
        for method in ("REML", "DL", "FE"):
            r = MR.random_effects(y, v, method=method)
            pool_rows.append(dict(score=score, method=method, k=r["k"], HR=float(np.exp(r["mu"])), lo_wald=float(np.exp(r["ci_wald"][0])), hi_wald=float(np.exp(r["ci_wald"][1])), lo_hk=float(np.exp(r["ci_hk"][0])), hi_hk=float(np.exp(r["ci_hk"][1])),
                                  tau2=r["tau2"], tau2_lo=r["tau2_ci"][0], tau2_hi=r["tau2_ci"][1], I2=r["I2"], Q=r["Q"], Q_p=r["Q_p"], pi_lo=float(np.exp(r["pi"][0])), pi_hi=float(np.exp(r["pi"][1])), cohorts=" ".join(part.cohort), weights=" ".join(f"{w:.3f}" for w in r["weights"])))
    pooled = pd.DataFrame(pool_rows)
    pooled.to_csv(OUT / "pooled_exploratory.csv", index=False)
    results.to_csv(OUT / "survival_estimates.csv", index=False)
    (OUT / "decision.json").write_text(json.dumps(decision, indent=1))
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2a_third_cohort.py", SEED,
                 [EXPR, COMMENTS, ADF, CLIN / "clinical_patient.json", CLIN / "clinical_sample.json", SUPP, PANGLAO, ART / "survival_full_table.csv", REPO / "ccrcc_data" / "cptac_ccrcc" / "clinical.csv", SPEC],
                 purpose="Third-cohort replication of the PT survival association. Spec: SPEC_2026-11-05_S2A.md.",
                 notes="Receipts with URL, SHA-256, byte count and date are RECEIPT.csv in each data/external directory. Rows in the expression file: " + str(n_rows) + " after control removal.")
    pd.set_option("display.width", 240, "display.max_columns", 40, "display.max_colwidth", 44)
    print(measured.to_string()); print(pd.read_csv(OUT / "clinical_crosscheck_summary.csv").to_string()); print(discrepancy.head(20).to_string())
    print(results.drop(columns=["log_hr"]).round(3).to_string()); print(joint.round(3).to_string()); print(json.dumps(decision, indent=1))
    print(index_row); print(axis_rows); print(pd.read_csv(OUT / "frozen_tcga_model_transport.csv").round(3).to_string()); print(oob); print(random_summary); print(flag_rows); print(descriptive); print(pooled.round(3).to_string())


if __name__ == "__main__":
    main()
