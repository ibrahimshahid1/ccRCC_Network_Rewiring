"""S3 Part G: PT + score + PT x score, stage stratified, nested delta C, random reference. Spec: SPEC_2026-11-05_S3.md.
Reading rule only; it does not enter the verdict. Checkpoints per cohort and score; a rerun resumes.
    OMP_NUM_THREADS=1 .venv/bin/python -I ccrcc_analysis/remediation/s3e_survival.py --workers 4
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import warnings
from multiprocessing import get_context
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import s3_common as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from lifelines.statistics import proportional_hazard_test  # noqa: E402
from scipy import stats  # noqa: E402

import firth_cox as FC  # noqa: E402
import modules as mod  # noqa: E402
from common import ART, OUT_ROOT, write_readme  # noqa: E402

warnings.filterwarnings("ignore")
OUT = C.OUT / "g_survival"
OUT.mkdir(parents=True, exist_ok=True)
SETS_DIR = C.OUT / "c_immune"
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
BOOT_DC = 500
N_RANDOM = {"TCGA": 1000, "CPTAC": 500, "E-MTAB-1980": 500}
COV = {"TCGA": ["age", "sex_male", "grade_high", "purity_absolute"], "CPTAC": ["age", "sex_male", "grade_high"], "E-MTAB-1980": ["age", "sex_male", "grade_high"]}
T, E, STRATA = "os_time", "os_event", "stage_high"


def z(values):
    values = np.asarray(values, float)
    return (values - values.mean()) / values.std(ddof=0)


def frame_for(cohort, score_values, pt):
    covariates = COV[cohort.name]
    d = cohort.cov[covariates + [STRATA, T, E]].copy()
    d["pt"] = pt
    d["score"] = score_values
    d = d.dropna()
    d = d[d[T] > 0].copy()
    for column in ["pt", "score", "age"] + (["purity_absolute"] if "purity_absolute" in covariates else []):
        d[column] = z(d[column])
    d["pt_x_score"] = d.pt * d.score
    return d, covariates


def fit(d, columns, strata=STRATA):
    return CoxPHFitter().fit(d[columns + [T, E, strata]], T, E, strata=[strata])


def stratified_c(frame, risk, strata_column=STRATA):
    """Concordance within strata: pairs are comparable only inside a stratum. Ties in risk count one half."""
    correct, tied, pairs = 0.0, 0.0, 0.0
    times, events, strata = frame[T].to_numpy(float), frame[E].to_numpy(float), frame[strata_column].to_numpy()
    for level in np.unique(strata):
        mask = strata == level
        t, e, r = times[mask], events[mask], risk[mask]
        for i in np.flatnonzero(e == 1):
            later = t > t[i]
            same_time_censored = (t == t[i]) & (e == 0)
            comparable = later | same_time_censored
            pairs += comparable.sum()
            correct += (r[i] > r[comparable]).sum()
            tied += (r[i] == r[comparable]).sum()
    return (correct + 0.5 * tied) / pairs if pairs else np.nan


def spline_columns(d, column):
    x = d[column].to_numpy(float)
    knots = C.rcs_knots(x)
    basis = C.rcs_basis(x, knots)[:, 1:]
    names = [f"{column}_s{j}" for j in range(basis.shape[1])]
    out = d.copy()
    for j, name in enumerate(names):
        out[name] = basis[:, j]
    return out, names


def nonlinearity(d, covariates):
    """LR test of RCS against linear for the score and for PT, in M2. Spec: splines enter only if P below 0.01."""
    base = fit(d, covariates + ["pt", "score"])
    out = {}
    for column in ("score", "pt"):
        extended, names = spline_columns(d, column)
        model = fit(extended, covariates + ["pt", "score"] + names)
        lr = 2 * (model.log_likelihood_ - base.log_likelihood_)
        out[column] = float(stats.chi2.sf(max(lr, 0), len(names)))
    return out


def models_for(d, covariates, use_spline):
    """Columns of M0 to M3. Spline columns are added to M1 and later when justified."""
    frame = d
    extra_pt, extra_score = [], []
    if use_spline["pt"]:
        frame, extra_pt = spline_columns(frame, "pt")
    if use_spline["score"]:
        frame, extra_score = spline_columns(frame, "score")
    m0 = list(covariates)
    m1 = m0 + ["pt"] + extra_pt
    m2 = m1 + ["score"] + extra_score
    m3 = m2 + ["pt_x_score"]
    return frame, dict(M0=m0, M1=m1, M2=m2, M3=m3)


def delta_c(d, columns, seed, reps=BOOT_DC):
    rng = np.random.default_rng(seed)
    n = len(d)
    records = {k: [] for k in ("M1-M0", "M2-M1", "M3-M2")}
    for _ in range(reps):
        sample = rng.integers(0, n, n)
        oob = np.setdiff1d(np.arange(n), np.unique(sample))
        train, test = d.iloc[sample], d.iloc[oob]
        if test[E].sum() < 3:
            continue
        c = {}
        try:
            for name, terms in columns.items():
                model = fit(train, terms)
                c[name] = stratified_c(test, model.predict_partial_hazard(test[terms + [STRATA]]).to_numpy(float))
        except Exception:  # a resample with no variation in a stratum
            continue
        records["M1-M0"].append(c["M1"] - c["M0"])
        records["M2-M1"].append(c["M2"] - c["M1"])
        records["M3-M2"].append(c["M3"] - c["M2"])
    return {k: dict(estimate=float(np.mean(v)), lo=float(np.percentile(v, 2.5)), hi=float(np.percentile(v, 97.5)), resamples=len(v)) for k, v in records.items()}


def random_hr(cohort, sets_index, pool, pt, covariates):
    values = []
    for s in sets_index:
        d, _ = frame_for(cohort, pool.score(s), pt)
        try:
            values.append(float(fit(d, covariates + ["pt", "score"]).params_["score"]))
        except Exception:
            values.append(np.nan)
    return np.array(values)


def task(args):
    cohort_name, name, seed = args
    path = OUT / f"survival_{cohort_name}_{name}.json"
    if path.exists():
        return json.loads(path.read_text())
    cohort = COHORTS[cohort_name]
    sets, _ = C.gene_sets()
    expr = cohort.expr
    pt, _ = C.module(expr, PT)
    values, used = C.score(expr, sets[name], cohort.floor)
    d, covariates = frame_for(cohort, values, pt)
    out = dict(cohort=cohort_name, score=name, n=len(d), events=int(d[E].sum()), covariates=covariates, genes_used=len(used), parameters_m2=len(covariates) + 2, deaths_per_parameter_m2=float(d[E].sum() / (len(covariates) + 2)))
    p_nl = nonlinearity(d, covariates)
    use_spline = {k: v < 0.01 for k, v in p_nl.items()}
    out.update(p_nonlinear_score=p_nl["score"], p_nonlinear_pt=p_nl["pt"], spline_score=use_spline["score"], spline_pt=use_spline["pt"])
    # Linear reporting models. Spline columns, when justified, enter the delta C models.
    m1 = fit(d, covariates + ["pt"])
    m2 = fit(d, covariates + ["pt", "score"])
    m3 = fit(d, covariates + ["pt", "score", "pt_x_score"])
    for prefix, model, term in (("pt_m1", m1, "pt"), ("pt_m2", m2, "pt"), ("score_m2", m2, "score"), ("interaction_m3", m3, "pt_x_score")):
        s = model.summary.loc[term]
        out.update({f"{prefix}_hr": float(np.exp(s["coef"])), f"{prefix}_lo": float(np.exp(s["coef lower 95%"])), f"{prefix}_hi": float(np.exp(s["coef upper 95%"])), f"{prefix}_p": float(s["p"])})
    try:
        test = proportional_hazard_test(m2, d[covariates + ["pt", "score", T, E, STRATA]], time_transform="rank").summary
        out.update(ph_p_score=float(test.loc["score", "p"]), ph_p_pt=float(test.loc["pt", "p"]))
    except Exception as exc:
        out.update(ph_note=str(exc)[:120])
    frame, columns = models_for(d, covariates, use_spline)
    out["delta_c"] = delta_c(frame, columns, seed)
    # Firth sensitivity on the score term: stage as a covariate, since the Firth code has no strata.
    if cohort_name != "TCGA":
        names = covariates + [STRATA, "pt", "score"]
        beta, lo, hi, _ = FC.profile_interval(d[["score"] + [c for c in names if c != "score"]].to_numpy(float), d[T].to_numpy(float), d[E].to_numpy(float), 0)
        out.update(firth_hr=float(np.exp(beta)), firth_lo=float(np.exp(lo)), firth_hi=float(np.exp(hi)))
    # 4-level stage strata in TCGA.
    if cohort_name == "TCGA":
        samples = pd.read_csv(ART / "samples.csv")
        samples = samples[samples.sample_type == "tumor"].copy()
        samples["patient"] = [str(b)[:12] for b in samples.barcode]
        stage = samples.drop_duplicates("patient").set_index("patient")["stage"].astype(str).map({"Stage I": 1.0, "Stage II": 2.0, "Stage III": 3.0, "Stage IV": 4.0})
        e = d.copy()
        e["stage4"] = stage.reindex(e.index)
        e = e.dropna(subset=["stage4"])
        model = CoxPHFitter().fit(e[covariates + ["pt", "score", T, E, "stage4"]], T, E, strata=["stage4"])
        s = model.summary.loc["score"]
        out.update(score_m2_stage4_hr=float(np.exp(s["coef"])), score_m2_stage4_lo=float(np.exp(s["coef lower 95%"])), score_m2_stage4_hi=float(np.exp(s["coef upper 95%"])), n_stage4=len(e))
    # Flagged excluded.
    if cohort.flag is not None:
        keep = ~cohort.flag.to_numpy()
        sub = C.S3Cohort(cohort.name, expr.loc[keep], cohort.cov, None, None, None, cohort.floor, cohort.cov_names)
        pt_f, _ = C.module(sub.expr, PT)
        v_f, _ = C.score(sub.expr, sets[name], cohort.floor)
        f, _ = frame_for(sub, v_f, pt_f)
        s = fit(f, covariates + ["pt", "score"]).summary.loc["score"]
        out.update(score_m2_flag_hr=float(np.exp(s["coef"])), score_m2_flag_lo=float(np.exp(s["coef lower 95%"])), score_m2_flag_hi=float(np.exp(s["coef upper 95%"])), n_flag=len(f), events_flag=int(f[E].sum()))
    # R-P reference, using the sets drawn for the immune limb.
    all_declared = sorted({g for v in sets.values() for g in v})
    outcome_genes = sorted(set(mod.MYELOID_INFLAMMATION) | set(mod.IMMUNE) | set(mod.STROMAL) | set(mod.T_EFFECTOR) | set(mod.IMMOTION_MYELOID) | set(mod.JAVELIN26))
    pool = C.Pool(expr, C.pool_genes(cohort, all_declared, outcome_genes))
    stored = C.load_sets(SETS_DIR / f"sets_{cohort_name}_{name}_RP.npz")[:N_RANDOM[cohort_name]]
    random_log_hr = random_hr(cohort, stored, pool, pt, covariates)
    np.save(OUT / f"random_log_hr_{cohort_name}_{name}.npy", random_log_hr)
    observed = float(np.log(out["score_m2_hr"]))
    finite = random_log_hr[np.isfinite(random_log_hr)]
    out.update(RP_sets=len(finite), RP_median_hr=float(np.exp(np.median(finite))), RP_q025_hr=float(np.exp(np.percentile(finite, 2.5))), RP_q975_hr=float(np.exp(np.percentile(finite, 97.5))), percentile_RP=C.percentile_of(observed, finite), beyond_RP=C.beyond(observed, finite))
    path.write_text(json.dumps(out, indent=1))
    print(cohort_name, name, "done", flush=True)
    return out


COHORTS = {}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    C.check_frozen()
    started = time.time()
    COHORTS["TCGA"], COHORTS["CPTAC"], COHORTS["E-MTAB-1980"] = C.load_tcga(), C.load_cptac(), C.load_emtab()
    tasks = [(cohort, name, C.SEED + 60000 + 100 * i + j) for i, cohort in enumerate(COHORTS) for j, name in enumerate(C.SEVEN)]
    with get_context("fork").Pool(min(args.workers, 4)) as pool:
        results = pool.map(task, tasks, chunksize=1)
    rows = []
    for r in results:
        flat = {k: v for k, v in r.items() if k not in ("delta_c", "covariates")}
        for contrast, value in r["delta_c"].items():
            key = contrast.replace("-", "_")
            flat.update({f"dc_{key}": value["estimate"], f"dc_{key}_lo": value["lo"], f"dc_{key}_hi": value["hi"], f"dc_{key}_resamples": value["resamples"]})
        rows.append(flat)
    table = pd.DataFrame(rows)
    table["q_score"], table["q_interaction"] = np.nan, np.nan
    for cohort in table.cohort.unique():
        mask = (table.cohort == cohort).to_numpy()
        joint = np.concatenate([table.loc[mask, "score_m2_p"], table.loc[mask, "interaction_m3_p"]])
        q = C.bh(joint)
        k = mask.sum()
        table.loc[mask, "q_score"] = q[:k]
        table.loc[mask, "q_interaction"] = q[k:]
    table.to_csv(OUT / "survival_scores.csv", index=False)
    reads = []
    for name in C.SEVEN:
        part = table[table.score == name].set_index("cohort")
        t = part.loc["TCGA"]
        adds = bool(t.dc_M2_M1_lo > 0 or t.dc_M2_M1_hi < 0)
        same_side = all(np.sign(np.log(part.loc[c, "score_m2_hr"])) == np.sign(np.log(t.score_m2_hr)) for c in ("CPTAC", "E-MTAB-1980"))
        interaction = bool(t.q_interaction < 0.05 and np.sign(np.log(part.loc["CPTAC", "interaction_m3_hr"])) == np.sign(np.log(t.interaction_m3_hr)))
        reads.append(dict(score=name, adds_discrimination=adds, direction_replicated=same_side, interaction=interaction, specific_beyond_RP=bool(t.beyond_RP)))
    reads = pd.DataFrame(reads)
    reads.to_csv(OUT / "survival_reads.csv", index=False)
    write_readme(OUT, "OMP_NUM_THREADS=1 .venv/bin/python -I ccrcc_analysis/remediation/s3e_survival.py --workers 4", C.SEED,
                 [C.SPEC, C.GENE_SETS, ART / "survival_full_table.csv", ART / "samples.csv", OUT_ROOT / "s2a_third_cohort" / "emtab1980_patient_table.csv"],
                 purpose="Part G of SPEC_2026-11-05_S3.md. Stage stratified Cox with PT, score and PT x score. Reading rule only.",
                 notes="Firth runs with stage as a covariate, because firth_cox.py has no strata. Random reference uses the first sets drawn for the immune limb in c_immune/.")
    pd.set_option("display.width", 240, "display.max_columns", 60, "display.max_rows", 100)
    print(table[["cohort", "score", "n", "events", "score_m2_hr", "score_m2_lo", "score_m2_hi", "q_score", "pt_m1_hr", "pt_m2_hr", "pt_m2_lo", "pt_m2_hi", "interaction_m3_hr", "interaction_m3_lo", "interaction_m3_hi", "q_interaction", "dc_M2_M1", "dc_M2_M1_lo", "dc_M2_M1_hi", "dc_M3_M2", "dc_M3_M2_lo", "dc_M3_M2_hi", "RP_median_hr", "RP_q025_hr", "RP_q975_hr", "percentile_RP", "beyond_RP", "p_nonlinear_score", "p_nonlinear_pt", "ph_p_score"]].round(3).T.to_string())
    print(reads.to_string()); print("total", round(time.time() - started), flush=True)


if __name__ == "__main__":
    main()
