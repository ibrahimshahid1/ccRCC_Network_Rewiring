"""D19 module coordination controls, D20 purity handling, D16 continuous two-axis model.
    OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d19_d20_d16.py
"""
from __future__ import annotations

import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, OUT_ROOT, REPO, XPS, outdir, upsert_claims, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.preprocessing import SplineTransformer  # noqa: E402

import modules as mod  # noqa: E402
import sc_raw  # noqa: E402
import sc_reference as SR  # noqa: E402
import scrna_patient_level as SPL  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
SCRIPT = Path(__file__)


def coherence(C, members):
    sub = np.abs(C[np.ix_(members, members)])
    return float(sub[np.triu_indices(len(members), 1)].mean())


def residualize(X, tech):
    tech = (tech - tech.mean(0)) / (tech.std(0) + 1e-9)
    T1 = np.column_stack([np.ones(len(tech)), tech])
    return X - T1 @ np.linalg.lstsq(T1, X, rcond=None)[0]


def d19():
    OUT = outdir("d19_module_coordination")
    annotation = sc_raw.load_annotations()
    keep = ((annotation.dataset == "ccRCC") & (annotation.anno == "Tumor")) | ((annotation.dataset == "normal") & (annotation.anno == "PT-A"))
    counts, aligned, symbols = sc_raw.load_counts(annotation[keep].reset_index(drop=True))
    first = {}
    for i, s in enumerate(symbols):
        first.setdefault(s, i)
    ribo = sc_raw.ribosomal_mask(symbols)
    patient = aligned.patient.to_numpy().astype(str)
    is_m = (aligned.dataset == "ccRCC").to_numpy()
    units = [("malignant", p, is_m & (patient == p)) for p in sorted(set(patient[is_m]))] + \
            [("normal", d, ~is_m & (patient == d)) for d in sorted(set(patient[~is_m])) if ((~is_m) & (patient == d)).sum() >= 100]
    # Panel membership for the original restriction.
    npz = np.load(ART / "scrna_panel.npz", allow_pickle=True)
    panel = set(str(g) for g in npz["genes"][:800])
    norm_full = sc_raw.cp10k(counts)
    detect = np.asarray((counts > 0).mean(axis=0)).ravel()
    module_columns = {}
    for module, genes in SPL.PROGRAMS.items():
        module_columns[module] = {"all": [first[g] for g in genes if g in first and detect[first[g]] >= 0.05],
                                  "panel": [first[g] for g in genes if g in first and g in panel]}
    all_cols = sorted({c for v in module_columns.values() for c in v["all"]})
    position = {c: i for i, c in enumerate(all_cols)}
    rng = np.random.default_rng(SEED)
    # Full-depth, all cells, all expressed module genes.
    log_full = norm_full[:, all_cols].copy()
    log_full.data = np.log1p(log_full.data)
    X_full = log_full.toarray()
    tech_full = np.column_stack([np.log1p(aligned.total_UMI.to_numpy(float)), np.log1p(aligned.no_genes.to_numpy(float)), aligned.pct_MT.to_numpy(float),
                                 np.asarray(np.log1p(norm_full[:, ribo].toarray()).mean(axis=1)).ravel() if False else 0 * aligned.pct_MT.to_numpy(float)])
    ribo_score = np.asarray(sc_raw.cp10k(counts)[:, ribo].sum(axis=1)).ravel() / 1e4
    tech_full[:, 3] = ribo_score
    X_resid = residualize(X_full, tech_full)
    rows = []
    for design, column_kind, reps, depth, cells in (("all cells, full depth", "all", 1, None, None), ("190 cells per unit, thinned to 750 UMI, 30 draws", "all", 30, 750, 190)):
        values = {}
        expr_means = {}
        for rep in range(reps):
            if depth is None:
                X_use = X_resid
                pick_rng = None
            else:
                thinned = sc_raw.thin_counts(counts, depth, rng)
                norm = sc_raw.cp10k(thinned)
                log = norm[:, all_cols].copy()
                log.data = np.log1p(log.data)
                tech = np.column_stack([np.log1p(np.asarray((thinned > 0).sum(axis=1)).ravel()), aligned.pct_MT.to_numpy(float), np.asarray(norm[:, ribo].sum(axis=1)).ravel() / 1e4])
                X_use = residualize(log.toarray(), tech)
            for group, unit, mask in units:
                idx = np.flatnonzero(mask)
                if cells is not None:
                    idx = rng.choice(idx, cells, replace=False)
                C = SR.standardized_corr(X_use[idx])
                for module, members in module_columns.items():
                    cols = [position[c] for c in members["all"]]
                    if len(cols) < 3:
                        continue
                    values.setdefault((module, group, unit), []).append(coherence(C, cols))
        for (module, group, unit), v in values.items():
            rows.append(dict(design=design, module=module, group=group, unit=unit, coordination=float(np.mean(v)), genes=len(module_columns[module]["all"])))
    # Gene-list variants at full depth: the original variance panel, and genes detected in at least 10 percent of both groups.
    detect_m = np.asarray((counts[is_m] > 0).mean(axis=0)).ravel()
    detect_n = np.asarray((counts[~is_m] > 0).mean(axis=0)).ravel()
    variants = {"panel genes only, full depth": lambda m: m["panel"],
                "genes detected in 10 percent of both groups, full depth": None}
    extra_cols = sorted({c for v in module_columns.values() for c in v["panel"]} |
                        {first[g] for genes in SPL.PROGRAMS.values() for g in genes if g in first and detect_m[first[g]] >= 0.10 and detect_n[first[g]] >= 0.10})
    extra_position = {c: i for i, c in enumerate(extra_cols)}
    log_extra = norm_full[:, extra_cols].copy()
    log_extra.data = np.log1p(log_extra.data)
    X_extra = residualize(log_extra.toarray(), tech_full)
    for design, chooser in variants.items():
        for group, unit, mask in units:
            C = SR.standardized_corr(X_extra[mask])
            for module, genes in SPL.PROGRAMS.items():
                if chooser is not None:
                    cols = chooser(module_columns[module])
                else:
                    cols = [first[g] for g in genes if g in first and detect_m[first[g]] >= 0.10 and detect_n[first[g]] >= 0.10]
                cols = [extra_position[c] for c in cols]
                if len(cols) >= 3:
                    rows.append(dict(design=design, module=module, group=group, unit=unit, coordination=coherence(C, cols), genes=len(cols)))
    # Same gene-list variant after thinning and cell matching, panel genes.
    values = {}
    for rep in range(30):
        thinned = sc_raw.thin_counts(counts, 750, rng)
        norm = sc_raw.cp10k(thinned)
        log = norm[:, extra_cols].copy()
        log.data = np.log1p(log.data)
        tech = np.column_stack([np.log1p(np.asarray((thinned > 0).sum(axis=1)).ravel()), aligned.pct_MT.to_numpy(float), np.asarray(norm[:, ribo].sum(axis=1)).ravel() / 1e4])
        X_use = residualize(log.toarray(), tech)
        for group, unit, mask in units:
            idx = rng.choice(np.flatnonzero(mask), 190, replace=False)
            C = SR.standardized_corr(X_use[idx])
            for module, members in module_columns.items():
                cols = [extra_position[c] for c in members["panel"]]
                if len(cols) >= 3:
                    values.setdefault((module, group, unit), []).append((coherence(C, cols), len(cols)))
    for (module, group, unit), v in values.items():
        rows.append(dict(design="panel genes only, 190 cells per unit, thinned to 750 UMI, 30 draws", module=module, group=group, unit=unit,
                         coordination=float(np.mean([x[0] for x in v])), genes=v[0][1]))
    # A milder depth target: thin to 1500 UMI and drop cells below it (SS_2017 normal keeps 259 cells).
    eligible = aligned.total_UMI.to_numpy(float) >= 1500
    values_all, values_panel = {}, {}
    all_extra = sorted(set(extra_cols) | set(all_cols))
    all_position = {c: i for i, c in enumerate(all_extra)}
    for rep in range(30):
        thinned = sc_raw.thin_counts(counts, 1500, rng)
        norm = sc_raw.cp10k(thinned)
        log = norm[:, all_extra].copy()
        log.data = np.log1p(log.data)
        tech = np.column_stack([np.log1p(np.asarray((thinned > 0).sum(axis=1)).ravel()), aligned.pct_MT.to_numpy(float), np.asarray(norm[:, ribo].sum(axis=1)).ravel() / 1e4])
        X_use = residualize(log.toarray()[eligible], tech[eligible])
        full_index = np.cumsum(eligible) - 1
        for group, unit, mask in units:
            idx = full_index[np.flatnonzero(mask & eligible)]
            idx = rng.choice(idx, 190, replace=False)
            C = SR.standardized_corr(X_use[idx])
            for module, members in module_columns.items():
                for store, key in ((values_all, "all"), (values_panel, "panel")):
                    cols = [all_position[c] for c in members[key]]
                    if len(cols) >= 3:
                        store.setdefault((module, group, unit), []).append((coherence(C, cols), len(cols)))
    for store, label in ((values_all, "all expressed genes"), (values_panel, "panel genes only")):
        for (module, group, unit), v in store.items():
            rows.append(dict(design=f"{label}, 190 cells per unit, thinned to 1500 UMI, 30 draws", module=module, group=group, unit=unit,
                             coordination=float(np.mean([x[0] for x in v])), genes=v[0][1]))
    long = pd.DataFrame(rows)
    # Module mean expression per unit (linear CP10K averaged across module genes).
    for group, unit, mask in units:
        idx = np.flatnonzero(mask)
        means = np.asarray(norm_full[idx][:, all_cols].mean(axis=0)).ravel()
        for module, members in module_columns.items():
            if len(members["all"]) >= 3:
                long.loc[(long.module == module) & (long.unit == unit) & (long.group == group), "module_mean_cp10k"] = float(np.mean([means[position[c]] for c in members["all"]]))
    # Exact reproduction of the saved artifact with the saved panel and its residualization (800 genes).
    Xm_p = npz["X_malignant"][:, :800].astype(np.float64)
    Xn_p = npz["X_normal_pt"][:, :800].astype(np.float64)
    T = np.vstack([npz["tech_normal"], npz["tech_malignant"]])
    Tt = np.column_stack([np.log1p(T[:, 0]), np.log1p(T[:, 1]), T[:, 2], T[:, 3]])
    Xr = residualize(np.vstack([Xn_p, Xm_p]), Tt)
    pn, pm = np.array([str(p) for p in npz["patient_normal"]]), np.array([str(p) for p in npz["patient_malignant"]])
    gene_index = {str(g): i for i, g in enumerate(npz["genes"][:800])}
    repro = []
    for module, genes in SPL.PROGRAMS.items():
        members = [gene_index[g] for g in genes if g in gene_index]
        if len(members) < 3:
            continue
        m = [coherence(SR.standardized_corr(Xr[len(Xn_p):][pm == p]), members) for p in sorted(set(pm))]
        n = [coherence(SR.standardized_corr(Xr[:len(Xn_p)][pn == d]), members) for d in sorted(set(pn)) if (pn == d).sum() >= 100]
        repro.append(dict(module=module, genes=len(members), normal_mean=float(np.mean(n)), malignant_mean=float(np.mean(m)), above_all=int((np.array(m) > max(n)).sum()),
                          exact_p=float(stats.mannwhitneyu(m, n, alternative="greater", method="exact").pvalue)))
    pd.DataFrame(repro).to_csv(OUT / "saved_panel_reproduction.csv", index=False)
    print(pd.DataFrame(repro).round(4).to_string())
    long.to_csv(OUT / "unit_coordination.csv", index=False)
    summary = []
    for (design, module), part in long.groupby(["design", "module"]):
        m = part[part.group == "malignant"].coordination.to_numpy()
        n = part[part.group == "normal"].coordination.to_numpy()
        res = stats.mannwhitneyu(m, n, alternative="greater", method="exact")
        paired = {}
        for donor in ("SS_2017", "SS_2022"):
            a, b = part[(part.unit == donor) & (part.group == "malignant")].coordination, part[(part.unit == donor) & (part.group == "normal")].coordination
            paired[donor] = float(a.iloc[0] - b.iloc[0])
        r_mean = np.corrcoef(part.coordination, part.module_mean_cp10k)[0, 1] if part.module_mean_cp10k.notna().all() else np.nan
        summary.append(dict(design=design, module=module, genes=int(part.genes.iloc[0]), normal_mean=float(n.mean()), malignant_mean=float(m.mean()), malignant_above_all_normal=int((m > n.max()).sum()),
                            exact_p_one_sided=float(res.pvalue), p_m_gt_n=float(res.statistic / (len(m) * len(n))), delta_SS_2017=paired["SS_2017"], delta_SS_2022=paired["SS_2022"],
                            pearson_coordination_vs_module_mean=float(r_mean)))
    table = pd.DataFrame(summary)
    table["q_bh_within_design"] = table.groupby("design").exact_p_one_sided.transform(lambda s: SR.bh(s.to_numpy()))
    table.to_csv(OUT / "module_coordination_summary.csv", index=False)
    # Floor: mean absolute correlation under shuffled genes at the same cell count.
    floor = float(np.mean([np.abs(np.corrcoef(rng.normal(size=(190, 30)), rowvar=False)[np.triu_indices(30, 1)]).mean() for _ in range(50)]))
    (OUT / "floor_note.txt").write_text(f"Mean |r| of independent normal genes at 190 cells, 30 genes: {floor:.4f}\n")
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d19_d20_d16.py", SEED,
                 [REPO / "ccrcc_data/scrna/GSE159115/GSE159115_RAW.tar", ART / "scrna_panel.npz"],
                 purpose="Module coordination per unit with all expressed module genes, cell-count matching and depth thinning. Patient is the unit. Descriptive.",
                 notes="SS_2017 and SS_2022 appear in both groups, so the exact test treats two pairs as independent. p floor 1/120.")
    print(table.round(4).to_string())
    print(floor)
    return table


def d20():
    OUT = outdir("d20_purity_models")
    table = pd.read_csv(ART / "survival_full_table.csv", index_col=0)
    frozen = pd.read_csv(XPS.parents[1] / "pt_morphology_labels.csv", index_col=0)
    table["pt"] = frozen.pt_identity_no_fbp1.reindex(table.index)
    tumor = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", index_col=0)
    base = ["age", "sex_male", "grade_high", "stage_high"]
    purity_cols = [c for c in table.columns if c.startswith("purity_")]
    rows = []
    def add(name, frame, terms, strata=None, weights=None):
        cols = ["pt"] + terms + ["os_time", "os_event"] + ([strata] if strata else []) + ([weights] if weights else [])
        d = frame[cols].dropna()
        d = d[d.os_time > 0].copy()
        d["pt"] = (d.pt - d.pt.mean()) / d.pt.std(ddof=0)
        m = CoxPHFitter().fit(d, "os_time", "os_event", strata=[strata] if strata else None, weights_col=weights, robust=bool(weights))
        s = m.summary.loc["pt"]
        rows.append(dict(model=name, n=len(d), events=int(d.os_event.sum()), HR=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"]))))
    add("no purity covariate", table, base)
    add("immune/stromal infiltration score", table, base + ["immune_stromal_infiltration_score"])
    add("ABSOLUTE linear (M3)", table, base + ["purity_absolute"])
    add("no purity, on ABSOLUTE complete cases", table[table.purity_absolute.notna()], base)
    spl = table[table.purity_absolute.notna()].copy()
    basis = SplineTransformer(n_knots=4, degree=3, include_bias=False).fit_transform(spl[["purity_absolute"]])
    u, s_, _ = np.linalg.svd(basis - basis.mean(0), full_matrices=False)
    basis = u[:, s_ > s_.max() * 1e-10]
    terms = []
    for i in range(basis.shape[1]):
        spl[f"sp{i}"] = basis[:, i] * np.sqrt(len(spl))
        terms.append(f"sp{i}")
    add("ABSOLUTE spline", spl, base + terms)
    spl["purity_tertile"] = pd.qcut(spl.purity_absolute, 3, labels=False)
    add("ABSOLUTE tertile strata", spl, base, strata="purity_tertile")
    add("stage strata, ABSOLUTE linear", table, ["age", "sex_male", "grade_high", "purity_absolute"], strata="stage_high")
    # Informative missingness: PT and event rate by ABSOLUTE availability, then inverse-probability weighting.
    miss = table.assign(observed=table.purity_absolute.notna().astype(int))[["observed", "pt", "os_event", "age", "sex_male", "grade_high", "stage_high", "os_time"]].dropna()
    ipw_x = miss[["pt", "age", "sex_male", "grade_high", "stage_high"]].to_numpy(float)
    ipw_x = (ipw_x - ipw_x.mean(0)) / ipw_x.std(0)
    prob = LogisticRegression(C=1e6, max_iter=1000).fit(ipw_x, miss.observed).predict_proba(ipw_x)[:, 1]
    miss["ipw"] = np.where(miss.observed == 1, 1 / prob, np.nan)
    frame = table.join(miss[["ipw"]])
    frame = frame[frame.purity_absolute.notna() & frame.ipw.notna()]
    add("ABSOLUTE linear, inverse-probability weights for missing ABSOLUTE (robust SE)", frame, base + ["purity_absolute"], weights="ipw")
    missing_table = dict(n_total=len(table), n_missing_absolute=int(table.purity_absolute.isna().sum()),
                         pt_missing=float(table.loc[table.purity_absolute.isna(), "pt"].mean()), pt_observed=float(table.loc[table.purity_absolute.notna(), "pt"].mean()),
                         event_rate_missing=float(table.loc[table.purity_absolute.isna(), "os_event"].mean()), event_rate_observed=float(table.loc[table.purity_absolute.notna(), "os_event"].mean()))
    add("no purity, D02 phenotype flag excluded", table.join(tumor[["flag_non_ccrcc_phenotype"]]).query("flag_non_ccrcc_phenotype == False"), base)
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "pt_hr_by_purity_handling.csv", index=False)
    pd.Series(missing_table).to_csv(OUT / "absolute_missingness.csv", header=False)
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d19_d20_d16.py", SEED, [ART / "survival_full_table.csv", XPS.parents[1] / "pt_morphology_labels.csv"],
                 purpose="PT hazard ratio across purity handling and missing-ABSOLUTE weighting.")
    print(out.round(3).to_string())
    print(missing_table)
    return out


def d16():
    OUT = outdir("d16_two_axis")
    expr = mod.build_tcga_cache()
    frozen = pd.read_csv(XPS.parents[1] / "pt_morphology_labels.csv", index_col=0)
    table = frozen.join(pd.read_csv(ART / "survival_full_table.csv", index_col=0)[["purity_absolute"]])
    table = table[table.os_time > 0].dropna(subset=["purity_absolute", "grade_high", "stage_high", "age", "sex_male", "os_event"]).copy()
    for c in ("pt_identity_no_fbp1", "myeloid_inflammation", "vegf_ligand_hypoxia", "emt"):
        table[c] = (table[c] - table[c].mean()) / table[c].std(ddof=0)
    table = table.rename(columns={"pt_identity_no_fbp1": "pt", "myeloid_inflammation": "myeloid", "vegf_ligand_hypoxia": "vegf"})
    cov = ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"]
    rows = []
    def model(label, terms, frame=table):
        d = frame[terms + cov + ["os_time", "os_event"]]
        m = CoxPHFitter().fit(d, "os_time", "os_event")
        for term in terms:
            s = m.summary.loc[term]
            rows.append(dict(model=label, term=term, n=len(d), events=int(d.os_event.sum()), HR=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"])), p=float(s["p"])))
    interact = table.assign(pt_x_myeloid=table.pt * table.myeloid, pt_x_vegf=table.pt * table.vegf)
    model("additive PT, myeloid, VEGF", ["pt", "myeloid", "vegf"])
    model("PT x myeloid and PT x VEGF", ["pt", "myeloid", "vegf", "pt_x_myeloid", "pt_x_vegf"], interact)
    for axis in ("myeloid", "vegf"):
        cells = table.assign(pt_hi=table.pt > table.pt.median(), other_hi=table[axis] > table[axis].median())
        cells["cell"] = np.where(cells.pt_hi, "PThi", "PTlo") + np.where(cells.other_hi, f"_{axis}hi", f"_{axis}lo")
        dummies = pd.get_dummies(cells.cell, dtype=float)
        reference = f"PThi_{axis}lo"
        terms = [c for c in dummies.columns if c != reference]
        frame = pd.concat([cells, dummies[terms]], axis=1)
        model(f"true 2x2, PT by {axis}, reference {reference}", terms, frame)
        rows.append(dict(model=f"true 2x2 counts, PT by {axis}", term=str(cells.cell.value_counts().to_dict()), n=len(cells)))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "two_axis_models.csv", index=False)
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d19_d20_d16.py", SEED, [ART / "survival_full_table.csv", XPS.parents[1] / "pt_morphology_labels.csv"],
                 purpose="Continuous two-axis Cox and a true two-by-two in place of the nested four-state classifier.",
                 notes="All HR are descriptive and unadjusted for multiplicity.")
    print(out.round(3).to_string())
    return out


if __name__ == "__main__":
    steps = sys.argv[1].split(",") if len(sys.argv) > 1 else ["d19", "d20", "d16"]
    for step in steps:
        globals()[step]()
