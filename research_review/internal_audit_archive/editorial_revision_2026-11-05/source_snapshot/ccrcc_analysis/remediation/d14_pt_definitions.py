"""D14: PT score provenance. Alternative definitions, gene-wise and sub-score hazard ratios, image recovery.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/d14_pt_definitions.py
"""
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, OUT_ROOT, XPS, outdir, upsert_claims, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from scipy import stats  # noqa: E402

import fast_ridge as FR  # noqa: E402
import modules as mod  # noqa: E402
import nephron_index as NI  # noqa: E402
import cptac_external as CE  # noqa: E402
from cv import splits_from_assignments  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
OUT = outdir("d14_pt_definitions")
SCRIPT = Path(__file__)
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
RETAINED = ["LRP2", "CDHR5", "SLC22A5", "CUBN"]
LOST = ["GATM", "GLYAT", "MIOX", "SLC34A1", "ALDOB", "PCK1"]
ENRICHR = OUT / "raw_enrichr" / "PanglaoDB_Augmented_2021.txt"
TABLE = OUT_ROOT / "d02_scrna_tables" / "pseudobulk_cp10k.npz"
META = OUT_ROOT / "d02_scrna_tables" / "pseudobulk_meta.csv"


def enrichr_set(term):
    for line in ENRICHR.read_text().splitlines():
        parts = line.split("\t")
        if parts[0] == term:
            return [g.split(",")[0] for g in parts[2:] if g]
    raise KeyError(term)


def gse_pt_markers(top=50):
    data = np.load(TABLE, allow_pickle=True)
    genes = np.array([str(g) for g in data["genes"]])
    means = data["mean_cp10k"]
    meta = pd.read_csv(META).set_index("group").loc[[str(g) for g in data["groups"]]].reset_index()
    normal = meta[(meta.dataset == "normal") & (meta.cells >= 20)]
    pt = normal[normal.anno == "PT-A"]
    other = normal[normal.anno != "PT-A"]
    target = means[pt.index].mean(0)
    rest = means[other.index].max(0)
    ratio = (target + 0.05) / (rest + 0.05)
    eligible = (target >= 1.0) & ~np.isin(genes, list(mod.PT_IDENTITY))
    order = np.argsort(-(ratio * eligible))
    return genes[order[:top]].tolist()


def cox(frame, score, covariates):
    d = frame[[score] + covariates + ["os_time", "os_event"]].dropna()
    d = d[d.os_time > 0].copy()
    d[score] = (d[score] - d[score].mean()) / d[score].std(ddof=0)
    m = CoxPHFitter().fit(d, "os_time", "os_event")
    s = m.summary.loc[score]
    return dict(hr=float(np.exp(s["coef"])), lo=float(np.exp(s["coef lower 95%"])), hi=float(np.exp(s["coef upper 95%"])), n=len(d), events=int(d.os_event.sum()), c=float(m.concordance_index_))


def pc1(log_values, genes, sign_ref):
    X = log_values[genes].to_numpy(float)
    X = (X - X.mean(0)) / (X.std(0) + 1e-9)
    u, s, vt = np.linalg.svd(X, full_matrices=False)
    score = pd.Series(u[:, 0] * s[0], index=log_values.index)
    if np.corrcoef(score, sign_ref.reindex(score.index))[0, 1] < 0:
        score = -score
    return score, float(s[0] ** 2 / (s ** 2).sum()), pd.Series(vt[0], index=genes)


def main():
    tcga, cptac = NI.load_cohort("TCGA"), NI.load_cohort("CPTAC")
    tl, cl = tcga["tumor_log"], cptac["tumor_log"]
    surv = pd.read_csv(ART / "survival_full_table.csv", index_col=0)
    clin = CE.clinical()
    t_cov = ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"]
    c_cov = ["age", "sex_male", "grade_high", "stage_high"]
    panglao_pt = [g for g in enrichr_set("Proximal Tubule Cells") if g not in mod.PT_IDENTITY]
    panglao_dt = enrichr_set("Distal Tubule Cells")
    gse_markers = gse_pt_markers()
    sets = {"frozen 10 genes": PT, "full 11 genes": list(mod.PT_IDENTITY), "PanglaoDB PT (excl. repo genes)": panglao_pt, "GSE159115 PT-A top 50 (excl. repo genes)": gse_markers,
            "retained sub-score (post hoc)": RETAINED, "lost sub-score (post hoc)": LOST, "8 genes without ALDOB and SLC34A1 (post hoc)": [g for g in PT if g not in ("ALDOB", "SLC34A1")], "PanglaoDB distal tubule (comparator)": panglao_dt}
    frozen_t, frozen_c = mod.module_score(tl, PT), mod.module_score(cl, PT)
    t_scores, c_scores = {}, {}
    for name, genes in sets.items():
        t_present = [g for g in genes if g in tl.columns]
        c_present = [g for g in genes if g in cl.columns]
        t_scores[name] = mod.module_score(tl, t_present)
        c_scores[name] = mod.module_score(cl, c_present)
    pc_t, var_t, load_t = pc1(tl, PT, frozen_t)
    pc_c, var_c, load_c = pc1(cl, PT, frozen_c)
    t_scores["PC1 of the 10 genes"], c_scores["PC1 of the 10 genes"] = pc_t, pc_c
    within = tl[PT].corr().to_numpy()[np.triu_indices(10, 1)]
    # Image recovery with independent ridge pipelines.
    cache = np.load(XPS / "input_audit" / "mean_embeddings.npz", allow_pickle=False)
    X, patients = cache["X"].astype(np.float64), cache["patients"].astype(str)
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
    groups = assignments.drop_duplicates("patient").set_index("patient").loc[patients, "tss"].to_numpy(str)
    folds = FR.build_folds(X, splits_from_assignments(patients, assignments), groups)
    names = list(t_scores)
    Y = np.column_stack([t_scores[n].loc[patients].to_numpy(float) for n in names])
    oof = FR.oof_matrix(folds, Y, 5).mean(0)
    rows = []
    t_frame = surv[t_cov + ["os_time", "os_event"]].copy()
    c_frame = clin.copy()
    for j, name in enumerate(names):
        t_frame["score"] = t_scores[name].reindex(t_frame.index)
        c_frame["score"] = c_scores[name].reindex(c_frame.index)
        t_res, c_res = cox(t_frame, "score", t_cov), cox(c_frame, "score", c_cov)
        genes_n = len(sets.get(name, PT))
        rows.append(dict(definition=name, genes=genes_n, pearson_with_frozen_tcga=float(np.corrcoef(t_scores[name], frozen_t.reindex(t_scores[name].index))[0, 1]),
                         pearson_with_frozen_cptac=float(np.corrcoef(c_scores[name], frozen_c.reindex(c_scores[name].index))[0, 1]),
                         tcga_hr=t_res["hr"], tcga_lo=t_res["lo"], tcga_hi=t_res["hi"], tcga_n=t_res["n"], tcga_events=t_res["events"], tcga_c=t_res["c"],
                         cptac_hr=c_res["hr"], cptac_lo=c_res["lo"], cptac_hi=c_res["hi"], cptac_n=c_res["n"], cptac_events=c_res["events"],
                         image_rho_ridge=float(stats.spearmanr(Y[:, j], oof[:, j]).statistic)))
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "pt_definitions.csv", index=False)
    gene_rows = []
    for gene in PT + ["FBP1"]:
        t_frame["score"] = tl[gene].reindex(t_frame.index)
        c_frame["score"] = cl[gene].reindex(c_frame.index)
        t_res, c_res = cox(t_frame, "score", t_cov), cox(c_frame, "score", c_cov)
        gene_rows.append(dict(gene=gene, tcga_hr=t_res["hr"], tcga_lo=t_res["lo"], tcga_hi=t_res["hi"], cptac_hr=c_res["hr"], cptac_lo=c_res["lo"], cptac_hi=c_res["hi"],
                              pc1_loading_tcga=float(load_t.get(gene, np.nan)), pc1_loading_cptac=float(load_c.get(gene, np.nan))))
    genes_table = pd.DataFrame(gene_rows)
    genes_table.to_csv(OUT / "pt_gene_wise_hr.csv", index=False)
    # Sub-score correlation and joint model.
    t_frame["retained"] = t_scores["retained sub-score (post hoc)"].reindex(t_frame.index)
    t_frame["lost"] = t_scores["lost sub-score (post hoc)"].reindex(t_frame.index)
    d = t_frame[["retained", "lost"] + t_cov + ["os_time", "os_event"]].dropna()
    d = d[d.os_time > 0].copy()
    for column in ("retained", "lost"):
        d[column] = (d[column] - d[column].mean()) / d[column].std(ddof=0)
    joint = CoxPHFitter().fit(d, "os_time", "os_event").summary
    joint_table = pd.DataFrame({term: dict(hr=float(np.exp(joint.loc[term, "coef"])), lo=float(np.exp(joint.loc[term, "coef lower 95%"])), hi=float(np.exp(joint.loc[term, "coef upper 95%"]))) for term in ("retained", "lost")}).T
    joint_table["pearson_retained_vs_lost"] = float(d[["retained", "lost"]].corr().iloc[0, 1])
    joint_table.to_csv(OUT / "subscore_joint_model.csv")
    summary = dict(mean_within_set_r=float(within.mean()), pc1_var_tcga=var_t, pc1_var_cptac=var_c, panglao_genes_in_tcga=len([g for g in panglao_pt if g in tl.columns]))
    pd.Series(summary).to_csv(OUT / "pt_definition_summary.csv", header=False)
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/d14_pt_definitions.py", SEED,
                 [ENRICHR, OUT / "raw_enrichr" / "Azimuth_Cell_Types_2021.txt", TABLE, META, ART / "survival_full_table.csv"],
                 purpose="PT score sensitivity to definition. Spec: SPEC_2026-11-05_D14.md.",
                 notes="Source: https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=PanglaoDB_Augmented_2021 (153173 bytes, SHA-256 aa104e6a0c2b826fc93d8478ab8af7625dcbd5f10f87bed28a9c0a1f992632fe), retrieved 2026-11-05. MSigDB redirected to a login and was not used.")
    pd.set_option("display.width", 240, "display.max_columns", 30)
    print(table.round(3).to_string())
    print(genes_table.round(3).to_string())
    print(joint_table.round(3).to_string())
    print(summary)


if __name__ == "__main__":
    main()
