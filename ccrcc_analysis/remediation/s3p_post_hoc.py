"""S3 post hoc analyses P1 to P8. Amendment: results/remediation_2026-11-05/hypoxia/AMENDMENT_2026-11-05_S3_post_hoc.md.
Everything here is post hoc and changes no label or verdict.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3p_post_hoc.py
"""
from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s3_common as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import fast_ridge as FR  # noqa: E402
import modules as mod  # noqa: E402
import s3c_morphology as MO  # noqa: E402
from common import ART, CPTAC, OUT_ROOT, REPO, XPS, sha256, write_readme  # noqa: E402
from cv import splits_from_assignments  # noqa: E402

OUT = C.OUT / "p_post_hoc"
OUT.mkdir(parents=True, exist_ok=True)
AMENDMENT = C.OUT / "AMENDMENT_2026-11-05_S3_post_hoc.md"
HALLMARK_FILE = REPO / "data" / "external" / "enrichr_hallmark_2026-11-05" / "MSigDB_Hallmark_2020.txt"
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
OUTCOME_GENES = sorted(set(mod.MYELOID_INFLAMMATION) | set(mod.IMMUNE) | set(mod.STROMAL) | set(mod.T_EFFECTOR) | set(mod.IMMOTION_MYELOID) | set(mod.JAVELIN26))


def hallmark_library():
    out = {}
    for line in HALLMARK_FILE.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        out[parts[0]] = sorted({g.split(",")[0] for g in parts[2:] if g})
    return out


class ImageData:
    def __init__(self):
        cache = np.load(XPS / "input_audit" / "mean_embeddings.npz", allow_pickle=False)
        self.X = cache["X"].astype(np.float64)
        self.patients = cache["patients"].astype(str)
        assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
        self.sites = assignments.drop_duplicates("patient").set_index("patient").loc[self.patients, "tss"].to_numpy(str)
        self.splits = splits_from_assignments(self.patients, assignments)
        self.folds = FR.build_folds(self.X, self.splits, self.sites)


def immune_partial(cohort, genes, pt, cov, outcome=mod.MYELOID_INFLAMMATION, extra=None):
    used = [g for g in C.used_genes(cohort.expr, genes, cohort.floor) if g not in set(outcome)]
    if len(used) < 2:
        return np.nan, len(used)
    y = C.module(cohort.expr, outcome)[0]
    x = C.zscore(cohort.expr[used].to_numpy(float)).mean(1)
    keep = np.isfinite(cov).all(1)
    columns = [C.rcs_basis(pt[keep], C.rcs_knots(pt[keep])), cov[keep]]
    if extra is not None:
        columns.append(extra[keep])
    return float(C.partial_r(y[keep], x[keep], C.design(*columns))[0]), len(used)


def p1(tcga, cptac, image, all_declared):
    rows, summary = [], {}
    rng = np.random.default_rng(C.SEED + 70001)
    for cohort in (tcga, cptac):
        log_values = cohort.expr
        tpm = np.power(2.0, log_values.astype(np.float64)) - 1
        totals = tpm.sum(1)
        order = tpm.mean(0).sort_values(ascending=False).index
        top100 = list(order[:100])
        mt = [g for g in tpm.columns if g.startswith("MT-")]
        hb = [g for g in ("HBA1", "HBA2", "HBB") if g in tpm.columns]
        pool = C.pool_genes(cohort, all_declared)
        G = C.zscore(log_values[pool].to_numpy(np.float32)).mean(1).astype(float)
        measures = {"share of TPM in the top 100 genes": (tpm[top100].sum(1) / totals).to_numpy(), "share of TPM in MT- genes": (tpm[mt].sum(1) / totals).to_numpy(), "share of TPM in hemoglobin genes": (tpm[hb].sum(1) / totals).to_numpy(), "genes above TPM 1": (tpm > 1).sum(1).to_numpy(float), "immune module": C.module(log_values, mod.IMMUNE)[0], "stromal module": C.module(log_values, mod.STROMAL)[0], "PT": C.module(log_values, PT)[0]}
        if cohort.name == "TCGA":
            measures["ABSOLUTE purity"] = cohort.cov["purity_absolute"].to_numpy(float)
        for label, values in measures.items():
            keep = np.isfinite(values)
            rows.append(dict(cohort=cohort.name, measure=label, n=int(keep.sum()), spearman_with_G=float(stats.spearmanr(values[keep], G[keep]).statistic)))
        # Compositional test.
        kept = [g for g in tpm.columns if g not in set(top100) and g not in set(mt)]
        renorm = tpm[kept].div(tpm[kept].sum(1), axis=0) * 1e6
        renorm_log = np.log2(renorm + 1)
        pool2 = [g for g in pool if g in renorm_log.columns]
        G2 = C.zscore(renorm_log[pool2].to_numpy(np.float32)).mean(1).astype(float)
        draws = [rng.choice(len(pool2), 50, replace=False) for _ in range(200)]
        Z1 = C.zscore(log_values[pool2].to_numpy(np.float32))
        Z2 = C.zscore(renorm_log[pool2].to_numpy(np.float32))
        coh1 = np.median([C.coherence(Z1[:, d].mean(1), 50) for d in draws])
        coh2 = np.median([C.coherence(Z2[:, d].mean(1), 50) for d in draws])
        summary[cohort.name] = dict(n=len(G), coherence_original=float(coh1), coherence_after_renormalizing=float(coh2), r_G_with_G_renormalized=float(np.corrcoef(G, G2)[0, 1]), r_PT_G=float(np.corrcoef(C.module(log_values, PT)[0], G)[0, 1]), r_PT_G_renormalized=float(np.corrcoef(C.module(log_values, PT)[0], G2)[0, 1]))
        # Variance by site and plate.
        if cohort.name == "TCGA":
            samples = pd.read_csv(ART / "samples.csv")
            samples = samples[samples.sample_type == "tumor"].copy()
            samples["patient"] = [str(b)[:12] for b in samples.barcode]
            samples = samples.drop_duplicates("patient").set_index("patient").reindex(log_values.index)
            # samples.csv and the expression file carry 16-character barcodes, so the RNA plate field is not available locally.
            summary[cohort.name]["rna_plate"] = "not available: local barcodes stop at the 16-character sample field"
            for label, groups in (("TSS", cohort.site),):
                counts = pd.Series(groups).value_counts()
                kept_levels = counts[counts >= 3].index[1:]
                D = C.design(np.column_stack([(groups == s).astype(float) for s in kept_levels]))
                summary[cohort.name][f"r2_G_on_{label}"] = float(1 - C.residual_matrix(G[:, None], D).var() / G.var())
                summary[cohort.name][f"levels_{label}"] = int(len(kept_levels) + 1)
            # Image recoverability of G with the Part D procedure, in the 510 image patients.
            position = pd.Series(np.arange(len(log_values)), index=log_values.index).loc[image.patients].to_numpy()
            pt_i = C.module(log_values.iloc[position], PT)[0]
            G_i = C.zscore(log_values.iloc[position][pool].to_numpy(np.float32)).mean(1).astype(float)
            image_pt = FR.oof_matrix(image.folds, pt_i[:, None], 5).mean(0)[:, 0]
            pred = MO.predict_residuals(image.folds, image.splits, G_i[:, None], pt_i)
            t1, t2 = MO.statistics(G_i, pred[:, 0], pt_i, image_pt)
            summary[cohort.name].update(G_T1=float(t1[0]), G_T2=float(t2[0]))
            direct = FR.oof_matrix(image.folds, G_i[:, None], 5).mean(0)[:, 0]
            summary[cohort.name]["G_direct_recovery_rho"] = float(stats.spearmanr(G_i, direct).statistic)
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "p1_global_factor_correlates.csv", index=False)
    (OUT / "p1_global_factor.json").write_text(json.dumps(summary, indent=1))
    return frame, summary


def p2(tcga, cptac, emtab, image, library, sets):
    data = json.loads(C.GENE_SETS.read_text(encoding="utf-8"))
    exclude = set(data["pt_and_fbp1"]) | set(data["fao"])
    rows = []
    for cohort in (tcga, cptac, emtab):
        pt, _ = C.module(cohort.expr, PT)
        cov = cohort.cov[cohort.cov_names].to_numpy(float)
        for term, genes in library.items():
            r, used = immune_partial(cohort, [g for g in genes if g not in exclude], pt, cov)
            rows.append(dict(cohort=cohort.name, hallmark_set=term, used=used, partial_r_myeloid=r))
    immune_table = pd.DataFrame(rows)
    immune_table["rank_abs"] = immune_table.groupby("cohort").partial_r_myeloid.rank(ascending=False)
    immune_table.to_csv(OUT / "p2_hallmark_immune.csv", index=False)
    position = pd.Series(np.arange(len(tcga.expr)), index=tcga.expr.index).loc[image.patients].to_numpy()
    expr = tcga.expr.iloc[position]
    pt_i = C.module(expr, PT)[0]
    image_pt = FR.oof_matrix(image.folds, pt_i[:, None], 5).mean(0)[:, 0]
    terms, columns = [], []
    for term, genes in library.items():
        used = C.used_genes(expr, [g for g in genes if g not in exclude], tcga.floor)
        if len(used) >= 2:
            terms.append(term)
            columns.append(C.zscore(expr[used].to_numpy(float)).mean(1))
    Y = np.column_stack(columns)
    pred = MO.predict_residuals(image.folds, image.splits, Y, pt_i)
    t1, t2 = MO.statistics(Y, pred, pt_i, image_pt)
    image_table = pd.DataFrame(dict(hallmark_set=terms, T1=t1, T2=t2, r_pt=[float(np.corrcoef(Y[:, j], pt_i)[0, 1]) for j in range(Y.shape[1])]))
    image_table["rank_T2"] = image_table.T2.rank(ascending=False)
    image_table.to_csv(OUT / "p2_hallmark_images.csv", index=False)
    hypoxia_im = immune_table[immune_table.hallmark_set == "Hypoxia"].set_index("cohort").rank_abs.to_dict()
    hypoxia_t2 = float(image_table[image_table.hallmark_set == "Hypoxia"].rank_T2.iloc[0])
    read = dict(n_sets=len(library), immune_rank_hypoxia=hypoxia_im, image_rank_hypoxia=hypoxia_t2, specific_against_curated=bool(hypoxia_im["TCGA"] <= 5 and hypoxia_im["CPTAC"] <= 5 and hypoxia_t2 <= 5))
    (OUT / "p2_read.json").write_text(json.dumps(read, indent=1))
    return immune_table, image_table, read


def score_split(cohort_tcga, cohort_cptac, image, parts, all_declared, seed, label):
    """Each part: partial r with myeloid in both cohorts with R-P, and T1, T2 with R-P in the image patients."""
    rows = []
    rng = np.random.default_rng(seed)
    position = pd.Series(np.arange(len(cohort_tcga.expr)), index=cohort_tcga.expr.index).loc[image.patients].to_numpy()
    expr_i = cohort_tcga.expr.iloc[position]
    tcga_i = cohort_tcga.subset(image.patients)
    pt_i = C.module(expr_i, PT)[0]
    image_pt = FR.oof_matrix(image.folds, pt_i[:, None], 5).mean(0)[:, 0]
    pool_i = C.Pool(expr_i, C.pool_genes(tcga_i, all_declared, OUTCOME_GENES))
    for name, genes in parts.items():
        row = dict(split=label, part=name, genes=len(genes))
        for cohort in (cohort_tcga, cohort_cptac):
            pt, _ = C.module(cohort.expr, PT)
            cov = cohort.cov[cohort.cov_names].to_numpy(float)
            r, used_n = immune_partial(cohort, genes, pt, cov)
            used = [g for g in C.used_genes(cohort.expr, genes, cohort.floor) if g not in set(mod.MYELOID_INFLAMMATION)]
            row[f"{cohort.name}_used"] = used_n
            row[f"{cohort.name}_partial_r"] = r
            if used_n >= 2:
                pool = C.Pool(cohort.expr, C.pool_genes(cohort, all_declared, OUTCOME_GENES))
                values = C.zscore(cohort.expr[used].to_numpy(float)).mean(1)
                S, _, _ = C.matched_pt(pool, pool.target_deciles(cohort.expr, used), pt, float(np.corrcoef(values, pt)[0, 1]), 500, rng)
                keep = np.isfinite(cov).all(1)
                D = C.design(C.rcs_basis(pt[keep], C.rcs_knots(pt[keep])), cov[keep])
                random_partial = C.partial_r(C.module(cohort.expr, mod.MYELOID_INFLAMMATION)[0][keep], pool.scores(S)[keep], D)
                row.update({f"{cohort.name}_RP_median": float(np.median(random_partial)), f"{cohort.name}_RP_q975": float(np.percentile(random_partial, 97.5)), f"{cohort.name}_percentile_RP": C.percentile_of(r, random_partial)})
        used = C.used_genes(expr_i, genes, tcga_i.floor)
        if len(used) >= 2:
            y = C.zscore(expr_i[used].to_numpy(float)).mean(1)
            pred = MO.predict_residuals(image.folds, image.splits, y[:, None], pt_i)
            t1, t2 = MO.statistics(y, pred[:, 0], pt_i, image_pt)
            S, _, _ = C.matched_pt(pool_i, pool_i.target_deciles(expr_i, used), pt_i, float(np.corrcoef(y, pt_i)[0, 1]), 500, rng)
            R1, R2 = MO.run_targets(image.folds, image.splits, pool_i.scores(S), pt_i, image_pt, f"{label} {name}")
            row.update(T1=float(t1[0]), T2=float(t2[0]), RP_median_T2=float(np.nanmedian(R2)), RP_q975_T2=float(np.nanpercentile(R2, 97.5)), percentile_RP_T2=C.percentile_of(t2[0], R2), r_pt_image_set=float(np.corrcoef(y, pt_i)[0, 1]))
        rows.append(row)
    return rows


def cell_source(genes):
    meta = pd.read_csv(OUT_ROOT / "d02_scrna_tables" / "pseudobulk_meta.csv")
    data = np.load(OUT_ROOT / "d02_scrna_tables" / "pseudobulk_cp10k.npz", allow_pickle=False)
    keys = list(data.keys())
    matrix_key = next(k for k in keys if data[k].ndim == 2)
    gene_key = next(k for k in keys if data[k].ndim == 1 and data[k].shape[0] == data[matrix_key].shape[1] and data[k].dtype.kind in "US")
    group_key = next((k for k in keys if data[k].ndim == 1 and data[k].shape[0] == data[matrix_key].shape[0] and data[k].dtype.kind in "US"), None)
    matrix = data[matrix_key]
    symbols = data[gene_key].astype(str)
    groups = data[group_key].astype(str) if group_key else meta.group.to_numpy(str)
    meta = meta.set_index("group").reindex(groups).reset_index()
    classes = {"tumor": r"^Tumor", "myeloid": r"^(Macro|Mono|DC|cDC|pDC|Mast|Neutro)", "lymphoid": r"^(Tcell|NK|B$|Bcell|Plasma)", "endothelial": r"^Endo", "stromal": r"^(Fibro|Peri|vSMC|VSMC|SMC|Mesangial|Myofib|Stroma)"}
    means = {}
    used_rows = []
    for name, pattern in classes.items():
        mask = (meta.dataset == "ccRCC").to_numpy() & meta.anno.astype(str).str.contains(pattern).to_numpy()
        per_patient = pd.DataFrame(matrix[mask], columns=symbols).groupby(meta.patient.to_numpy()[mask]).mean()
        means[name] = per_patient.mean(0)
        used_rows.append(dict(cell_class=name, annotations=" ".join(sorted(meta.anno[mask].unique())), patients=int(per_patient.shape[0])))
    table = pd.DataFrame(means)
    table = table.loc[~table.index.duplicated()]
    table["tumor_share"] = table.tumor / table[list(classes)].sum(1)
    present = [g for g in genes if g in table.index]
    return table.loc[present], pd.DataFrame(used_rows)


def p5(tcga, cptac, image, sets, all_declared):
    rows = []
    position = pd.Series(np.arange(len(tcga.expr)), index=tcga.expr.index).loc[image.patients].to_numpy()
    expr = tcga.expr.iloc[position]
    sub = tcga.subset(image.patients)
    pt = C.module(expr, PT)[0]
    image_pt = FR.oof_matrix(image.folds, pt[:, None], 5).mean(0)[:, 0]
    pool = C.Pool(expr, C.pool_genes(sub, all_declared, OUTCOME_GENES))
    G = C.zscore(expr[C.pool_genes(sub, all_declared)].to_numpy(np.float32)).mean(1).astype(float)
    purity = sub.cov["purity_absolute"].to_numpy(float)
    nephron = sub.nephron.to_numpy(float)
    mask = np.isfinite(purity) & np.isfinite(nephron)
    for name in (C.PRIMARY, "immotion_angio", "hif_target"):
        values, used = C.score(expr, sets[name], sub.floor)
        pred = MO.predict_residuals(image.folds, image.splits, values[:, None], pt)[:, 0]
        S = C.load_sets(C.OUT / "d_morphology" / f"sets_{name}_RP.npz")
        R = pool.scores(S)
        pred_r = MO.predict_residuals(image.folds, image.splits, R, pt)
        imm = C.module(expr, mod.IMMUNE, set(sets[name]))[0]
        stro = C.module(expr, mod.STROMAL, set(sets[name]))[0]
        comp = [pt[mask], image_pt[mask], purity[mask], imm[mask], stro[mask], nephron[mask]]
        t3 = C.partial_spearman(values[mask], pred[mask], comp)[0]
        r3 = C.partial_spearman(R[mask], pred_r[mask], comp)
        tg = C.partial_spearman(values, pred, [pt, image_pt, G])[0]
        rg = C.partial_spearman(R, pred_r, [pt, image_pt, G])
        rows.append(dict(score=name, T3=float(t3), T3_RP_median=float(np.nanmedian(r3)), T3_RP_q975=float(np.nanpercentile(r3, 97.5)), T3_percentile_RP=C.percentile_of(t3, r3), T2_given_G=float(tg), T2_given_G_RP_median=float(np.nanmedian(rg)), T2_given_G_RP_q975=float(np.nanpercentile(rg, 97.5)), T2_given_G_percentile_RP=C.percentile_of(tg, rg)))
    image_table = pd.DataFrame(rows)
    image_table.to_csv(OUT / "p5_image_composition_G.csv", index=False)
    rows = []
    for cohort in (tcga, cptac):
        pt_c = C.module(cohort.expr, PT)[0]
        cov = cohort.cov[cohort.cov_names].to_numpy(float)
        Gc = C.zscore(cohort.expr[C.pool_genes(cohort, all_declared)].to_numpy(np.float32)).mean(1).astype(float)
        pool_c = C.Pool(cohort.expr, C.pool_genes(cohort, all_declared, OUTCOME_GENES))
        S = C.load_sets(C.OUT / "c_immune" / f"sets_{cohort.name}_{C.PRIMARY}_RP.npz")
        keep = np.isfinite(cov).all(1)
        D = C.design(C.rcs_basis(pt_c[keep], C.rcs_knots(pt_c[keep])), cov[keep], Gc[keep])
        y = C.module(cohort.expr, mod.MYELOID_INFLAMMATION)[0][keep]
        used = [g for g in C.used_genes(cohort.expr, sets[C.PRIMARY], cohort.floor) if g not in set(mod.MYELOID_INFLAMMATION)]
        x = C.zscore(cohort.expr[used].to_numpy(float)).mean(1)[keep]
        observed = float(C.partial_r(y, x, D)[0])
        random_partial = C.partial_r(y, pool_c.scores(S)[keep], D)
        rows.append(dict(cohort=cohort.name, partial_r_given_G=observed, RP_median=float(np.median(random_partial)), RP_q025=float(np.percentile(random_partial, 2.5)), RP_q975=float(np.percentile(random_partial, 97.5)), percentile_RP=C.percentile_of(observed, random_partial)))
    immune_table = pd.DataFrame(rows)
    immune_table.to_csv(OUT / "p5_immune_G.csv", index=False)
    return image_table, immune_table


def p6(cohorts, all_declared):
    rng = np.random.default_rng(C.SEED + 70600)
    rows = []
    for cohort in cohorts:
        pt = C.module(cohort.expr, PT)[0]
        pool = C.Pool(cohort.expr, C.pool_genes(cohort, all_declared + ["HIF1A", "EPAS1"]))
        for gene in ("EPAS1", "HIF1A"):
            r = float(np.corrcoef(cohort.expr[gene].to_numpy(float), pt)[0, 1])
            decile = pool.target_deciles(cohort.expr, [gene])
            members = pool.by_decile[int(decile[0])]
            pick = rng.choice(members, 2000, replace=len(members) < 2000)
            random_r = C.corr_columns(pool.Z[:, pick].astype(float), pt)
            rows.append(dict(cohort=cohort.name, gene=gene, r_with_pt=r, random_median=float(np.median(random_r)), random_q025=float(np.percentile(random_r, 2.5)), random_q975=float(np.percentile(random_r, 97.5)), percentile=C.percentile_of(r, random_r), beyond=C.beyond(r, random_r)))
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "p6_single_genes.csv", index=False)
    return table


def p7(tcga, sets, all_declared):
    directory = REPO / "data" / "external" / "cbioportal_hypoxia_2026-11-05"
    G = C.zscore(tcga.expr[C.pool_genes(tcga, all_declared)].to_numpy(np.float32)).mean(1).astype(float)
    D = C.design(G)
    rows = []
    for attribute, name in (("BUFFA", "buffa_metagene"), ("WINTER", "winter_up"), ("RAGNUM", "ragnum32")):
        table = pd.DataFrame(json.loads((directory / f"tcga_pancan_{attribute}_HYPOXIA_SCORE_patient.json").read_text()))
        published = pd.to_numeric(table.set_index("patientId")["value"], errors="coerce")
        values, _ = C.score(tcga.expr, sets[name], tcga.floor)
        residual = C.residual_matrix(values[:, None], D)[:, 0]
        frame = pd.DataFrame(dict(raw=values, residual=residual), index=tcga.expr.index).join(published.rename("published")).dropna()
        rows.append(dict(published=attribute, score=name, n=len(frame), spearman_raw=float(stats.spearmanr(frame.raw, frame.published).statistic), spearman_given_G=float(stats.spearmanr(frame.residual, frame.published).statistic)))
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "p7_published_scores.csv", index=False)
    return table


def p8():
    columns = pd.read_csv(CPTAC / "proteomics.csv", nrows=0).columns
    named = [g for g in ("HIF1A", "EPAS1", "ARNT", "CA9", "VEGFA", "EGLN3", "NDRG1", "LDHA") if g in columns]
    frame = pd.read_csv(CPTAC / "proteomics.csv", usecols=[columns[0]] + named, index_col=0, low_memory=False)
    frame = frame.loc[~frame.index.astype(str).str.endswith(".N") & ~frame.index.astype(str).isin(["Database_ID", "Patient_ID"])].apply(pd.to_numeric, errors="coerce")
    table = pd.DataFrame(dict(gene=named, patients_detected=[int(frame[g].notna().sum()) for g in named], patients=len(frame)))
    table.to_csv(OUT / "p8_protein_detection.csv", index=False)
    return table


def main():
    C.check_frozen()
    started = time.time()
    (OUT / "amendment_sha256.txt").write_text(sha256(AMENDMENT) + "\n")
    sets, _ = C.gene_sets()
    all_declared = sorted({g for v in sets.values() for g in v})
    tcga, cptac, emtab = C.load_tcga(), C.load_cptac(), C.load_emtab()
    image = ImageData()
    library = hallmark_library()
    pd.set_option("display.width", 230, "display.max_columns", 40, "display.max_rows", 200, "display.max_colwidth", 60)
    corr, summary = p1(tcga, cptac, image, all_declared)
    print(corr.round(3).to_string()); print(json.dumps(summary, indent=1), round(time.time() - started), flush=True)
    im, ig, read = p2(tcga, cptac, emtab, image, library, sets)
    for cohort in ("TCGA", "CPTAC", "E-MTAB-1980"):
        print(im[im.cohort == cohort].sort_values("partial_r_myeloid", ascending=False).head(8).round(3).to_string())
    print(ig.sort_values("T2", ascending=False).head(12).round(3).to_string()); print(read, round(time.time() - started), flush=True)
    hypoxia = sets[C.PRIMARY]
    tnf = set(library["TNF-alpha Signaling via NF-kB"])
    parts = {"shared with TNF-alpha NF-kB": [g for g in hypoxia if g in tnf], "remainder": [g for g in hypoxia if g not in tnf]}
    rows = score_split(tcga, cptac, image, parts, all_declared, C.SEED + 70300, "stress overlap")
    table, used = cell_source(sorted(set(hypoxia) | set(sets["hif_target"])))
    table.to_csv(OUT / "p4_cell_source_genes.csv")
    used.to_csv(OUT / "p4_cell_classes.csv", index=False)
    print(used.to_string(), flush=True)
    for name in (C.PRIMARY, "hif_target"):
        present = [g for g in sets[name] if g in table.index]
        parts = {"tumor-dominant": [g for g in present if table.loc[g, "tumor_share"] >= 0.5], "not tumor-dominant": [g for g in present if table.loc[g, "tumor_share"] < 0.5]}
        rows += score_split(tcga, cptac, image, parts, all_declared, C.SEED + 70400 + len(name), f"cell source, {name}")
    split = pd.DataFrame(rows)
    split.to_csv(OUT / "p3_p4_splits.csv", index=False)
    print(split.round(3).T.to_string(), round(time.time() - started), flush=True)
    a, b = p5(tcga, cptac, image, sets, all_declared)
    print(a.round(3).T.to_string()); print(b.round(3).to_string(), flush=True)
    print(p6((tcga, cptac, emtab), all_declared).round(3).to_string()); print(p7(tcga, sets, all_declared).round(3).to_string()); print(p8().to_string(), flush=True)
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3p_post_hoc.py", C.SEED, [AMENDMENT, C.SPEC, C.GENE_SETS, HALLMARK_FILE, XPS / "input_audit" / "mean_embeddings.npz", OUT_ROOT / "d02_scrna_tables" / "pseudobulk_cp10k.npz"],
                 purpose="Post hoc P1 to P8 of AMENDMENT_2026-11-05_S3_post_hoc.md. Changes no label or verdict.")
    print("total", round(time.time() - started), flush=True)


if __name__ == "__main__":
    main()
