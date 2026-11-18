"""S3 Parts E and F: VHL and copy number, necrosis, SPP1 proxy, HIF isoform descriptions, RNA to protein in CPTAC.
Exploratory throughout for Part E. Spec: results/remediation_2026-11-05/hypoxia/SPEC_2026-11-05_S3.md.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3d_pseudohypoxia.py
"""
from __future__ import annotations

import json
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s3_common as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
import statsmodels.api as sm  # noqa: E402

import modules as mod  # noqa: E402
from analyze_mutation_contrast import SILENT_EFFECTS  # noqa: E402
from common import ART, CPTAC, OUT_ROOT, REPO, TCGA, write_readme  # noqa: E402
from cptac_io import load_omic  # noqa: E402

warnings.filterwarnings("ignore")
OUT = C.OUT / "e_pseudohypoxia"
OUT.mkdir(parents=True, exist_ok=True)
EXT = REPO / "data" / "external"
CBIO = EXT / "cbioportal_hypoxia_2026-11-05"
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
BOOT = 2000
N_RP = 1000
N_PROTEIN_RANDOM = 2000


def tcga_alterations(patients):
    raw = pd.read_csv(TCGA / "TCGA-KIRC.somaticmutation_wxs.tsv.gz", sep="\t", low_memory=False)
    raw["patient"] = [s[:12] for s in raw["sample"]]
    raw["silent"] = raw.effect.astype(str).str.lower().isin(SILENT_EFFECTS)
    profiled = set(raw.patient)
    out = pd.DataFrame(index=patients)
    for gene in ("VHL", "PBRM1", "BAP1", "SETD2"):
        hit = set(raw[(raw.gene == gene) & ~raw.silent].patient)
        out[f"{gene}_mut"] = [float(p in hit) if p in profiled else np.nan for p in patients]
    arms = pd.read_csv(EXT / "taylor2018_aneuploidy_2026-11-05" / "PANCAN_ArmCallsAndAneuploidyScore_092817.txt", sep="\t")
    arms = arms[(arms.Type == "KIRC") & (arms["Sample"].str[13:15] == "01")].copy()
    arms["patient"] = arms["Sample"].str[:12]
    arms = arms.drop_duplicates("patient").set_index("patient")
    out["arm_3p_loss"] = (arms["3p"] == -1).astype(float).where(arms["3p"].notna()).reindex(patients)
    out["arm_14q_loss"] = (arms["14 (14q)"] == -1).astype(float).where(arms["14 (14q)"].notna()).reindex(patients)
    out["aneuploidy"] = pd.to_numeric(arms["Aneuploidy Score"], errors="coerce").reindex(patients)
    gistic = pd.read_csv(EXT / "xena_kirc_gistic_2026-11-05" / "TCGA.KIRC.Gistic2_all_thresholded.by_genes.gz", sep="\t", index_col=0)
    gistic = gistic.loc[[g for g in ("HIF1A", "EPAS1", "L2HGDH", "VHL") if g in gistic.index]].T
    gistic = gistic[gistic.index.str[13:15] == "01"]
    gistic["patient"] = gistic.index.str[:12]
    gistic = gistic.drop_duplicates("patient").set_index("patient")
    for gene in gistic.columns:
        out[f"{gene}_cn"] = pd.to_numeric(gistic[gene], errors="coerce").reindex(patients)
        out[f"{gene}_loss"] = (out[f"{gene}_cn"] < 0).astype(float).where(out[f"{gene}_cn"].notna())
    return out


def cptac_alterations(patients):
    samples = pd.DataFrame(json.loads((CBIO / "cptac_samples.json").read_text()))
    tumor_samples = samples[samples.sampleType == "Primary Solid Tumor"]
    tested = set(tumor_samples.patientId)
    muts = pd.DataFrame(json.loads((CBIO / "cptac_mutations.json").read_text()))
    muts["symbol"] = [g["hugoGeneSymbol"] for g in muts.gene]
    muts = muts[~muts.mutationType.isin(["Silent", "Intron", "3'UTR", "5'UTR", "3'Flank", "5'Flank", "RNA", "IGR"])]
    out = pd.DataFrame(index=patients)
    for gene in ("VHL", "PBRM1", "BAP1", "SETD2"):
        hit = set(muts[muts.symbol == gene].patientId)
        out[f"{gene}_mut"] = [float(p in hit) if p in tested else np.nan for p in patients]
    cna = pd.DataFrame(json.loads((CBIO / "cptac_cna.json").read_text()))
    cna["symbol"] = [g["hugoGeneSymbol"] for g in cna.gene]
    # The endpoint omits nothing for the discrete profile with event type ALL, so a sample missing a gene is unprofiled.
    per_patient = cna.groupby(["patientId", "symbol"]).alteration.median().unstack()
    for gene in ("VHL", "HIF1A", "EPAS1", "L2HGDH"):
        out[f"{gene}_cn"] = per_patient[gene].reindex(patients)
        out[f"{gene}_loss"] = (out[f"{gene}_cn"] < 0).astype(float).where(out[f"{gene}_cn"].notna())
    return out


def emtab_alterations(patients):
    muts = pd.DataFrame(json.loads((CBIO / "utokyo_mutations.json").read_text()))
    muts["symbol"] = [g["hugoGeneSymbol"] for g in muts.gene]
    muts["patient"] = muts.patientId.str.replace("_", "-", regex=False)
    muts = muts[~muts.mutationType.isin(["Silent", "Intron", "3'UTR", "5'UTR", "3'Flank", "5'Flank", "RNA", "IGR"])]
    out = pd.DataFrame(index=patients)
    for gene in ("VHL", "PBRM1", "BAP1", "SETD2"):
        hit = set(muts[muts.symbol == gene].patient)
        out[f"{gene}_mut"] = [float(p in hit) for p in patients]
    return out


def coefficient_rows(y, terms, pt, cov, sites):
    """OLS of the standardized score on terms + RCS(PT) + covariates; returns one row per term and the R2 increment from all terms."""
    terms_matrix = np.column_stack(list(terms.values()))
    keep = np.isfinite(terms_matrix).all(1) & np.isfinite(cov).all(1) & np.isfinite(pt) & np.isfinite(y)
    ys = C.zscore(y[keep])
    D = C.design(C.rcs_basis(pt[keep], C.rcs_knots(pt[keep])), cov[keep])
    X = np.column_stack([terms_matrix[keep], D])
    groups = None if sites is None else sites[keep]
    if groups is not None:
        model = sm.OLS(ys, X).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(groups)[0]})
        df = len(np.unique(groups)) - 1
    else:
        model = sm.OLS(ys, X).fit(cov_type="HC3")
        df = len(ys) - X.shape[1]
    base_r2 = 1 - (C.residual_matrix(ys[:, None], D) ** 2).sum() / ((ys - ys.mean()) ** 2).sum()
    full_r2 = 1 - model.ssr / ((ys - ys.mean()) ** 2).sum()
    rows = []
    for j, name in enumerate(terms):
        t = model.params[j] / model.bse[j]
        other = np.delete(terms_matrix[keep], j, axis=1)
        vif = np.nan
        if other.shape[1]:
            r = C.residual_matrix(terms_matrix[keep][:, [j]], np.column_stack([np.ones(keep.sum()), other, D[:, 1:]]))
            vif = float(terms_matrix[keep][:, j].var() / max(1e-12, r.var()))
        rows.append(dict(term=name, n=int(keep.sum()), carriers=int(terms_matrix[keep][:, j].sum()), beta_sd=float(model.params[j]), lo=float(model.params[j] - stats.t.ppf(0.975, df) * model.bse[j]), hi=float(model.params[j] + stats.t.ppf(0.975, df) * model.bse[j]), p=float(2 * stats.t.sf(abs(t), df)), vif=vif))
    for row in rows:
        row["delta_r2_all_terms"] = float(full_r2 - base_r2)
        row["r2_base"] = float(base_r2)
    return rows


def genetics(cohort, alterations, sets, term_names, label):
    rows = []
    pt, _ = C.module(cohort.expr, PT)
    cov = cohort.cov[cohort.cov_names].to_numpy(float)
    for mask_label, mask in (("all tumors", np.ones(len(pt), bool)), ("flagged excluded", ~cohort.flag.to_numpy() if cohort.flag is not None else None)):
        if mask is None:
            continue
        for name in C.SEVEN:
            values, _ = C.score(cohort.expr, sets[name], cohort.floor)
            terms = {t: alterations[t].to_numpy(float)[mask] for t in term_names}
            for row in coefficient_rows(values[mask], terms, pt[mask], cov[mask], cohort.site[mask] if cohort.site is not None else None):
                rows.append(dict(cohort=label, set=mask_label, score=name, **row))
    return rows


def necrosis_tcga(cohort, sets, seed):
    records = pd.read_csv(OUT_ROOT / "d02b_slide_records" / "patient_slide_table.csv", index_col=0)
    necrosis = records["vial_mean_percent_necrosis"].reindex(cohort.expr.index).to_numpy(float)
    return necrosis_rows(cohort, sets, necrosis, "vial mean percent necrosis", seed, rank=True) + necrosis_rows(cohort, sets, (necrosis > 0).astype(float) * np.where(np.isfinite(necrosis), 1, np.nan), "any necrosis", seed + 1, rank=False)


def necrosis_rows(cohort, sets, target, label, seed, rank):
    """Conditional on RCS(PT) and covariates only. No crude value is computed."""
    expr = cohort.expr
    pt, _ = C.module(expr, PT)
    cov = cohort.cov[cohort.cov_names].to_numpy(float)
    keep = np.isfinite(target) & np.isfinite(cov).all(1)
    all_declared = sorted({g for v in sets.values() for g in v})
    pool = C.Pool(expr, C.pool_genes(cohort, all_declared))
    rng = np.random.default_rng(seed)
    rows = []
    D = C.design(C.rcs_basis(pt[keep], C.rcs_knots(pt[keep])), cov[keep])
    y = stats.rankdata(target[keep]) if rank else target[keep]
    for name in C.SEVEN:
        values, used = C.score(expr, sets[name], cohort.floor)
        x = stats.rankdata(values[keep]) if rank else values[keep]
        observed = float(C.partial_r(y, x, D)[0])
        S, _, _ = C.matched_pt(pool, pool.target_deciles(expr, used), pt, float(np.corrcoef(values, pt)[0, 1]), N_RP, rng)
        R = pool.scores(S)[keep]
        random_partial = C.partial_r(y, stats.rankdata(R, axis=0) if rank else R, D)
        draws = np.empty(BOOT)
        boot_rng = np.random.default_rng(seed + 11)
        if cohort.site is not None:
            unique, index = C.cluster_index(cohort.site[keep])
        for b in range(BOOT):
            i = C.cluster_draw(unique, index, boot_rng) if cohort.site is not None else boot_rng.integers(0, keep.sum(), keep.sum())
            pb = pt[keep][i]
            Db = C.design(C.rcs_basis(pb, C.rcs_knots(pb)), cov[keep][i])
            draws[b] = C.partial_r(stats.rankdata(y[i]) if rank else y[i], stats.rankdata(x[i]) if rank else x[i], Db)[0]
        z = 0.5 * np.log((1 + observed) / (1 - observed))
        p = float(2 * stats.norm.sf(abs(z) * np.sqrt(max(1, keep.sum() - D.shape[1] - 3))))
        rows.append(dict(cohort=cohort.name, measure=label, score=name, n=int(keep.sum()), positive=int((target[keep] > 0).sum()), partial_r=observed, lo=float(np.nanpercentile(draws, 2.5)), hi=float(np.nanpercentile(draws, 97.5)), p=p, RP_median=float(np.median(random_partial)), RP_q025=float(np.percentile(random_partial, 2.5)), RP_q975=float(np.percentile(random_partial, 97.5)), percentile_RP=C.percentile_of(observed, random_partial), beyond_RP=C.beyond(observed, random_partial)))
    return rows


def spp1_rows(cohort, sets, seed):
    expr = cohort.expr
    pt, _ = C.module(expr, PT)
    cov = cohort.cov[cohort.cov_names].to_numpy(float)
    proxy_genes = [g for g in ("SPP1", "GPNMB") if g in expr.columns]
    proxy = C.zscore(expr[proxy_genes].to_numpy(float)).mean(1)
    macro = np.column_stack([C.zscore(expr[g].to_numpy(float)) for g in ("CD68", "CD14") if g in expr.columns])
    keep = np.isfinite(cov).all(1)
    all_declared = sorted({g for v in sets.values() for g in v})
    pool = C.Pool(expr, C.pool_genes(cohort, all_declared, ["SPP1", "GPNMB", "CD68", "CD14"]))
    rng = np.random.default_rng(seed)
    rows = []
    for name in C.SEVEN:
        used = [g for g in C.used_genes(expr, sets[name], cohort.floor) if g not in {"SPP1", "GPNMB", "CD68", "CD14"}]
        values = C.zscore(expr[used].to_numpy(float)).mean(1)
        S, _, _ = C.matched_pt(pool, pool.target_deciles(expr, used), pt, float(np.corrcoef(values, pt)[0, 1]), N_RP, rng)
        R = pool.scores(S)[keep]
        for label, extra in (("given PT and covariates", None), ("also given CD68 and CD14", macro)):
            columns = [C.rcs_basis(pt[keep], C.rcs_knots(pt[keep])), cov[keep]]
            if extra is not None:
                columns.append(extra[keep])
            D = C.design(*columns)
            observed = float(C.partial_r(proxy[keep], values[keep], D)[0])
            random_partial = C.partial_r(proxy[keep], R, D)
            rows.append(dict(cohort=cohort.name, score=name, model=label, n=int(keep.sum()), partial_r=observed, RP_median=float(np.median(random_partial)), RP_q025=float(np.percentile(random_partial, 2.5)), RP_q975=float(np.percentile(random_partial, 97.5)), percentile_RP=C.percentile_of(observed, random_partial), beyond_RP=C.beyond(observed, random_partial)))
    return rows


def mrna_copy(cohort, alterations):
    rows = []
    for gene_expr, gene_cn in (("HIF1A", "HIF1A"), ("EPAS1", "EPAS1"), ("L2HGDH", "HIF1A"), ("L2HGDH", "L2HGDH"), ("VHL", "VHL")):
        column = f"{gene_cn}_cn"
        if column not in alterations or gene_expr not in cohort.expr.columns:
            continue
        pair = pd.concat([cohort.expr[gene_expr].rename("e"), alterations[column].rename("c")], axis=1).dropna()
        rows.append(dict(cohort=cohort.name, mrna=gene_expr, copy_number=gene_cn, n=len(pair), spearman=float(stats.spearmanr(pair.e, pair.c).statistic), loss_share=float((pair.c < 0).mean())))
    return rows


def isoform_description(cohort, sets, alterations):
    """Descriptive only: small lists from retrieved text, HIF1A and EPAS1 mRNA."""
    expr = cohort.expr
    pt, _ = C.module(expr, PT)
    columns = {}
    used_counts = {}
    for name in ("hif1_pref", "hif2_pref", "gordan_h2_up", "gordan_h2_down"):
        genes = C.used_genes(expr, sets[name], cohort.floor)
        used_counts[name] = genes
        if genes:
            columns[name] = C.zscore(expr[genes].to_numpy(float)).mean(1)
    if "hif1_pref" in columns and "hif2_pref" in columns:
        columns["hif2_minus_hif1"] = columns["hif2_pref"] - columns["hif1_pref"]
    if "gordan_h2_up" in columns and "gordan_h2_down" in columns:
        columns["gordan_up_minus_down"] = columns["gordan_h2_up"] - columns["gordan_h2_down"]
    for gene in ("HIF1A", "EPAS1"):
        if gene in expr.columns:
            columns[f"{gene}_mrna"] = C.zscore(expr[gene].to_numpy(float))
    rows = []
    hallmark = C.score(expr, sets[C.PRIMARY], cohort.floor)[0]
    for name, values in columns.items():
        row = dict(cohort=cohort.name, measure=name, genes=" ".join(used_counts.get(name, [])), r_pt=float(np.corrcoef(values, pt)[0, 1]), r_hallmark=float(np.corrcoef(values, hallmark)[0, 1]))
        if alterations is not None and "HIF1A_loss" in alterations:
            pair = pd.DataFrame(dict(v=values, c=alterations["HIF1A_loss"].to_numpy(float))).dropna()
            row.update(n_hif1a_loss=int(pair.c.sum()), mean_difference_hif1a_loss=float(pair.v[pair.c == 1].mean() - pair.v[pair.c == 0].mean()), p_hif1a_loss=float(stats.mannwhitneyu(pair.v[pair.c == 1], pair.v[pair.c == 0]).pvalue) if pair.c.sum() and (1 - pair.c).sum() else np.nan)
        rows.append(row)
    pair = pd.concat([expr["HIF1A"].rename("a"), expr["EPAS1"].rename("b")], axis=1) if "HIF1A" in expr and "EPAS1" in expr else None
    if pair is not None:
        rows.append(dict(cohort=cohort.name, measure="HIF1A mRNA with EPAS1 mRNA", genes="", r_pt=float(np.corrcoef(pair.a, pair.b)[0, 1])))
    return rows


def protein_scores(frame, genes):
    present = [g for g in genes if g in frame.columns]
    values = frame[present]
    return ((values - values.mean(0)) / (values.std(0) + 1e-9)).mean(axis=1, skipna=True)


def part_f(cptac, sets):
    rng = np.random.default_rng(C.SEED + 8000)
    wanted = sorted({g for name in C.SEVEN + ["hif1_pref", "hif2_pref"] for g in sets[name]} | set(PT) | set(mod.IMMUNE) | set(mod.STROMAL) | set(mod.MYELOID_INFLAMMATION) | {"CA9", "HIF1A", "EPAS1", "ARNT"})
    columns = pd.read_csv(CPTAC / "proteomics.csv", nrows=0).columns
    protein_all = pd.read_csv(CPTAC / "proteomics.csv", index_col=0, low_memory=False)
    protein_all = protein_all.loc[~protein_all.index.astype(str).str.endswith(".N") & ~protein_all.index.astype(str).isin(["Database_ID", "Patient_ID"])]
    protein_all = protein_all.apply(pd.to_numeric, errors="coerce")
    protein_all = protein_all.loc[:, ~protein_all.columns.duplicated()]
    print("protein", protein_all.shape, flush=True)
    rna = cptac.expr
    common_patients = [p for p in rna.index if p in protein_all.index]
    protein = protein_all.loc[common_patients]
    gene_rows = []
    for gene in sorted(set(wanted) & set(protein.columns) & set(rna.columns)):
        pair = pd.concat([protein[gene].rename("p"), rna.loc[common_patients, gene].rename("r")], axis=1).dropna()
        if len(pair) < 10:
            continue
        rho = stats.spearmanr(pair.p, pair.r)
        membership = [name for name in C.SEVEN + ["hif1_pref", "hif2_pref"] if gene in sets[name]]
        gene_rows.append(dict(gene=gene, n=len(pair), spearman=float(rho.statistic), p=float(rho.pvalue), sets=" ".join(membership), patients_detected=int(protein[gene].notna().sum()), named=gene in {"CA9", "HIF1A", "EPAS1"}))
    genes_table = pd.DataFrame(gene_rows)
    genes_table["q"] = C.bh(genes_table.p.to_numpy())
    genes_table.to_csv(OUT / "rna_protein_genes.csv", index=False)
    named_missing = {g: bool(g in protein.columns) for g in ("CA9", "HIF1A", "EPAS1", "ARNT", "VEGFA", "EGLN3")}
    # Random protein sets by size, proteins measured in at least half of patients.
    usable = protein.columns[protein.notna().mean(0) >= 0.5]
    excluded = set(PT) | set(mod.FATTY_ACID_OXIDATION) | {g for name in C.SEVEN for g in sets[name]} | set(mod.IMMUNE) | set(mod.STROMAL)
    pool = [g for g in usable if g not in excluded]
    Zp = ((protein[pool] - protein[pool].mean(0)) / (protein[pool].std(0) + 1e-9)).to_numpy(np.float32)
    Zp = np.nan_to_num(Zp, nan=0.0)  # missing values enter the mean as the gene mean, which is the skipna behavior up to weight
    pt_rna, _ = C.module(rna.loc[common_patients], PT)
    pt_p = protein_scores(protein, PT).to_numpy(float)
    imm_p = protein_scores(protein, mod.IMMUNE).to_numpy(float)
    rows = []
    for name in C.SEVEN:
        present = [g for g in sets[name] if g in protein.columns]
        row = dict(score=name, genes=len(sets[name]), proteins_measured=len(present), n=len(protein))
        if len(present) < 5:
            row["read"] = "fewer than 5 proteins"
            rows.append(row)
            continue
        s_p = protein_scores(protein, present).to_numpy(float)
        used = C.used_genes(rna.loc[common_patients], sets[name], cptac.floor)
        s_r = C.zscore(rna.loc[common_patients, used].to_numpy(float)).mean(1)
        n = len(s_p)
        idx = rng.integers(0, n, (BOOT, n))
        values = np.array([np.corrcoef(s_p[i], s_r[i])[0, 1] for i in idx])
        lo, hi = np.nanpercentile(values, [2.5, 97.5])
        r = float(np.corrcoef(s_p, s_r)[0, 1])
        pt_r = float(np.corrcoef(s_p, pt_p)[0, 1])
        values_pt = np.array([np.corrcoef(s_p[i], pt_p[i])[0, 1] for i in idx])
        lo_pt, hi_pt = np.nanpercentile(values_pt, [2.5, 97.5])
        random_r = np.empty(N_PROTEIN_RANDOM)
        for k in range(N_PROTEIN_RANDOM):
            pick = rng.choice(len(pool), len(present), replace=False)
            random_r[k] = np.corrcoef(Zp[:, pick].mean(1), pt_p)[0, 1]
        # Partial r with the protein immune module given protein PT, without shared genes.
        imm_here = protein_scores(protein, [g for g in mod.IMMUNE if g not in set(present)]).to_numpy(float)
        finite = np.isfinite(s_p) & np.isfinite(pt_p) & np.isfinite(imm_here)
        D = C.design(C.rcs_basis(pt_p[finite], C.rcs_knots(pt_p[finite])))
        partial = float(C.partial_r(s_p[finite], imm_here[finite], D)[0])
        draws = []
        for i in idx[:BOOT]:
            ok = finite[i]
            b = i[ok]
            Db = C.design(C.rcs_basis(pt_p[b], C.rcs_knots(pt_p[b])))
            draws.append(C.partial_r(s_p[b], imm_here[b], Db)[0])
        plo, phi = np.nanpercentile(draws, [2.5, 97.5])
        row.update(r_rna_protein=r, lo=float(lo), hi=float(hi), read="RNA-to-protein replicated" if lo > 0 and r >= 0.40 else "not replicated", r_pt_protein=pt_r, lo_pt=float(lo_pt), hi_pt=float(hi_pt), random_median=float(np.median(random_r)), random_q025=float(np.percentile(random_r, 2.5)), random_q975=float(np.percentile(random_r, 97.5)), percentile_random=C.percentile_of(pt_r, random_r), beyond_random=C.beyond(pt_r, random_r), immune_proteins=sum(g in protein.columns for g in mod.IMMUNE if g not in set(present)), partial_immune_given_pt=partial, partial_lo=float(plo), partial_hi=float(phi))
        rows.append(row)
    result = pd.DataFrame(rows)
    result.to_csv(OUT / "protein_scores.csv", index=False)
    return genes_table, result, named_missing, len(common_patients), len(pool), pt_rna, pt_p


def main():
    C.check_frozen()
    started = time.time()
    sets, _ = C.gene_sets()
    tcga, cptac, emtab = C.load_tcga(), C.load_cptac(), C.load_emtab()
    alt_t = tcga_alterations(tcga.expr.index)
    alt_c = cptac_alterations(cptac.expr.index)
    alt_e = emtab_alterations(emtab.expr.index)
    alt_t.to_csv(OUT / "alterations_TCGA.csv")
    alt_c.to_csv(OUT / "alterations_CPTAC.csv")
    alt_e.to_csv(OUT / "alterations_EMTAB.csv")
    coverage = dict(TCGA=alt_t.notna().sum().to_dict(), TCGA_carriers=alt_t.filter(regex="mut|loss").sum().to_dict(), CPTAC=alt_c.notna().sum().to_dict(), CPTAC_carriers=alt_c.filter(regex="mut|loss").sum().to_dict(), EMTAB_carriers=alt_e.sum().to_dict())
    agreement = pd.concat([alt_t.arm_14q_loss, alt_t.HIF1A_loss], axis=1).dropna()
    coverage["TCGA_14q_HIF1A_agreement"] = float((agreement.arm_14q_loss == agreement.HIF1A_loss).mean())
    print(json.dumps(coverage, indent=1), flush=True)
    rows = genetics(tcga, alt_t, sets, ["VHL_mut", "arm_3p_loss", "arm_14q_loss", "HIF1A_loss"], "TCGA")
    rows += genetics(cptac, alt_c, sets, ["VHL_mut", "VHL_loss", "HIF1A_loss", "L2HGDH_loss"], "CPTAC")
    rows += genetics(emtab, alt_e, sets, ["VHL_mut"], "E-MTAB-1980")
    table = pd.DataFrame(rows)
    table["q"] = np.nan
    for (cohort, label), part in table.groupby(["cohort", "set"]):
        table.loc[part.index, "q"] = C.bh(part.p.to_numpy())
    table.to_csv(OUT / "genetic_terms.csv", index=False)
    print("genetics", round(time.time() - started), flush=True)
    copies = pd.DataFrame(mrna_copy(tcga, alt_t) + mrna_copy(cptac, alt_c))
    copies.to_csv(OUT / "mrna_copy_number.csv", index=False)
    necro = pd.DataFrame(necrosis_tcga(tcga, sets, C.SEED + 8100))
    raw = pd.read_csv(CPTAC / "clinical.csv", low_memory=False).set_index("Patient_ID")
    present = raw["tumor_necrosis"].map({"Present": 1.0, "Not identified": 0.0}).reindex(cptac.expr.index).to_numpy(float)
    necro = pd.concat([necro, pd.DataFrame(necrosis_rows(cptac, sets, present, "tumor necrosis field", C.SEED + 8200, rank=False))], ignore_index=True)
    necro["q"] = np.nan
    for (cohort, label), part in necro.groupby(["cohort", "measure"]):
        necro.loc[part.index, "q"] = C.bh(part.p.to_numpy())
    necro.to_csv(OUT / "necrosis_conditional.csv", index=False)
    print("necrosis", round(time.time() - started), flush=True)
    spp1 = pd.DataFrame(spp1_rows(tcga, sets, C.SEED + 8300) + spp1_rows(cptac, sets, C.SEED + 8400) + spp1_rows(emtab, sets, C.SEED + 8500))
    spp1.to_csv(OUT / "spp1_proxy.csv", index=False)
    iso = pd.DataFrame(isoform_description(tcga, sets, alt_t) + isoform_description(cptac, sets, alt_c) + isoform_description(emtab, sets, None))
    iso.to_csv(OUT / "isoform_description.csv", index=False)
    # E-MTAB-1980: ccA and ccB given PT.
    cc_rows = []
    table_e = emtab.cov
    pt_e, _ = C.module(emtab.expr, PT)
    ccb = table_e["cluster"].map({"ccA": 0.0, "ccB": 1.0}).to_numpy(float)
    for name in C.SEVEN:
        values, _ = C.score(emtab.expr, sets[name], None)
        keep = np.isfinite(ccb)
        X = sm.add_constant(np.column_stack([C.zscore(values[keep]), C.zscore(pt_e[keep])]))
        model = sm.Logit(ccb[keep], X).fit(disp=False)
        cc_rows.append(dict(score=name, n=int(keep.sum()), ccB=int(ccb[keep].sum()), or_per_sd_given_pt=float(np.exp(model.params[1])), lo=float(np.exp(model.conf_int()[1, 0])), hi=float(np.exp(model.conf_int()[1, 1])), p=float(model.pvalues[1])))
    cc = pd.DataFrame(cc_rows)
    cc["q"] = C.bh(cc.p.to_numpy())
    cc.to_csv(OUT / "emtab_cc_given_pt.csv", index=False)
    supp = pd.read_excel(EXT / "sato2013_supp1_2026-11-05" / "sato2013_supplementary_table1.xlsx", sheet_name=0, header=1)
    supp = supp[supp["sample ID"].isin(emtab.expr.index)]
    hif_field = supp["HIFα_IHC"].value_counts(dropna=False).to_dict()
    genes_table, protein_table, named, n_common, n_pool, _, _ = part_f(cptac, sets)
    summary = dict(coverage=coverage, emtab_hif_ihc_field=hif_field, protein_named_genes_measured=named, protein_patients=n_common, protein_random_pool=n_pool, rna_protein_genes=len(genes_table), rna_protein_median_spearman=float(genes_table.spearman.median()), rna_protein_q05=int((genes_table.q < 0.05).sum()))
    (OUT / "pseudohypoxia_summary.json").write_text(json.dumps(summary, indent=1, default=str))
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s3d_pseudohypoxia.py", C.SEED,
                 [C.SPEC, C.GENE_SETS, TCGA / "TCGA-KIRC.somaticmutation_wxs.tsv.gz", EXT / "taylor2018_aneuploidy_2026-11-05" / "PANCAN_ArmCallsAndAneuploidyScore_092817.txt", EXT / "xena_kirc_gistic_2026-11-05" / "TCGA.KIRC.Gistic2_all_thresholded.by_genes.gz", CBIO / "cptac_mutations.json", CBIO / "cptac_cna.json", CBIO / "utokyo_mutations.json", OUT_ROOT / "d02b_slide_records" / "patient_slide_table.csv", CPTAC / "proteomics.csv", CPTAC / "clinical.csv"],
                 purpose="Parts E and F of SPEC_2026-11-05_S3.md. Exploratory. None of these measures tissue oxygen.",
                 notes="CPTAC patient mutation calls: any primary tumor sample. Copy number: median across a patient's primary tumor samples, loss if below 0. Crude necrosis correlations are not computed.")
    pd.set_option("display.width", 240, "display.max_columns", 40, "display.max_rows", 300, "display.max_colwidth", 50)
    show = table[(table.set == "all tumors") & (table.score.isin([C.PRIMARY, "hif_target", "buffa_metagene"]))]
    print(show[["cohort", "score", "term", "n", "carriers", "beta_sd", "lo", "hi", "q", "vif", "delta_r2_all_terms"]].round(3).to_string())
    flag = table[(table.set == "flagged excluded") & (table.score.isin([C.PRIMARY, "hif_target"])) & (table.term.str.contains("VHL"))]
    print(flag[["cohort", "score", "term", "n", "carriers", "beta_sd", "lo", "hi", "q"]].round(3).to_string())
    print(copies.round(3).to_string()); print(necro[necro.score.isin([C.PRIMARY, "hif_target", "buffa_metagene"])][["cohort", "measure", "score", "n", "positive", "partial_r", "lo", "hi", "q", "RP_median", "RP_q025", "RP_q975", "beyond_RP"]].round(3).to_string())
    print(spp1[spp1.score.isin([C.PRIMARY, "hif_target"])].round(3).to_string()); print(iso.round(3).to_string()); print(cc.round(3).to_string())
    print(genes_table[genes_table.named].round(3).to_string()); print(protein_table.round(3).T.to_string()); print(json.dumps(summary, indent=1, default=str)[:1800]); print("total", round(time.time() - started), flush=True)


if __name__ == "__main__":
    main()
