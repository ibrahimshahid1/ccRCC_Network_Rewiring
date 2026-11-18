"""S2C: PT with FAO, myeloid and the other module axes in TCGA and CPTAC, with patient bootstrap intervals,
adjustment versions, and family-wise multiplicity. Spec: SPEC_2026-11-05_S2C.md.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2c_module_axes.py
"""
from __future__ import annotations

import json
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, REPO, outdir, sha256, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import cptac_external as CE  # noqa: E402
import modules as mod  # noqa: E402
import nephron_index as NI  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
BOOT = 2000
RANDOM_SETS = 2000
OUT = outdir("s2c_module_axes")
SPEC_SHA256 = "a11d094f6ea9a4da343e1c728dc7971e36ca561910b4f978f8f29edf91cbd9cf"
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
FAMILIES = {
    "A": ["hif_target", "glycolysis", "hypoxia_glycolysis", "mtor_stress", "emt", "angiogenesis", "immune", "stromal"],
    "B": ["vegf_ligand_hypoxia", "endothelial_angio", "t_effector", "myeloid_inflammation", "mtorc1", "nutrient_stress_upr", "oxphos_tca", "fatty_acid_oxidation"],
    "C": ["immotion_angio", "immotion_teff", "immotion_myeloid", "javelin26"],
}
GENE_SETS = {**mod.MODULES, **mod.THERAPEUTIC, **mod.PUBLISHED}
VERSIONS = ("U", "P", "N", "F")
CLINICAL = ["age", "sex_male", "grade_high", "stage_high"]


def bh(p):
    p = np.asarray(p, float)
    n = p.size
    order = np.argsort(p)
    q = np.minimum.accumulate((p[order] * n / (np.arange(n) + 1))[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out


def by(p):
    return np.clip(bh(p) * (1.0 / np.arange(1, len(p) + 1)).sum(), 0, 1)


def zscore_columns(values):
    return (values - values.mean(0)) / (values.std(0, ddof=1) + 1e-9)


def z1(values):
    return (values - values.mean()) / (values.std(ddof=1) + 1e-9)


def partial_r(a, b, covariates=None):
    if covariates is not None and covariates.shape[1]:
        design = np.column_stack([np.ones(len(a)), covariates])
        a = a - design @ np.linalg.lstsq(design, a, rcond=None)[0]
        b = b - design @ np.linalg.lstsq(design, b, rcond=None)[0]
    a, b = a - a.mean(), b - b.mean()
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))


def infiltration(zmat, genes, axis_genes):
    """Mean of z(immune) and z(stromal) after removing every gene of the tested axis. An empty component is dropped."""
    parts = []
    for gene_set in (mod.IMMUNE, mod.STROMAL):
        kept = [genes[g] for g in gene_set if g in genes and g not in axis_genes]
        if kept:
            parts.append(z1(zmat[:, kept].mean(1)))
    return np.mean(parts, axis=0)


def nephron_score(zmat, genes, axis_genes, nephron):
    kept = [genes[g] for g in nephron if g in genes and g not in axis_genes]
    return zmat[:, kept].mean(1)


class Cohort:
    def __init__(self, name, expression, covariates, has_purity, nephron):
        self.name = name
        self.has_purity = has_purity
        self.nephron = nephron
        needed = sorted({g for s in GENE_SETS.values() for g in s} | set(PT) | set(nephron))
        self.gene_list = [g for g in needed if g in expression.columns]
        self.genes = {g: i for i, g in enumerate(self.gene_list)}
        index = expression.index
        self.values = expression[self.gene_list].to_numpy(float)
        self.covariates = covariates.reindex(index)
        self.index = index
        self.expression = expression

    def mask(self, version):
        if version in ("U", "N"):
            return np.ones(len(self.index), bool)
        cols = ["purity_absolute"] if self.has_purity else []
        if version == "F":
            cols = cols + CLINICAL
        if not cols:
            return np.ones(len(self.index), bool)
        return self.covariates[cols].notna().all(axis=1).to_numpy()

    def statistics(self, rows, version, axes):
        """r for each axis on the patients in `rows`; every composite and z-score is rebuilt for this sample."""
        zmat = zscore_columns(self.values[rows])
        pt = zmat[:, [self.genes[g] for g in PT if g in self.genes]].mean(1)
        out = {}
        cov_columns = []
        if version in ("P", "F") and self.has_purity:
            cov_columns.append(self.covariates["purity_absolute"].to_numpy(float)[rows])
        if version == "F":
            cov_columns += [self.covariates[c].to_numpy(float)[rows] for c in CLINICAL]
        for axis in axes:
            axis_genes = set(GENE_SETS[axis])
            score = zmat[:, [self.genes[g] for g in GENE_SETS[axis] if g in self.genes]].mean(1)
            columns = list(cov_columns)
            if version in ("P", "F"):
                columns.append(infiltration(zmat, self.genes, axis_genes))
            if version in ("N", "F"):
                columns.append(nephron_score(zmat, self.genes, axis_genes, self.nephron))
            covariates = np.column_stack(columns) if columns else None
            out[axis] = partial_r(pt, score, covariates)
        return out


def k_covariates(cohort, version):
    if version == "U":
        return 0
    if version == "N":
        return 1
    if version == "P":
        return 2 if cohort.has_purity else 1
    return (6 if cohort.has_purity else 5) + 1


def run_cohort(cohort, axes, seed):
    rng = np.random.default_rng(seed)
    rows, draws = [], {}
    for version in VERSIONS:
        keep = np.flatnonzero(cohort.mask(version))
        point = cohort.statistics(keep, version, axes)
        table = np.full((BOOT, len(axes)), np.nan)
        for b in range(BOOT):
            sample = keep[rng.integers(0, keep.size, keep.size)]
            values = cohort.statistics(sample, version, axes)
            table[b] = [values[a] for a in axes]
        draws[version] = table
        k = k_covariates(cohort, version)
        for j, axis in enumerate(axes):
            r = point[axis]
            df = keep.size - 2 - k
            t = r * np.sqrt(df / max(1e-12, 1 - r * r))
            rows.append(dict(cohort=cohort.name, axis=axis, version=version, n=int(keep.size), r=r, lo=float(np.nanpercentile(table[:, j], 2.5)), hi=float(np.nanpercentile(table[:, j], 97.5)), boot_sd=float(np.nanstd(table[:, j], ddof=1)), p=float(2 * stats.t.sf(abs(t), df)), covariates=k,
                             genes_measured=sum(g in cohort.genes for g in GENE_SETS[axis]), genes_total=len(GENE_SETS[axis]), shared_with_pt=" ".join(sorted(set(GENE_SETS[axis]) & set(PT)))))
        print(cohort.name, version, "done", flush=True)
    return rows, draws


def random_reference(cohort, axes, seed):
    expression = cohort.expression
    pool = expression.columns[(expression.mean(0) >= 1.0).to_numpy()]
    pool = [g for g in pool if g not in set(PT)]
    Z = zscore_columns(expression[pool].to_numpy(np.float32))
    pt = zscore_columns(expression[[g for g in PT if g in expression.columns]].to_numpy(float)).mean(1)
    pt = (pt - pt.mean()) / np.linalg.norm(pt - pt.mean())
    rng = np.random.default_rng(seed)
    cache, rows = {}, []
    for axis in axes:
        size = sum(g in cohort.genes for g in GENE_SETS[axis])
        if size not in cache:
            values = np.empty(RANDOM_SETS)
            for s in range(RANDOM_SETS):
                score = Z[:, rng.choice(len(pool), size, replace=False)].mean(1).astype(float)
                score = score - score.mean()
                values[s] = float(pt @ score / np.linalg.norm(score))
            cache[size] = values
        rows.append(dict(cohort=cohort.name, axis=axis, set_size=size, random_median=float(np.median(cache[size])), random_q025=float(np.percentile(cache[size], 2.5)), random_q975=float(np.percentile(cache[size], 97.5)), pool_genes=len(pool)))
        rows[-1]["_values"] = cache[size]
    return rows


def main():
    spec = OUT / "SPEC_2026-11-05_S2C.md"
    if sha256(spec) != SPEC_SHA256:
        raise SystemExit("Specification changed; write an amendment instead.")
    tcga, cptac = NI.load_cohort("TCGA"), NI.load_cohort("CPTAC")
    nephron = NI.all_frozen_genes()
    surv = pd.read_csv(ART / "survival_full_table.csv", index_col=0)
    clin = CE.clinical()
    cohorts = [Cohort("TCGA", tcga["tumor_log"].astype(float), surv[CLINICAL + ["purity_absolute"]], True, nephron),
               Cohort("CPTAC", cptac["tumor_log"].astype(float), clin[CLINICAL], False, nephron)]
    axes = [a for family in FAMILIES.values() for a in family]
    rows, draws, random_rows = [], {}, []
    for offset, cohort in enumerate(cohorts):
        r, d = run_cohort(cohort, axes, SEED + offset)
        rows += r
        draws[cohort.name] = d
        random_rows += random_reference(cohort, axes, SEED + 100 + offset)
    table = pd.DataFrame(rows)
    axis_family = {a: f for f, members in FAMILIES.items() for a in members}
    table["family"] = table.axis.map(axis_family)
    table["q_bh"], table["q_by"], table["sim_lo"], table["sim_hi"], table["sim_c"] = np.nan, np.nan, np.nan, np.nan, np.nan
    for family in FAMILIES:
        mask = table.family == family
        table.loc[mask, "q_bh"] = bh(table.loc[mask, "p"].to_numpy())
        table.loc[mask, "q_by"] = by(table.loc[mask, "p"].to_numpy())
        # Simultaneous bandwidth: max absolute studentized deviation across every test in the family.
        columns = []
        for cohort in cohorts:
            for version in VERSIONS:
                part = table[(table.family == family) & (table.cohort == cohort.name) & (table.version == version)]
                for _, row in part.iterrows():
                    j = axes.index(row.axis)
                    columns.append((draws[cohort.name][version][:, j] - row.r) / row.boot_sd)
        c = float(np.nanpercentile(np.nanmax(np.abs(np.column_stack(columns)), axis=1), 95))
        table.loc[mask, "sim_c"] = c
        table.loc[mask, "sim_lo"] = (table.loc[mask, "r"] - c * table.loc[mask, "boot_sd"]).clip(-1, 1)
        table.loc[mask, "sim_hi"] = (table.loc[mask, "r"] + c * table.loc[mask, "boot_sd"]).clip(-1, 1)
    table.to_csv(OUT / "axes_intervals.csv", index=False)

    # Reading rules.
    label_rows = []
    for axis in axes:
        per_cohort = {}
        for cohort in ("TCGA", "CPTAC"):
            part = table[(table.axis == axis) & (table.cohort == cohort)].set_index("version")
            excludes = (part.sim_lo > 0) | (part.sim_hi < 0)
            same_sign = len(set(np.sign(part.r))) == 1
            if not excludes["U"]:
                state = "no association"
            elif same_sign and excludes.all():
                state = "stable"
            else:
                state = "unadjusted only"
            per_cohort[cohort] = (state, float(part.loc["U", "r"]))
        a = table[(table.axis == axis) & (table.cohort == "TCGA")]
        b = table[(table.axis == axis) & (table.cohort == "CPTAC")]
        positive_a, negative_a = (a.sim_lo > 0).any(), (a.sim_hi < 0).any()
        positive_b, negative_b = (b.sim_lo > 0).any(), (b.sim_hi < 0).any()
        if per_cohort["TCGA"][0] == "stable" and per_cohort["CPTAC"][0] == "stable" and np.sign(per_cohort["TCGA"][1]) == np.sign(per_cohort["CPTAC"][1]):
            across = "replicates"
        elif (positive_a and negative_b) or (negative_a and positive_b):
            across = "sign discordant"
        else:
            across = "not replicated at this precision"
        label_rows.append(dict(axis=axis, family=axis_family[axis], tcga_state=per_cohort["TCGA"][0], cptac_state=per_cohort["CPTAC"][0], across=across))
    labels = pd.DataFrame(label_rows)
    random_out = []
    for row in random_rows:
        values = row.pop("_values")
        observed = float(table[(table.cohort == row["cohort"]) & (table.axis == row["axis"]) & (table.version == "U")].r.iloc[0])
        row["observed_r"] = observed
        row["percentile"] = float((values <= observed).mean() * 100)
        row["beyond_random"] = bool(observed < row["random_q025"] or observed > row["random_q975"])
        random_out.append(row)
    reference = pd.DataFrame(random_out)
    reference.to_csv(OUT / "random_reference.csv", index=False)
    labels = labels.merge(reference[reference.cohort == "TCGA"][["axis", "beyond_random"]].rename(columns={"beyond_random": "tcga_beyond_random"}), on="axis").merge(reference[reference.cohort == "CPTAC"][["axis", "beyond_random"]].rename(columns={"beyond_random": "cptac_beyond_random"}), on="axis")
    labels.to_csv(OUT / "axes_labels.csv", index=False)

    # Manuscript point estimates against the percentile interval.
    manuscript = [("TCGA", "fatty_acid_oxidation", 0.725), ("CPTAC", "fatty_acid_oxidation", 0.745), ("TCGA", "myeloid_inflammation", -0.132), ("CPTAC", "myeloid_inflammation", -0.305)]
    check = []
    for cohort, axis, value in manuscript:
        row = table[(table.cohort == cohort) & (table.axis == axis) & (table.version == "U")].iloc[0]
        check.append(dict(cohort=cohort, axis=axis, manuscript_r=value, r=row.r, lo=row.lo, hi=row.hi, inside=bool(row.lo <= value <= row.hi)))
    pd.DataFrame(check).to_csv(OUT / "manuscript_point_estimates.csv", index=False)
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s2c_module_axes.py", SEED,
                 [ART / "survival_full_table.csv", REPO / "ccrcc_data" / "cptac_ccrcc" / "clinical.csv", REPO / "ccrcc_data" / "cptac_ccrcc" / "transcriptomics.csv", REPO / "ccrcc_data" / "tcga_kirc" / "TCGA-KIRC.star_tpm.tsv.gz", spec],
                 purpose="PT with module axes, intervals and multiplicity by family. Spec: SPEC_2026-11-05_S2C.md.",
                 notes="CPTAC purity was not available: cell.com 403; PMC instance files returned a 1817-byte HTML page to a script; Europe PMC supplementaryFiles returned a 190-byte zip with an empty file (data/external/clark2019_supp_2026-11-05/RECEIPT.csv).")
    pd.set_option("display.width", 240, "display.max_columns", 40, "display.max_rows", 200)
    print(table[table.axis.isin(["fatty_acid_oxidation", "myeloid_inflammation", "hif_target", "immune"])][["cohort", "axis", "version", "n", "r", "lo", "hi", "sim_lo", "sim_hi", "q_by"]].round(3).to_string())
    print(labels.to_string()); print(reference.round(3).to_string()); print(pd.DataFrame(check).round(3).to_string())
    print(table.groupby("family").sim_c.first())


if __name__ == "__main__":
    main()
