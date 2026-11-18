"""S3: helpers for the hypoxia stage. Spec: results/remediation_2026-11-05/hypoxia/SPEC_2026-11-05_S3.md.

Everything that a label depends on is here so that it can be tested on planted data: spline basis, fold-safe residuals, partial
correlations, rank statistics, matched random gene sets, block permutation and the decision rules.
"""
from __future__ import annotations

import json
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, OUT_ROOT, REPO, outdir, sha256  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
OUT = outdir("hypoxia")
SPEC = OUT / "SPEC_2026-11-05_S3.md"
SPEC_SHA256 = "4f318f0f25d9ecc56e9c0d2320ff0b70faac2d9ea6326eec99a88d2b1c72ee73"
GENE_SETS = OUT / "gene_sets.json"
GENE_SETS_SHA256 = "9cb496fe0f97b91b10523e67b20fe2b35e84755ee36098a0f625eba25b7ce4a0"
PRIMARY = "hallmark_hypoxia"
SECONDARY = ["hif_target", "vegf_ligand_hypoxia", "buffa_metagene", "winter_up", "ragnum32", "immotion_angio"]
SEVEN = [PRIMARY] + SECONDARY
CALIBRATION = ["glycolysis", "angiogenesis", "hypoxia_glycolysis", "endothelial_angio"]
DESCRIPTIVE = ["hif1_pref", "hif2_pref", "gordan_h2_up", "gordan_h2_down", "ragnum_hypoxia_block", "spp1_tam_text_proxy"]
MEAN_FLOOR = 1.0


def check_frozen():
    if sha256(SPEC) != SPEC_SHA256:
        raise SystemExit("Specification changed; write a dated amendment instead.")
    if sha256(GENE_SETS) != GENE_SETS_SHA256:
        raise SystemExit("gene_sets.json changed.")


def gene_sets():
    data = json.loads(GENE_SETS.read_text(encoding="utf-8"))
    return {k: v["genes_after_removal"] for k, v in data["sets"].items()}, data


# Spline ---------------------------------------------------------------------------------------------------------------
def rcs_knots(x, probs=(0.05, 0.35, 0.65, 0.95)):
    knots = np.quantile(np.asarray(x, float), probs)
    if len(np.unique(knots)) < len(knots):  # heavy ties: spread with distinct values, keeping the range
        knots = np.quantile(np.unique(x), probs)
    return knots


def rcs_basis(x, knots):
    """Restricted cubic spline (Harrell): x plus k-2 nonlinear columns, linear beyond the boundary knots. No intercept."""
    x = np.asarray(x, float)
    t = np.asarray(knots, float)
    k = len(t)
    scale = (t[-1] - t[0]) ** 2
    cube = lambda u: np.clip(u, 0, None) ** 3  # noqa: E731
    out = [x]
    for j in range(k - 2):
        term = cube(x - t[j]) - cube(x - t[k - 2]) * (t[k - 1] - t[j]) / (t[k - 1] - t[k - 2]) + cube(x - t[k - 1]) * (t[k - 2] - t[j]) / (t[k - 1] - t[k - 2])
        out.append(term / scale)
    return np.column_stack(out)


def design(*columns):
    """Intercept plus the columns given; each may be 1-d or 2-d."""
    parts = [np.ones(len(np.asarray(columns[0])))] if columns else []
    for c in columns:
        c = np.asarray(c, float)
        parts.append(c if c.ndim == 2 else c[:, None])
    return np.column_stack(parts)


def residual_matrix(Y, D):
    """Residuals of each column of Y on D (with its intercept), by QR."""
    Y = np.asarray(Y, float)
    Q, _ = np.linalg.qr(D)
    return Y - Q @ (Q.T @ Y)


def fold_residuals(Y, pt, train):
    """Residuals of Y on an intercept and RCS(pt), with knots and coefficients fit on `train` only, applied to every row."""
    knots = rcs_knots(pt[train])
    D = design(rcs_basis(pt, knots))
    beta, *_ = np.linalg.lstsq(D[train], Y[train], rcond=None)
    return Y - D @ beta


# Correlations ---------------------------------------------------------------------------------------------------------
def corr_columns(A, B):
    """Column-wise Pearson r of two n x p arrays, or of a vector against each column."""
    A, B = np.asarray(A, float), np.asarray(B, float)
    if A.ndim == 1:
        A = A[:, None]
    if B.ndim == 1:
        B = B[:, None]
    A = A - A.mean(0)
    B = B - B.mean(0)
    return (A * B).sum(0) / np.sqrt((A * A).sum(0) * (B * B).sum(0))


def partial_r(y, X, D):
    """Partial r of y with each column of X given D. Returns an array with one value per column of X."""
    return corr_columns(residual_matrix(np.asarray(y, float)[:, None], D), residual_matrix(X if np.ndim(X) == 2 else np.asarray(X, float)[:, None], D))


def rank_design(*covariates):
    """Intercept plus RCS of the rank of each covariate."""
    return design(*[rcs_basis(r, rcs_knots(r)) for r in (stats.rankdata(c) for c in covariates)])


def partial_spearman(y, pred, covariates):
    """Partial Spearman of y with pred given the RCS of the rank of each covariate. y and pred may be n x p."""
    y = np.asarray(y, float)
    pred = np.asarray(pred, float)
    Ry = stats.rankdata(y, axis=0) if y.ndim == 2 else stats.rankdata(y)[:, None]
    Rp = stats.rankdata(pred, axis=0) if pred.ndim == 2 else stats.rankdata(pred)[:, None]
    D = rank_design(*covariates)
    return corr_columns(residual_matrix(Ry, D), residual_matrix(Rp, D))


def cluster_index(groups):
    unique = np.unique(groups)
    return unique, {g: np.flatnonzero(groups == g) for g in unique}


def cluster_draw(unique, index, rng):
    return np.concatenate([index[g] for g in rng.choice(unique, len(unique))])


def bh(p):
    p = np.asarray(p, float)
    mask = np.isfinite(p)
    out = np.full(p.shape, np.nan)
    if not mask.any():
        return out
    values = p[mask]
    order = np.argsort(values)
    n = values.size
    q = np.minimum.accumulate((values[order] * n / (np.arange(n) + 1))[::-1])[::-1]
    result = np.empty(n)
    result[order] = np.clip(q, 0, 1)
    out[mask] = result
    return out


def percentile_of(value, reference):
    reference = np.asarray(reference, float)
    return float((reference <= value).mean() * 100)


def beyond(value, reference):
    lo, hi = np.percentile(reference, [2.5, 97.5])
    return bool(value < lo or value > hi)


# Scores ----------------------------------------------------------------------------------------------------------------
def zscore(values):
    values = np.asarray(values, float)
    return (values - values.mean(0)) / (values.std(0, ddof=1) + 1e-9)


def used_genes(expr, genes, floor=MEAN_FLOOR):
    present = [g for g in genes if g in expr.columns]
    if not present:
        return []
    sub = expr[present]
    keep = sub.std(0, ddof=1) > 0
    if floor is not None:
        keep &= sub.mean(0) >= floor
    return [g for g, flag in zip(present, keep.to_numpy()) if flag]


def score(expr, genes, floor=MEAN_FLOOR):
    used = used_genes(expr, genes, floor)
    return zscore(expr[used].to_numpy(float)).mean(1), used


def module(expr, genes, drop=()):
    """Outcome module: every present gene with nonzero SD, as in the repository, without genes of the tested score."""
    kept = [g for g in genes if g in expr.columns and g not in set(drop)]
    kept = [g for g, flag in zip(kept, (expr[kept].std(0, ddof=1) > 0).to_numpy()) if flag]
    return zscore(expr[kept].to_numpy(float)).mean(1), kept


# Random gene sets ----------------------------------------------------------------------------------------------------
class Pool:
    """Pool of genes with z-scores on one patient set. Deciles of mean expression are fixed on the whole pool."""

    def __init__(self, expr, pool_genes, reference_genes=None):
        self.genes = list(pool_genes)
        self.position = {g: i for i, g in enumerate(self.genes)}
        values = expr[self.genes].to_numpy(np.float32)
        self.mean = values.mean(0)
        self.sd = values.std(0, ddof=1)
        self.Z = ((values - self.mean) / (self.sd + 1e-9)).astype(np.float32)
        self.n = self.Z.shape[0]
        self.edges = np.quantile(self.mean, np.linspace(0, 1, 11)[1:-1])
        self.decile = np.digitize(self.mean, self.edges)
        self.by_decile = {d: np.flatnonzero(self.decile == d) for d in range(10)}
        sd_tercile = np.zeros(len(self.genes), int)
        self.sd_edges = {}
        for d in range(10):
            idx = self.by_decile[d]
            edges = np.quantile(self.sd[idx], [1 / 3, 2 / 3])
            self.sd_edges[d] = edges
            sd_tercile[idx] = np.digitize(self.sd[idx], edges)
        self.sd_tercile = sd_tercile
        self.by_cell = {(d, t): np.flatnonzero((self.decile == d) & (sd_tercile == t)) for d in range(10) for t in range(3)}

    def target_deciles(self, expr, genes):
        means = expr[genes].to_numpy(float).mean(0)
        return np.digitize(means, self.edges)

    def target_cells(self, expr, genes):
        values = expr[genes].to_numpy(float)
        means, sds = values.mean(0), values.std(0, ddof=1)
        deciles = np.digitize(means, self.edges)
        return [(int(d), int(np.digitize(s, self.sd_edges[int(d)]))) for d, s in zip(deciles, sds)]

    def draw(self, deciles, rng):
        out = []
        for d, count in zip(*np.unique(deciles, return_counts=True)):
            out.append(rng.choice(self.by_decile[int(d)], count, replace=False))
        return np.concatenate(out)

    def draw_cells(self, cells, rng):
        out = []
        for cell, count in pd.Series(cells).value_counts().items():
            members = self.by_cell[cell]
            out.append(rng.choice(members, min(count, len(members)), replace=False))
        return np.concatenate(out)

    def score(self, index):
        return self.Z[:, index].mean(1).astype(float)

    def scores(self, sets):
        return np.column_stack([self.score(s) for s in sets])


def _unit(x):
    x = np.asarray(x, float)
    x = x - x.mean()
    return x / np.linalg.norm(x)


def coherence(s, m):
    """Mean pairwise correlation among m standardized genes, from the variance of their mean."""
    return float((m * np.var(s, ddof=1) - 1) / (m - 1))


def matched_expression(pool, deciles, n_sets, rng):
    return [pool.draw(deciles, rng) for _ in range(n_sets)]


def matched_expression_sd(pool, cells, n_sets, rng):
    return [pool.draw_cells(cells, rng) for _ in range(n_sets)]


def matched_pt(pool, deciles, pt, target_r, n_sets, rng, tol=0.03, wide_tol=0.05, max_swaps=3000, batch=8, target_coherence=None, coherence_tol=0.02, max_attempts_factor=3):
    """Random sets matched on size, expression decile and correlation with pt, by random within-decile swaps.

    When target_coherence is given, sets are also matched on mean pairwise correlation, with half of the proposals drawn from
    the genes most correlated with the current set. Returns (sets, used_tolerance, attempts). Sets that fail are discarded.
    """
    u = _unit(pt)
    m = len(deciles)
    Z = pool.Z
    sets = []
    attempts = 0
    used_tol = tol
    limit = n_sets * max_attempts_factor
    while len(sets) < n_sets and attempts < limit:
        attempts += 1
        current = pool.draw(deciles, rng)
        member = set(current.tolist())
        s = Z[:, current].mean(1).astype(float)
        ok = False
        c_top = None
        for it in range(max_swaps):
            r = float(_unit(s) @ u)
            gap_r = abs(r - target_r) / used_tol
            gap_c = abs(coherence(s, m) - target_coherence) / coherence_tol if target_coherence is not None else 0.0
            if gap_r <= 1 and gap_c <= 1:
                ok = True
                break
            position = int(rng.integers(m))
            old = int(current[position])
            decile = int(pool.decile[old])
            members = pool.by_decile[decile]
            if target_coherence is not None and it % 2 == 0:
                if c_top is None or it % 50 == 0:
                    c_top = (Z.T @ (s - s.mean()).astype(np.float32))
                ranks = c_top[members]
                cutoff = np.quantile(ranks, 0.8)
                members = members[ranks >= cutoff]
            candidates = rng.choice(members, min(batch, len(members)), replace=False)
            candidates = np.array([c for c in candidates if int(c) not in member], int)
            if candidates.size == 0:
                continue
            trial = s[:, None] + (Z[:, candidates].astype(float) - Z[:, old].astype(float)[:, None]) / m
            trial_r = ((trial - trial.mean(0)) / np.linalg.norm(trial - trial.mean(0), axis=0)).T @ u
            cost = np.abs(trial_r - target_r) / used_tol
            if target_coherence is not None:
                cost = cost + np.abs((m * trial.var(0, ddof=1) - 1) / (m - 1) - target_coherence) / coherence_tol
            best = int(np.argmin(cost))
            if cost[best] < gap_r + gap_c:
                new = int(candidates[best])
                member.discard(old)
                member.add(new)
                current[position] = new
                s = trial[:, best]
        if ok:
            sets.append(current.copy())
        if attempts == n_sets and len(sets) < min(500, n_sets) and used_tol == tol:
            used_tol = wide_tol
    return sets, used_tol, attempts


def save_sets(path, sets):
    np.savez_compressed(path, sets=np.array(sets, dtype=np.int32))


def load_sets(path):
    return list(np.load(path)["sets"])


def split_half(Z, D, n_splits, rng):
    """Median Spearman-Brown reliability of the residual on D, over random splits of the columns of Z."""
    m = Z.shape[1]
    half = m // 2
    if half == 0:
        return np.nan
    a_all, b_all = [], []
    for _ in range(n_splits):
        order = rng.permutation(m)
        a_all.append(Z[:, order[:half]].mean(1))
        b_all.append(Z[:, order[half:]].mean(1))
    r = corr_columns(residual_matrix(np.column_stack(a_all), D), residual_matrix(np.column_stack(b_all), D))
    return float(np.median(2 * r / (1 + r)))


# Permutation ----------------------------------------------------------------------------------------------------------
def block_labels(pt, sites, size=5):
    """Blocks of `size` patients adjacent in pt within each site. A last block smaller than 3 joins the previous one."""
    labels = np.empty(len(pt), int)
    next_label = 0
    for site in np.unique(sites):
        index = np.flatnonzero(sites == site)
        order = index[np.argsort(pt[index], kind="stable")]
        chunks = [order[i:i + size] for i in range(0, len(order), size)]
        if len(chunks) > 1 and len(chunks[-1]) < 3:
            chunks[-2] = np.concatenate([chunks[-2], chunks[-1]])
            chunks = chunks[:-1]
        for chunk in chunks:
            labels[chunk] = next_label
            next_label += 1
    return labels


def permute_within(values, blocks, rng):
    out = np.array(values, float, copy=True)
    for block in np.unique(blocks):
        index = np.flatnonzero(blocks == block)
        out[index] = values[rng.permutation(index)]
    return out


# Decision rules ---------------------------------------------------------------------------------------------------------
def gate_cohort(a1, a2, a3, a4, a5):
    """Part A. Thresholds as written in the spec."""
    return bool(a1 <= 0.70 and a2 >= 0.50 and a3 >= 0.70 and a4 >= 97.5 and a5 <= 0.70)


def immune_label(tcga_r, tcga_lo, tcga_hi, tcga_q, tcga_beyond, cptac_r, cptac_lo, cptac_hi, cptac_beyond, excess_lo, excess_hi, minimal=0.20):
    """Part C for one primary outcome."""
    excludes_zero = tcga_lo > 0 or tcga_hi < 0
    cptac_excludes = cptac_lo > 0 or cptac_hi < 0
    if tcga_q < 0.05 and excludes_zero and abs(tcga_r) >= minimal and tcga_beyond and np.sign(cptac_r) == np.sign(tcga_r) and cptac_excludes and cptac_beyond:
        return "SUPPORTED"
    if -minimal < tcga_lo and tcga_hi < minimal:
        return "EXCLUDED"
    if (not tcga_beyond) and -minimal < excess_lo and excess_hi < minimal:
        return "EXCLUDED"
    return "INDETERMINATE"


def immune_limb(labels):
    if "SUPPORTED" in labels:
        return "SUPPORTED"
    if all(label == "EXCLUDED" for label in labels):
        return "EXCLUDED"
    return "INDETERMINATE"


def morphology_label(validity_ok, t1, t2, t1_pct, t2_pct, t1_q, t2_q, excess_hi):
    """Part D."""
    if not validity_ok:
        return "INDETERMINATE"
    if t1 > 0 and t2 > 0 and t1_pct >= 97.5 and t2_pct >= 97.5 and t1_q <= 0.05 and t2_q <= 0.05:
        return "SUPPORTED"
    if t2_pct < 97.5 and excess_hi < 0.10:
        return "EXCLUDED"
    return "INDETERMINATE"


def verdict(gate_passes, immune, morphology):
    if not gate_passes:
        return "NOT_CURRENTLY_TESTABLE"
    decided = sum(label in ("SUPPORTED", "EXCLUDED") for label in (immune, morphology))
    return {2: "FEASIBLE_NOW", 1: "PARTIALLY_TESTABLE", 0: "FEASIBLE_WITH_ADDITIONAL_DATA"}[decided]


def manuscript_role(gate_passes, immune, morphology, immune_beyond_coherent, morphology_beyond_coherent, survival_adds, survival_replicated):
    decided = sum(label in ("SUPPORTED", "EXCLUDED") for label in (immune, morphology))
    if not gate_passes or decided == 0:
        return "future_investigation"
    if immune == "SUPPORTED" and morphology == "SUPPORTED" and immune_beyond_coherent and morphology_beyond_coherent and survival_adds and survival_replicated:
        return "central_hypothesis"
    return "additional_result"


# Data ----------------------------------------------------------------------------------------------------------------------
class S3Cohort:
    def __init__(self, name, expr, covariates, site, nephron, flag, floor, cov_names):
        self.name = name
        self.expr = expr
        self.cov = covariates.reindex(expr.index)
        self.site = np.asarray(site, str) if site is not None else None
        self.nephron = nephron.reindex(expr.index) if nephron is not None else None
        self.flag = flag.reindex(expr.index).fillna(False).astype(bool) if flag is not None else None
        self.floor = floor
        self.cov_names = cov_names

    def subset(self, patients):
        patients = list(patients)
        position = pd.Series(np.arange(len(self.expr)), index=self.expr.index)
        keep = position.loc[patients].to_numpy()
        return S3Cohort(self.name, self.expr.loc[patients], self.cov, None if self.site is None else self.site[keep], self.nephron, self.flag, self.floor, self.cov_names)


def tcga_site(patients):
    return np.array([p.split("-")[1] for p in patients], str)


def load_tcga():
    import nephron_index as NI
    expr = NI.load_cohort("TCGA")["tumor_log"].astype(np.float32)
    surv = pd.read_csv(ART / "survival_full_table.csv", index_col=0)
    table = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", index_col=0)
    return S3Cohort("TCGA", expr, surv, tcga_site(expr.index), table.I_log, table.flag_non_ccrcc_phenotype.astype(bool), MEAN_FLOOR, ["purity_absolute", "grade_high", "stage_high", "age", "sex_male"])


def load_cptac():
    import cptac_external as CE
    import nephron_index as NI
    expr = NI.load_cohort("CPTAC")["tumor_log"].astype(np.float32)
    clin = CE.clinical()
    table = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "tumor_table_CPTAC.csv", index_col=0)
    return S3Cohort("CPTAC", expr, clin, None, table.I_log, table.flag_non_ccrcc_phenotype.astype(bool), MEAN_FLOOR, ["grade_high", "stage_high", "age", "sex_male"])


def load_emtab():
    from s2a_third_cohort import load_expression
    best, _, _, _, _ = load_expression()
    table = pd.read_csv(OUT_ROOT / "s2a_third_cohort" / "emtab1980_patient_table.csv", index_col=0)
    patients = [p for p in best.index if p in table.index]
    expr = best.loc[patients].astype(np.float32)
    expr = expr.loc[:, ~expr.columns.duplicated()]
    return S3Cohort("E-MTAB-1980", expr, table, None, table.nephron_index, None, None, ["grade_high", "stage_high", "age", "sex_male"])


def pool_genes(cohort, all_declared, extra_exclude=()):
    """Spec: pool for G and for the random sets. extra_exclude adds the immune outcome genes for the random sets."""
    data = json.loads(GENE_SETS.read_text(encoding="utf-8"))
    excluded = set(data["pt_and_fbp1"]) | set(data["fao"]) | set(all_declared) | set(extra_exclude)
    expr = cohort.expr
    means = expr.mean(0)
    sds = expr.std(0, ddof=1)
    keep = sds > 0
    if cohort.floor is not None:
        keep &= means >= cohort.floor
    return [g for g, flag in zip(expr.columns, keep.to_numpy()) if flag and g not in excluded and not g.startswith(("MT-", "RPL", "RPS"))]


def write_ledger(line):
    with open(REPO / "research_review" / "opus_f_ledger.md", "a", encoding="utf-8") as handle:
        handle.write(line.rstrip() + "\n")
