"""S4 P11: what the separability gate can reject (defect D7). Post hoc. Spec: results/remediation_2026-11-05/s4_adjudication/SPEC_2026-11-05_S4.md.
(a) All 50 Hallmark sets through s3a_axes.gate_row in TCGA and CPTAC. (b) The first 200 saved R-P sets of Hallmark Hypoxia on criteria A1, A2, A3, A5.
Checkpoints per set and cohort; a rerun resumes.
    OMP_NUM_THREADS=1 .venv/bin/python -I ccrcc_analysis/remediation/s4c_gate_calibration.py --workers 4
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from multiprocessing import get_context
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import s3_common as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import modules as mod  # noqa: E402
import s3a_axes as A  # noqa: E402
import s3p_post_hoc as P  # noqa: E402
from common import outdir, sha256, write_readme  # noqa: E402

OUT = outdir("s4_adjudication") / "p11_gate_calibration"
OUT.mkdir(parents=True, exist_ok=True)
CHECK = OUT / "checkpoints"
CHECK.mkdir(exist_ok=True)
SPEC = OUT.parent / "SPEC_2026-11-05_S4.md"
SPEC_SHA256 = "2a4d614257f6d5b93713efad8e5375a9460fa7d643e1e5a566f975bab9c3fd53"
SETS_DIR = C.OUT / "c_immune"
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
COHORTS = {}
N_RANDOM_SETS = 200
MIN_CURATED_PASS = 45
MIN_RANDOM_PASS_SHARE = 0.95


def criteria_without_a4(a1, a2, a3, a5):
    """The four criteria of Part A that are not defined against random sets, at the specified limits."""
    return bool(a1 <= 0.70 and a2 >= 0.50 and a3 >= 0.70 and a5 <= 0.70)


def read_curated(n_pass, n_total, limit=MIN_CURATED_PASS):
    return "non-specific for hypoxia" if n_pass >= limit else "selects among curated sets"


def read_random(shares, limit=MIN_RANDOM_PASS_SHARE):
    return "A1, A2, A3 and A5 do not separate Hallmark from random genes" if all(s >= limit for s in shares) else "A1, A2, A3 and A5 separate Hallmark from some random genes"


def setup():
    sets, _ = C.gene_sets()
    A.ALL_DECLARED = sorted({g for v in sets.values() for g in v})
    A.OUTCOME_GENES = sorted(set(mod.MYELOID_INFLAMMATION) | set(mod.IMMUNE) | set(mod.STROMAL) | set(mod.T_EFFECTOR) | set(mod.IMMOTION_MYELOID) | set(mod.JAVELIN26))
    COHORTS["TCGA"], COHORTS["CPTAC"] = C.load_tcga(), C.load_cptac()
    return sets


def covariates_for(cohort):
    pt, _ = C.module(cohort.expr, PT)
    pool_for_g = C.pool_genes(cohort, A.ALL_DECLARED)
    G = C.zscore(cohort.expr[pool_for_g].to_numpy(np.float32)).mean(1).astype(float)
    return pt, G


def curated_task(args):
    cohort_name, term, genes, seed = args
    path = CHECK / f"curated_{cohort_name}_{term.replace('/', '_').replace(' ', '_')}.json"
    if path.exists():
        return json.loads(path.read_text())
    cohort = COHORTS[cohort_name]
    pt, G = covariates_for(cohort)
    row, _ = A.gate_row(cohort, term, genes, pt, G, seed)
    out = {k: (bool(v) if isinstance(v, (bool, np.bool_)) else (float(v) if isinstance(v, (np.floating, float)) else (int(v) if isinstance(v, (int, np.integer)) else v))) for k, v in row.items()}
    path.write_text(json.dumps(out))
    return out


def random_part(cohort_name, seed):
    """A1, A2, A3 (20 splits, as in the A4 reference) and A5 for saved R-P sets of Hallmark."""
    cohort = COHORTS[cohort_name]
    expr = cohort.expr
    pt, G = covariates_for(cohort)
    pool = C.Pool(expr, C.pool_genes(cohort, A.ALL_DECLARED, A.OUTCOME_GENES))
    sets = C.load_sets(SETS_DIR / f"sets_{cohort_name}_{C.PRIMARY}_RP.npz")[:N_RANDOM_SETS]
    knots = C.rcs_knots(pt)
    D_pt = C.design(C.rcs_basis(pt, knots))
    D_full = C.design(C.rcs_basis(pt, knots), G)
    deciles = pd.qcut(pt, 10, labels=False, duplicates="drop")
    rng = np.random.default_rng(seed)
    purity = expr.index.map(cohort.cov["purity_absolute"]).to_numpy(float) if cohort.name == "TCGA" else None
    rows = []
    for i, s in enumerate(sets):
        Z = pool.Z[:, s].astype(float)
        values = C.zscore(Z).mean(1)
        res = C.residual_matrix(values[:, None], D_pt)[:, 0]
        a1 = 1 - res.var() / values.var()
        a2 = float(np.mean([values[deciles == d].std(ddof=1) for d in np.unique(deciles)]) / values.std(ddof=1))
        a3 = C.split_half(Z, D_full, 20, rng)
        genes = [pool.genes[j] for j in s]
        imm, stro = A.composition(expr, set(genes))
        columns = [imm, stro] if purity is None else [purity, imm, stro]
        matrix = np.column_stack(columns)
        keep = np.isfinite(matrix).all(1)
        a5 = float(1 - C.residual_matrix(res[keep][:, None], C.design(matrix[keep])).var() / res[keep].var())
        rows.append(dict(cohort=cohort_name, set_index=i, r_pt=float(np.corrcoef(values, pt)[0, 1]), A1=float(a1), A2=a2, A3=float(a3), A5=a5, passes_a1_a2_a3_a5=criteria_without_a4(a1, a2, a3, a5)))
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if sha256(SPEC) != SPEC_SHA256:
        raise SystemExit("Specification changed; write an amendment instead.")
    C.check_frozen()
    started = time.time()
    sets = setup()
    data = json.loads(C.GENE_SETS.read_text(encoding="utf-8"))
    exclude = set(data["pt_and_fbp1"]) | set(data["fao"])
    library = P.hallmark_library()
    tasks = []
    for offset, cohort_name in enumerate(COHORTS):
        for j, (term, genes) in enumerate(library.items()):
            tasks.append((cohort_name, term, [g for g in genes if g not in exclude], C.SEED + 80000 + 1000 * offset + j))
    with get_context("fork").Pool(min(args.workers, 4)) as pool:
        rows = pool.map(curated_task, tasks, chunksize=2)
    curated = pd.DataFrame(rows)
    curated.to_csv(OUT / "curated_gate_rows.csv", index=False)
    wide = curated.pivot(index="score", columns="cohort", values="gate")
    wide["both"] = wide["TCGA"].astype(bool) & wide["CPTAC"].astype(bool)
    wide["rp_sets_min"] = curated.groupby("score").RP_sets.min()
    wide.to_csv(OUT / "curated_gate_summary.csv")
    fails = curated[~curated.gate][["cohort", "score", "A1_r2_on_pt", "A2_decile_sd_ratio", "A3_residual_reliability", "A4_percentile_in_RP", "A5_r2_residual_on_composition", "RP_sets"]]
    fails.to_csv(OUT / "curated_gate_failures.csv", index=False)
    random_rows = []
    for offset, cohort_name in enumerate(COHORTS):
        random_rows += random_part(cohort_name, C.SEED + 90000 + offset)
        print(cohort_name, "random part done", round(time.time() - started), flush=True)
    randoms = pd.DataFrame(random_rows)
    randoms.to_csv(OUT / "random_sets_a1_a2_a3_a5.csv", index=False)
    shares = randoms.groupby("cohort").passes_a1_a2_a3_a5.mean()
    hypoxia = curated[curated.score == "Hypoxia"].set_index("cohort")
    summary = dict(spec_sha256=SPEC_SHA256, n_sets=int(len(library)), curated_pass_both=int(wide.both.sum()), curated_pass_TCGA=int(wide["TCGA"].astype(bool).sum()), curated_pass_CPTAC=int(wide["CPTAC"].astype(bool).sum()), curated_limit=MIN_CURATED_PASS, curated_read=read_curated(int(wide.both.sum()), len(library)),
                   sets_failing_both_or_either=sorted(wide.index[~wide.both].tolist()), sets_with_few_rp=sorted(wide.index[wide.rp_sets_min < N_RANDOM_SETS].tolist()),
                   random_share_passing={k: float(v) for k, v in shares.items()}, random_limit=MIN_RANDOM_PASS_SHARE, random_read=read_random(list(shares.to_numpy())),
                   random_medians=randoms.groupby("cohort")[["A1", "A2", "A3", "A5"]].median().to_dict("index"), hypoxia_row={c: {k: float(hypoxia.loc[c, k]) for k in ("A1_r2_on_pt", "A2_decile_sd_ratio", "A3_residual_reliability", "A4_percentile_in_RP", "A5_r2_residual_on_composition")} for c in hypoxia.index},
                   seconds=round(time.time() - started))
    (OUT / "p11_summary.json").write_text(json.dumps(summary, indent=1))
    write_readme(OUT, "OMP_NUM_THREADS=1 .venv/bin/python -I ccrcc_analysis/remediation/s4c_gate_calibration.py --workers 4", C.SEED, [SPEC, C.SPEC, C.GENE_SETS, P.HALLMARK_FILE, SETS_DIR / f"sets_TCGA_{C.PRIMARY}_RP.npz", SETS_DIR / f"sets_CPTAC_{C.PRIMARY}_RP.npz"], purpose="Part P11 of SPEC_2026-11-05_S4.md: what the separability gate can reject. Post hoc.", notes="R-P sets in part (a) come from the same pool as the specification, which excludes declared scores and outcome genes but not the genes of the curated set under test.")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
