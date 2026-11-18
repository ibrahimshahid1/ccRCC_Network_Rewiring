"""D08: benchmark at HEAD, recount the contrasts, immune enrichment, split-half stability.
    OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d08_network.py
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, OUT_ROOT, REPO, outdir, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import benchmark as BM  # noqa: E402
import methodology as M  # noqa: E402
from analyze_contrast import build_contrast  # noqa: E402
from sc_reference import bh  # noqa: E402

SEED = 20261105
OUT = outdir("d08_network")
TABLE = OUT_ROOT / "d02_scrna_tables" / "pseudobulk_cp10k.npz"
META = OUT_ROOT / "d02_scrna_tables" / "pseudobulk_meta.csv"


def marker_sets():
    data = np.load(TABLE, allow_pickle=True)
    genes = np.array([str(g) for g in data["genes"]])
    means = data["mean_cp10k"]
    meta = pd.read_csv(META).set_index("group").loc[[str(g) for g in data["groups"]]].reset_index()
    meta = meta[meta.cells >= 20]
    myeloid_types = {"Macro", "Macro_MKI67", "Mono", "Mast"}
    immune_types = myeloid_types | {"Tcell", "Tcell_CD8", "Bcell", "Plasma", "NKcell"}
    result = {}
    for name, types in (("myeloid", myeloid_types), ("immune", immune_types)):
        target = means[meta[meta.anno.isin(types)].index].max(0)
        other = means[meta[~meta.anno.isin(immune_types)].index].max(0)
        keep = (target >= 1.0) & (target >= 3 * (other + 0.01))
        result[name] = set(genes[keep])
    return result


def enrichment(universe, hits, marker):
    universe = set(universe)
    hits = set(hits) & universe
    marker = set(marker) & universe
    both = len(hits & marker)
    p = stats.hypergeom.sf(both - 1, len(universe), len(marker), len(hits))
    table = [[both, len(hits) - both], [len(marker) - both, len(universe) - len(hits) - len(marker) + both]]
    odds = (both + 0.5) * (table[1][1] + 0.5) / ((table[0][1] + 0.5) * (table[1][0] + 0.5))
    return dict(universe=len(universe), hits=len(hits), markers_in_universe=len(marker), overlap=both, odds_ratio=float(odds), p=float(p), genes=",".join(sorted(hits & marker)))


def main():
    summary = {}
    bench = BM.evaluate()
    summary["benchmark_head"] = {k: (float(v) if isinstance(v, (int, float, np.floating)) else str(v)) for k, v in bench.items()} if isinstance(bench, dict) else str(bench)
    counts = []
    for contrast in ("grade", "stage", "concordant", "tumor_normal"):
        t = pd.read_csv(ART / f"results_{contrast}.csv")
        counts.append(dict(contrast=contrast, genes=len(t), rewired=int(t.rewired.sum()), silent_shifters=int(t.silent_shifter.sum())))
    counts = pd.DataFrame(counts)
    counts["readme_rewired"] = [200, 323, 250, 1099]
    counts["readme_silent"] = [36, 40, 13, 8]
    counts.to_csv(OUT / "contrast_counts.csv", index=False)
    aggregated = pd.read_csv(ART / "silent_shifters_aggressiveness.csv")
    recurrent = aggregated[aggregated.recurrence == 3].gene_symbol.tolist()
    markers = marker_sets()
    universe = pd.read_csv(ART / "results_grade.csv").gene_symbol.dropna().tolist()
    rows = []
    lists = {"recurrence 3": recurrent}
    for contrast in ("grade", "stage", "concordant"):
        t = pd.read_csv(ART / f"results_{contrast}.csv")
        lists[f"silent shifters, {contrast}"] = t[t.silent_shifter].gene_symbol.dropna().tolist()
        lists[f"rewired, {contrast}"] = t[t.rewired].gene_symbol.dropna().tolist()
    for name, hits in lists.items():
        for marker_name, marker in markers.items():
            rows.append(dict(list=name, marker_set=marker_name, **enrichment(universe, hits, marker)))
    enrich = pd.DataFrame(rows)
    enrich["q"] = bh(enrich.p.to_numpy())
    enrich.to_csv(OUT / "immune_enrichment.csv", index=False)

    # Split-half stability, grade contrast.
    npz = np.load(ART / "panel.npz", allow_pickle=True)
    X_all, symbols = npz["X"], npz["symbols"]
    meta = pd.read_csv(ART / "samples.csv")
    g0, g1, _, _ = build_contrast(meta, "grade")
    idx0, idx1 = np.flatnonzero(g0), np.flatnonzero(g1)
    rng = np.random.default_rng(SEED)
    stability = []
    for split in range(20):
        p0, p1 = rng.permutation(idx0), rng.permutation(idx1)
        half = []
        for part in range(2):
            a = p0[: len(p0) // 2] if part == 0 else p0[len(p0) // 2 :]
            b = p1[: len(p1) // 2] if part == 0 else p1[len(p1) // 2 :]
            X = np.vstack([X_all[a], X_all[b]])
            labels = np.concatenate([np.zeros(len(a), int), np.ones(len(b), int)])
            res = M.run_methodology(X, labels, seed=split * 10 + part)
            half.append((res["qvalue"] <= M.FDR_ALPHA, np.asarray(res["call"], bool)))
        def jaccard(u, v):
            union = (u | v).sum()
            return float((u & v).sum() / union) if union else float("nan")
        stability.append(dict(split=split, rewired_a=int(half[0][0].sum()), rewired_b=int(half[1][0].sum()), jaccard_rewired=jaccard(half[0][0], half[1][0]),
                              silent_a=int(half[0][1].sum()), silent_b=int(half[1][1].sum()), jaccard_silent=jaccard(half[0][1], half[1][1])))
        pd.DataFrame(stability).to_csv(OUT / "split_half_stability.csv", index=False)
        print(stability[-1], flush=True)
    (OUT / "d08_summary.json").write_text(json.dumps(summary, indent=1, default=str))
    write_readme(OUT, "OMP_NUM_THREADS=2 .venv/bin/python ccrcc_analysis/remediation/d08_network.py", SEED,
                 [ART / "results_grade.csv", ART / "results_stage.csv", ART / "results_concordant.csv", ART / "results_tumor_normal.csv", ART / "silent_shifters_aggressiveness.csv", ART / "panel.npz", TABLE, META],
                 purpose="Benchmark at HEAD, contrast recount, recurrence-list immune enrichment, grade split-half stability. Spec: SPEC_2026-11-05_D08.md.")
    pd.set_option("display.width", 200, "display.max_colwidth", 70)
    print(json.dumps(summary, indent=1, default=str))
    print(counts.to_string())
    print(enrich.round(4).to_string())


if __name__ == "__main__":
    main()
