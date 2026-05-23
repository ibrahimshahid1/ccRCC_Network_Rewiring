"""
Benchmark runner -- the sample-size sweep.
==========================================

Answers the question the RRRM-2 kidney project could never answer about
itself: *at what per-bin sample size does the network-rewiring methodology
actually work?*

For each value of ``n_per_bin`` it runs, over several random repeats:

* **signal** simulations (rewiring planted)  -> sensitivity, AUROC, observed FDR
* **null**   simulations (no rewiring)       -> empirical false-positive rate

and writes a results table (CSV) plus a summary plot (PNG).

Usage
-----
    python run_benchmark.py                       # default sweep
    python run_benchmark.py --n-list 5 20 100 --repeats 8
    python run_benchmark.py --quick               # fast smoke test

This runner is method-agnostic: it scores every method registered in
``reference_method.METHODS``. The autoresearch harness will later iterate on
the ``node_rewiring`` method while this runner / scorer stay frozen.
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

from simulate import simulate
from reference_method import METHODS
from score import evaluate, aggregate

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"


def _log(msg: str) -> None:
    print(msg, flush=True)


def run_sweep(
    n_list: list[int],
    repeats: int,
    n_genes: int,
    n_perm: int,
    topk: int,
    alpha: float,
    methods: list[str],
) -> list[dict]:
    """Run the full sample-size sweep; return one row per (method, n, regime)."""
    rows: list[dict] = []
    t0 = time.time()

    for n in n_list:
        for regime, is_null in (("signal", False), ("null", True)):
            # Collect per-repeat scores for each method.
            per_method: dict[str, list[dict]] = {m: [] for m in methods}
            for r in range(repeats):
                seed = 1000 * n + (500 if is_null else 0) + r
                data = simulate(
                    n_per_bin=n, n_genes=n_genes, null=is_null, seed=seed,
                )
                for m in methods:
                    res = METHODS[m](
                        data.X, data.labels,
                        topk=topk, n_perm=n_perm, seed=seed,
                    )
                    per_method[m].append(
                        evaluate(res, data.truth_mask, alpha=alpha)
                    )

            for m in methods:
                agg = aggregate(per_method[m])
                row = {
                    "method": m,
                    "n_per_bin": n,
                    "regime": regime,
                    "repeats": repeats,
                    **agg,
                }
                rows.append(row)
                _log(_format_row(row, alpha))

        _log(f"  ... n={n} done  [{time.time() - t0:6.1f}s elapsed]")

    return rows


def _format_row(row: dict, alpha: float) -> str:
    m = row["method"][:22].ljust(22)
    n = row["n_per_bin"]
    reg = row["regime"]
    if row["regime"] == "signal":
        return (
            f"  {m} n={n:<4d} signal  "
            f"sens={row['sensitivity_mean']:.2f}  "
            f"AUROC={row['auroc_mean']:.3f}  "
            f"obsFDR={row['fdr_observed_mean']:.3f}"
        )
    return (
        f"  {m} n={n:<4d} null    "
        f"empirical FPR={row['fpr_mean']:.4f}  "
        f"(nominal {alpha:.2f})"
    )


def write_csv(rows: list[dict], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "method", "n_per_bin", "regime", "repeats",
        "sensitivity_mean", "sensitivity_std",
        "auroc_mean", "auroc_std",
        "fpr_mean", "fpr_std",
        "precision_mean", "precision_std",
        "fdr_observed_mean", "fdr_observed_std",
        "n_called_mean", "n_called_std",
    ]
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for row in rows:
            w.writerow({k: row.get(k, "") for k in fields})


def make_plot(rows: list[dict], path: Path, alpha: float, baseline: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sig = sorted(
        [r for r in rows if r["regime"] == "signal" and r["method"] == baseline],
        key=lambda r: r["n_per_bin"],
    )
    nul = sorted(
        [r for r in rows if r["regime"] == "null" and r["method"] == baseline],
        key=lambda r: r["n_per_bin"],
    )
    ns = [r["n_per_bin"] for r in sig]

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))

    ax[0].plot(ns, [r["sensitivity_mean"] for r in sig], "o-", color="#1f77b4")
    ax[0].fill_between(
        ns,
        [r["sensitivity_mean"] - r["sensitivity_std"] for r in sig],
        [r["sensitivity_mean"] + r["sensitivity_std"] for r in sig],
        alpha=0.18, color="#1f77b4",
    )
    ax[0].set_title(f"Sensitivity at FDR {alpha:.2f}")
    ax[0].set_ylim(-0.03, 1.03)

    ax[1].plot(ns, [r["auroc_mean"] for r in sig], "o-", color="#2ca02c")
    ax[1].axhline(0.5, ls="--", c="grey", lw=1)
    ax[1].set_title("AUROC (rewiring score vs truth)")
    ax[1].set_ylim(0.45, 1.03)

    ax[2].plot(ns, [r["fpr_mean"] for r in nul], "o-", color="#d62728")
    ax[2].axhline(alpha, ls="--", c="grey", lw=1,
                  label=f"nominal {alpha:.2f}")
    ax[2].set_title("Empirical false-positive rate (null)")
    ax[2].set_ylim(bottom=-0.01)
    ax[2].legend()

    for a in ax:
        a.set_xscale("log")
        a.set_xticks(ns)
        a.set_xticklabels(ns)
        a.set_xlabel("samples per bin (n)")
        a.grid(alpha=0.25)

    fig.suptitle(
        f"Network-rewiring methodology -- sample-size sweep  (method: {baseline})",
        fontsize=12,
    )
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n-list", type=int, nargs="+",
                   default=[5, 10, 20, 50, 100, 200],
                   help="samples-per-bin values to sweep")
    p.add_argument("--repeats", type=int, default=6,
                   help="random repeats per (n, regime)")
    p.add_argument("--genes", type=int, default=600, help="genes in the panel")
    p.add_argument("--n-perm", type=int, default=150,
                   help="label permutations for the FDR null")
    p.add_argument("--topk", type=int, default=30,
                   help="skeleton neighbours per gene")
    p.add_argument("--alpha", type=float, default=0.10, help="FDR threshold")
    p.add_argument("--methods", nargs="+", default=list(METHODS.keys()))
    p.add_argument("--baseline", default="node_rewiring",
                   help="method to plot")
    p.add_argument("--out", default=str(RESULTS_DIR))
    p.add_argument("--quick", action="store_true",
                   help="fast smoke test (small sweep)")
    args = p.parse_args(argv)

    if args.quick:
        args.n_list = [5, 20, 100]
        args.repeats = 3
        args.genes = 300
        args.n_perm = 60

    out = Path(args.out)
    _log("=" * 72)
    _log("RRRM-2 network methodology -- synthetic sample-size benchmark")
    _log("=" * 72)
    _log(f"n_list={args.n_list}  repeats={args.repeats}  genes={args.genes}  "
         f"n_perm={args.n_perm}  topk={args.topk}  alpha={args.alpha}")
    _log(f"methods={args.methods}")
    _log("-" * 72)

    rows = run_sweep(
        n_list=args.n_list,
        repeats=args.repeats,
        n_genes=args.genes,
        n_perm=args.n_perm,
        topk=args.topk,
        alpha=args.alpha,
        methods=args.methods,
    )

    csv_path = out / "benchmark_results.csv"
    png_path = out / "n_sweep.png"
    write_csv(rows, csv_path)
    try:
        make_plot(rows, png_path, args.alpha, args.baseline)
        plotted = True
    except Exception as exc:  # pragma: no cover - plotting is non-critical
        _log(f"[warn] plot failed: {exc}")
        plotted = False

    _log("-" * 72)
    _log(f"results table : {csv_path}")
    if plotted:
        _log(f"summary plot  : {png_path}")
    _log("done.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
