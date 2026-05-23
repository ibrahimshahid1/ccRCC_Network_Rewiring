"""
benchmark.py  --  THE FROZEN EVALUATION HARNESS
===============================================

Analogue of ``prepare.py`` in Karpathy's autoresearch repo: this file is the
ground-truth metric and is **never edited by the autoresearch loop**.

It runs ``methodology.run_methodology`` over a fixed panel of synthetic
datasets (fixed n values, fixed seeds -> fully deterministic and comparable
between runs) and prints a single headline number plus pass/fail gates:

* ``benchmark_score`` -- the number the loop maximises. It is the mean of two
  things, so a method must both *rank* and *call* silent shifters well:
      benchmark_score = 0.5 * AUROC  +  0.5 * sensitivity
  where AUROC is the ranking quality of the rewiring score against the planted
  silent-shifter genes, and sensitivity is the fraction of them actually
  recovered at FDR 0.10 -- both averaged over the cancer-relevant sample sizes
  (n = 20, 50, 100 per bin). A method that ranks perfectly but calls nothing
  is useless for the real analysis, so AUROC alone is not enough.

* ``null_fpr`` GATE -- on null datasets (nothing rewired) the silent-shifter
  call rate must stay <= FDR_ALPHA. Stops the loop from "winning" by inflating
  significance.

* ``de_fcr`` GATE -- the fraction of loud differentially-expressed confounder
  genes wrongly called as silent shifters must stay <= FDR_ALPHA. Enforces the
  "silent" half of "silent shifter": a DE gene is not a silent shifter.

If either gate fails the run is INVALID regardless of ``benchmark_score`` --
the loop must discard it. This is the structural reason an autoresearch loop
on this harness cannot become an automated p-hacking machine: the only way to
move the score is to genuinely detect planted rewiring, because the gates
forbid the cheap wins.

Usage:  python benchmark.py
"""

from __future__ import annotations

import time

import numpy as np

from simulate import simulate
from score import _auroc
import methodology

# --- Fixed evaluation panel (FROZEN -- do not edit to chase the score) -----
EVAL_N_VALUES = (20, 50, 100)      # cancer-relevant per-bin sample sizes
EVAL_SEEDS = (0, 1, 2)             # repeats per cell
GATE_ALPHA = 0.10                  # gates must stay at/below this


def _eval_one(data, seed: int) -> dict:
    """Run the methodology on one simulated dataset and score it."""
    res = methodology.run_methodology(data.X, data.labels, seed=seed)
    call = res["call"]
    truth = data.truth_mask
    de = data.de_mask
    bg = ~truth & ~de

    out = {
        "is_null": bool(truth.sum() == 0),
        # silent-shifter call rate on DE confounders (must be ~0)
        "de_fcr": float(call[de].mean()) if de.any() else 0.0,
    }
    if out["is_null"]:
        # every gene is a true negative -> call rate IS the false-positive rate
        out["null_fpr"] = float(call.mean())
    else:
        out["auroc"] = _auroc(res["score"], truth)
        out["sensitivity"] = float(call[truth].mean())
        out["bg_fpr"] = float(call[bg].mean())
    return out


def evaluate(verbose: bool = True) -> dict:
    """Run the full frozen evaluation panel; return the headline metrics."""
    t0 = time.time()
    signal, null = [], []

    for n in EVAL_N_VALUES:
        for s in EVAL_SEEDS:
            sig = simulate(n_per_bin=n, null=False, seed=10_000 * n + s)
            signal.append(_eval_one(sig, seed=10_000 * n + s))
            nul = simulate(n_per_bin=n, null=True, seed=20_000 * n + s)
            null.append(_eval_one(nul, seed=20_000 * n + s))

    auroc = float(np.mean([r["auroc"] for r in signal]))
    sensitivity = float(np.mean([r["sensitivity"] for r in signal]))
    benchmark_score = 0.5 * auroc + 0.5 * sensitivity
    null_fpr = float(np.mean([r["null_fpr"] for r in null]))
    de_fcr = float(np.mean([r["de_fcr"] for r in signal + null]))

    null_gate = null_fpr <= GATE_ALPHA
    de_gate = de_fcr <= GATE_ALPHA
    gates_pass = bool(null_gate and de_gate)

    result = {
        "benchmark_score": benchmark_score,
        "auroc": auroc,
        "sensitivity": sensitivity,
        "null_fpr": null_fpr,
        "de_fcr": de_fcr,
        "null_gate": null_gate,
        "de_gate": de_gate,
        "gates_pass": gates_pass,
        "eval_seconds": time.time() - t0,
        "knobs": {
            k: getattr(methodology, k)
            for k in ("TOPK", "N_PERM", "USE_FISHER_Z",
                      "CENTER_WITHIN_CONDITION", "FDR_ALPHA", "DE_ALPHA")
        },
    }

    if verbose:
        _print_block(result)
    return result


def _print_block(r: dict) -> None:
    def gate(ok: bool) -> str:
        return "PASS" if ok else "*** FAIL ***"

    print("=" * 54)
    print("benchmark.py  --  silent-shifter detection")
    print("-" * 54)
    print(f"benchmark_score:  {r['benchmark_score']:.6f}   "
          f"(0.5*AUROC + 0.5*sensitivity)")
    print(f"  auroc:          {r['auroc']:.6f}   "
          f"(ranking quality, n=20/50/100)")
    print(f"  sensitivity:    {r['sensitivity']:.6f}   "
          f"(recall at FDR {GATE_ALPHA:.2f})")
    print(f"null_fpr:         {r['null_fpr']:.6f}   "
          f"gate <= {GATE_ALPHA:.2f}  ->  {gate(r['null_gate'])}")
    print(f"de_fcr:           {r['de_fcr']:.6f}   "
          f"gate <= {GATE_ALPHA:.2f}  ->  {gate(r['de_gate'])}")
    print(f"gates:            {gate(r['gates_pass'])}")
    print(f"eval_seconds:     {r['eval_seconds']:.1f}")
    print(f"knobs:            {r['knobs']}")
    print("=" * 54)


if __name__ == "__main__":
    evaluate(verbose=True)
