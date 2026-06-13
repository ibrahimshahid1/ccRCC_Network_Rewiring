from __future__ import annotations

import time

import numpy as np

from simulate import simulate
from score import _auroc
import methodology

# Fixed development evaluation panel.
EVAL_N_VALUES = (50, 100, 150)     # cancer-relevant per-bin sample sizes
EVAL_SEEDS = (0, 1, 2)             # repeats per cell
GATE_ALPHA = 0.10                  # gates must stay at/below this
REF_NOISE = 0.35                   # perturb the reference to mimic measurement noise


def _eval_one(data, seed: int) -> dict:
    """Score one simulation using a deliberately noisy reference."""
    rng = np.random.default_rng(seed + 777)
    noisy_ref = data.reference + rng.normal(0.0, REF_NOISE, data.reference.shape)
    res = methodology.run_methodology(data.X, data.labels, seed=seed,
                                      reference=noisy_ref)
    call = res["call"]
    truth = data.truth_mask
    de = data.de_mask
    comp = data.composition_mask
    bg = ~truth & ~de & ~comp                 # genuine background

    out = {
        "is_null": bool(truth.sum() == 0),
        "de_fcr": float(call[de].mean()) if de.any() else 0.0,
        "comp_fcr": float(call[comp].mean()) if comp.any() else 0.0,
        "bg_fcr": float(call[bg].mean()) if bg.any() else 0.0,
    }
    if not out["is_null"]:
        out["auroc"] = _auroc(res["score"], truth)
        out["sensitivity"] = float(call[truth].mean())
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
    null_fpr = float(np.mean([r["bg_fcr"] for r in null]))
    de_fcr = float(np.mean([r["de_fcr"] for r in signal + null]))
    comp_fcr = float(np.mean([r["comp_fcr"] for r in signal + null]))

    null_gate = null_fpr <= GATE_ALPHA
    de_gate = de_fcr <= GATE_ALPHA
    comp_gate = comp_fcr <= GATE_ALPHA
    gates_pass = bool(null_gate and de_gate and comp_gate)

    result = {
        "benchmark_score": benchmark_score,
        "auroc": auroc,
        "sensitivity": sensitivity,
        "null_fpr": null_fpr,
        "de_fcr": de_fcr,
        "comp_fcr": comp_fcr,
        "null_gate": null_gate,
        "de_gate": de_gate,
        "comp_gate": comp_gate,
        "gates_pass": gates_pass,
        "eval_seconds": time.time() - t0,
        "knobs": methodology.get_knobs(),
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
          f"(ranking quality, n=50/100/150)")
    print(f"  sensitivity:    {r['sensitivity']:.6f}   "
          f"(recall at FDR {GATE_ALPHA:.2f})")
    print(f"null_fpr:         {r['null_fpr']:.6f}   "
          f"gate <= {GATE_ALPHA:.2f}  ->  {gate(r['null_gate'])}")
    print(f"de_fcr:           {r['de_fcr']:.6f}   "
          f"gate <= {GATE_ALPHA:.2f}  ->  {gate(r['de_gate'])}")
    print(f"comp_fcr:         {r['comp_fcr']:.6f}   "
          f"gate <= {GATE_ALPHA:.2f}  ->  {gate(r['comp_gate'])}")
    print(f"gates:            {gate(r['gates_pass'])}")
    print(f"eval_seconds:     {r['eval_seconds']:.1f}")
    print(f"knobs:            {r['knobs']}")
    print("=" * 54)


if __name__ == "__main__":
    evaluate(verbose=True)
