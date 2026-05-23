# methodology_benchmark

Phase 1 of the autoresearch effort: a **synthetic ground-truth benchmark** for
the RRRM-2 network-rewiring methodology.

## Why this exists

The autoresearch idea is to let an agent iterate autonomously on the network
methodology (the node2vec / LIONESS / edge-rewiring stack) the way Karpathy's
`autoresearch` repo lets an agent iterate on a training script. That only works
if there is a **fast, automated, ungameable metric** — the analogue of
`autoresearch`'s `val_bpb`.

A metric based on a real-data outcome (discovery counts, p-values, recurrence)
cannot be that metric: an agent optimising it would simply be an automated
p-hacking loop, which is exactly what the RRRM-2 manuscript's rigor remediation
removed. The only safe objective is performance against **known planted truth**
on synthetic data. That is what this directory provides.

It also answers, directly, the question the kidney project could never answer
about itself: *at what per-bin sample size does this methodology actually
work?* The manuscript states network methods at n=5 are "best treated as
hypothesis-generating annotation" — this benchmark turns that statement into a
measured curve.

## Files

| file                  | role                                                                 |
|-----------------------|----------------------------------------------------------------------|
| `simulate.py`         | Generates two-condition expression matrices with **planted co-expression rewiring**. Marginal mean and variance are held equal across conditions, so the signal is pure rewiring (DE-null). A `null=True` mode plants no rewiring, for false-positive measurement. |
| `reference_method.py` | The **baseline methodology** to be optimised: shared top-k skeleton → per-gene edge-sum rewiring statistic → label-permutation BH-FDR (matches `METHODOLOGY.md` Phase 2/6). Also a differential-expression contrast. |
| `score.py`            | The **frozen metric**: sensitivity and AUROC on signal runs; empirical false-positive rate on null runs. This is the file an autoresearch loop must *not* be allowed to edit. |
| `run_benchmark.py`    | Runs the **sample-size sweep**, writes `results/benchmark_results.csv` and `results/n_sweep.png`. |

In `autoresearch` terms: `score.py` + `simulate.py` are `prepare.py` (frozen);
`reference_method.py` is `train.py` (the agent edits this); the program/loop
instructions are added in the next phase.

## Run it

```bash
cd methodology_benchmark
python3 run_benchmark.py            # full sweep n = 5,10,20,50,100,200
python3 run_benchmark.py --quick    # fast smoke test
```

Dependencies: `numpy`, `scipy`, `matplotlib` only.

## Headline result (baseline method)

From `results/` — 5 repeats per point, 600-gene panel, two planted 30-gene
rewired modules, FDR 0.10:

| n / bin | AUROC | sensitivity @ FDR 0.10 | null FPR |
|--------:|------:|-----------------------:|---------:|
| 5       | 0.52  | 0.00                   | 0.000    |
| 10      | 0.61  | 0.00                   | 0.000    |
| 20      | 0.67  | 0.00                   | 0.000    |
| 50      | 0.92  | 0.00                   | 0.000    |
| 100     | 0.96  | 0.00                   | 0.000    |
| 200     | 0.99  | 0.66                   | 0.000    |

Reading:

* **n = 5 is at chance** (AUROC 0.52). This empirically reproduces the
  manuscript's stated weakness — RRRM-2's n=5-per-cell network results genuinely
  cannot be trusted.
* **Signal detectability (AUROC) climbs steadily** and is strong by n≈50–100 —
  i.e. the cancer-scale regime (TCGA subtypes, n in the hundreds) is where this
  methodology has real power.
* **FDR-significant recovery lags the AUROC badly.** Nothing survives BH-FDR
  until n=200. This is a *real, specific* methodology limitation the benchmark
  surfaced: the permutation p-value floor (1 / (n_perm+1)) collides with BH
  correction over 600 genes, so top genes literally cannot reach q < 0.1
  without far more permutations or an analytic / step-down p-value. This is
  exactly the kind of fixable weakness the autoresearch loop should target.
* **The null false-positive rate is ~0 everywhere** — the permutation FDR is
  well-calibrated (here, conservative). The calibration guard works.
* The differential-expression contrast stays at AUROC ≈ 0.5 throughout,
  confirming the planted signal is pure rewiring and not leaked mean shift.

## Next phase

`reference_method.py` becomes the single editable file in an autoresearch-style
loop, with its knobs (topk, permutation count and scheme, FDR method, the
statistic itself, optional LIONESS single-sample / node2vec layers) exposed.
The loop optimises it against this frozen benchmark — the obvious first win
being the FDR-resolution problem above. `score.py` and `simulate.py` stay
frozen as the ground truth.
