# methodology_benchmark — autoresearch harness for the network-rewiring methodology

An autoresearch setup, modelled on Karpathy's `autoresearch` repo, for
autonomously improving the RRRM-2 network-rewiring methodology — and then
applying it to a real question: **which genes are silent shifters of ccRCC
aggressiveness** (rewired in the co-expression network between indolent and
aggressive clear-cell renal cell carcinoma, without being differentially
expressed).

## Why this exists

The autoresearch idea only works with a **fast, automated, ungameable metric** —
the analogue of `autoresearch`'s `val_bpb`. A metric based on a real-data
outcome (discovery counts, p-values, recurrence) cannot be that metric: an
agent optimising it is just an automated p-hacking loop, which is exactly what
the RRRM-2 manuscript's rigor remediation removed. The only safe objective is
performance against **known planted truth** on synthetic data, with hard gates
that forbid the cheap wins. That is what this directory is.

It also answered the question the kidney project could never answer about
itself: *at what per-bin sample size does this methodology work?* — see the
sample-size sweep below.

## The autoresearch harness (Phase 2)

Three roles, exactly as in `autoresearch` (`prepare.py` / `train.py` /
`program.md`):

| file              | role                                              | edited by the loop? |
|-------------------|---------------------------------------------------|---------------------|
| `simulate.py`     | synthetic data: planted DE-null rewiring (silent shifters), loud DE-confounders, background, and a null variant | no — frozen |
| `score.py`        | scoring helpers (AUROC, etc.)                     | no — frozen |
| `benchmark.py`    | the frozen evaluation: one `benchmark_score` (`0.5*AUROC + 0.5*sensitivity`) plus two hard gates (`null_fpr`, `de_fcr`) | no — frozen |
| `methodology.py`  | the silent-shifter detector — skeleton, rewiring statistic, permutation FDR, DE filter | **yes — the only editable file** |
| `program.md`      | the loop instructions + integrity guardrails      | by the human |
| `results.tsv`     | experiment log                                    | appended |

Run one evaluation:

```bash
cd methodology_benchmark
python benchmark.py            # prints benchmark_score + gate status (~8 s)
```

Run the autoresearch loop: point a coding agent at `program.md`.

### The gates — why this is not p-hacking

`benchmark_score` (`0.5*AUROC + 0.5*sensitivity` for detecting planted silent
shifters) is only accepted if **both** gates pass:

* `null_fpr` ≤ 0.10 — on data with nothing rewired, the method must not
  manufacture calls.
* `de_fcr` ≤ 0.10 — loud differentially-expressed genes must not be called as
  silent shifters (enforces the "silent" half of "silent shifter").

A run that fails a gate is INVALID regardless of its score. The only way to
move the score is to genuinely detect planted rewiring.

## The sample-size diagnostic (Phase 1)

`run_benchmark.py` + `reference_method.py` are a standalone diagnostic that
sweeps per-bin sample size and produces `results/n_sweep.png`.

```bash
python run_benchmark.py            # full sweep n = 5,10,20,50,100,200
```

Headline result (baseline edge-sum method, 600-gene panel, FDR 0.10):

| n / bin | AUROC | sensitivity @ FDR | null FPR |
|--------:|------:|------------------:|---------:|
| 5       | 0.52  | 0.00              | 0.000    |
| 20      | 0.67  | 0.00              | 0.000    |
| 50      | 0.92  | 0.00              | 0.000    |
| 100     | 0.96  | 0.00              | 0.000    |
| 200     | 0.99  | 0.66              | 0.000    |

* **n = 5 is at chance** — this empirically reproduces the manuscript's stated
  weakness; RRRM-2's n=5-per-cell network results genuinely cannot be trusted.
* Signal detectability climbs steadily and is strong by n ≈ 50–100 — the
  **cancer-scale regime (TCGA KIRC n≈600, CPTAC ccRCC n≈100–300) is where this
  methodology has real power.**
* FDR-significant *recovery* lags badly: the permutation p-value floor collides
  with multiple-testing correction. This is a real, fixable weakness and the
  obvious first target for the autoresearch loop.
* Null false-positive rate ≈ 0 everywhere — the permutation FDR is calibrated.

## Where this is going

Once the autoresearch loop has produced a methodology that is both powerful
(high `benchmark_score`) and calibrated (gates green), `methodology.py` is
frozen and applied to real data — TCGA KIRC for discovery (n ≈ 600), CPTAC
ccRCC for cross-omic validation (matched RNA / proteome / phosphoproteome,
n ≈ 100–300) — to identify silent shifters of ccRCC aggressiveness. The loop
never sees that real data.
