# program.md — autoresearch loop for the silent-shifter methodology

This is the instruction file for an autoresearch agent, modelled on Karpathy's
`autoresearch` repo. Point a coding agent at this file in this directory and it
will autonomously improve the network-rewiring methodology.

## The setup

Three roles, exactly as in `autoresearch`:

| file              | role                          | who edits it          |
|-------------------|-------------------------------|-----------------------|
| `benchmark.py`    | frozen evaluation + gates     | **never edited**      |
| `simulate.py`     | frozen synthetic data         | **never edited**      |
| `score.py`        | frozen scoring helpers        | **never edited**      |
| `methodology.py`  | the silent-shifter detector   | **the agent edits this, and only this** |
| `results.tsv`     | experiment log                | appended, not committed |

The goal: **maximise `benchmark_score`** (`0.5*AUROC + 0.5*sensitivity` for
detecting planted silent shifters) reported by `python benchmark.py`, while
keeping both gates green. The evaluation is deterministic and takes well under
a minute, so expect many experiments per hour.

## Hard rules (the integrity guardrails)

These are non-negotiable. They are the reason this loop is method development
and not automated p-hacking.

1. **Edit `methodology.py` only.** Never touch `benchmark.py`, `simulate.py`,
   or `score.py`. If a change only helps by editing those, it does not count.
2. **The gates are absolute.** A run with `gates: FAIL` is INVALID no matter
   how high its `benchmark_score`. Discard it. The gates are:
   - `null_fpr` <= 0.10 — on data with nothing rewired, the method must not
     manufacture silent-shifter calls.
   - `de_fcr` <= 0.10 — loud differentially-expressed genes must not be called
     as silent shifters (a DE gene is not "silent").
   - `comp_fcr` <= 0.10 — composition-confounder genes must not be called as
     silent shifters.
3. **Never tune against real data.** This loop only ever sees synthetic data
   with known planted truth. Real ccRCC data (TCGA KIRC / CPTAC) is touched
   only *after* the methodology is frozen, and is never used to pick knobs.
4. **Simplicity criterion.** All else equal, simpler wins. A tiny score gain
   that adds hacky complexity is not worth it; a simplification that holds the
   score is a win.

## What is fair game in `methodology.py`

Everything: the knobs at the top (`TOPK`, `N_PERM`, `USE_FISHER_Z`,
`CENTER_WITHIN_CONDITION`, `FDR_ALPHA`, `DE_ALPHA`), the rewiring statistic
itself, the skeleton construction, the permutation / FDR scheme (e.g. a pooled
or analytic null for finer p-value resolution), adding a LIONESS single-sample
or node2vec embedding layer, the DE test, the silent-shifter decision rule.

## The experiment loop

Work on a dedicated branch, e.g. `autoresearch/<date>`.

LOOP:

1. Look at the git state (current branch / commit).
2. Form one experimental idea and implement it by editing `methodology.py`.
3. `git commit` the change.
4. Run: `python benchmark.py > run.log 2>&1`
5. Read the result: `grep -E "benchmark_score:|gates:" run.log`
6. If the run errored (no `benchmark_score` line), read the traceback, fix if
   trivial, otherwise discard the idea.
7. Append a row to `results.tsv` (tab-separated; do not commit this file).
8. **Keep** the commit if `gates: PASS` **and** `benchmark_score` improved.
   Otherwise `git reset --hard` back to the previous commit.

`results.tsv` columns:

```
commit	benchmark_score	null_fpr	de_fcr	status	description
```

`status` is `keep`, `discard`, or `crash`.

## Stopping

A human stops the loop. When out of ideas: re-read `methodology.py` for new
angles, revisit near-misses, try a more finely-resolved null (the baseline
`sensitivity` is 0 purely because the permutation p-value floor collides with
multiple-testing correction — a pooled or analytic null is the obvious target),
or try a genuinely different statistic (LIONESS single-sample node strength,
node2vec embedding displacement). The score, not the clock, is the judge.
