# Coordination-before-level timing: glycolysis along PT->malignant (GSE159115)

Cells: 11080 (9139 malignant / 1941 normal-PT). Clock = PT-identity on 9 PT genes disjoint from 12 glyc genes. Windows: 26 equal-count (800 cells, step 400).

Lead sign: Delta<0 and Area>0 => COORDINATION leads (2nd moment shifts at a lower dedifferentiation coordinate than the mean).

**Observed: Delta = -0.056, Area = +0.073** (u_halfmax C=0.096, mu=0.152).

- Null-B (clock permuted, trajectory destroyed): Area null -0.009+/-0.098 -> one-sided p(Area) = 0.203; p(Delta) = 0.339.
- Null-A (within-window shuffle): observed C range [0.073,0.227] vs shuffled C range [0.027,0.029] (coordination is real, not bias).
- Patient bootstrap (n=11 units): Delta 95% CI [-0.588,+0.383]; Area 95% CI [-0.267,+0.325] (Area>0 in 65% of resamples).
- Leave-one-unit-out Area range: [-0.055,+0.185] (min-leverage unit still MIXED).
- Specificity: glyc Area +0.073 > 46% of 100 size-matched random sets (random Area +0.072+/-0.146).
- Biological controls: OXPHOS Area +0.070 (Delta -0.113); EMT Area +nan (Delta -0.144).

## Verdict
**Lead does NOT survive the honest design.** Area +0.073, CI [-0.267,+0.325], Null-B p=0.203, random-set pct 46. Report as null/fragile; do not build on it. (This is the DPI-safe question answered honestly in the negative for this cohort.)

[figure] coordination_timing_2026-07-01/scrna_coordination_timing.png
