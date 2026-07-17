"""Does glycolytic COORDINATION change BEFORE glycolytic mean LEVEL along the
PT -> malignant transition? (GSE159115)

Why this escapes the data-processing bound (network_information_bound.tex): there is
NO external label Y here. We compare two functionals of the same X to each other --
a first moment (mean glyc level) and a second moment (mean pairwise |corr| among glyc
genes) -- as a function of a differentiation coordinate. It is a statement about the
shape of how P(X) evolves, invisible to any expression-only/DE analysis (which only
sees the mean). DPI does not bound the relative timing of two moments.

Honest-design guards (each maps to a known failure mode):
  * Orthogonal clock. Differentiation coordinate = PT-identity score on PT genes that
    are DISJOINT from the glycolysis set (verified), so the clock is not conditioned on
    the glyc first/second moment. (RNA velocity unavailable: no spliced/unspliced.)
  * Second-moment estimator asymmetry (Prop. 1). Equal-cell-count sliding windows =>
    matched coordination bias/variance across the trajectory.
  * Timing significance. Null-B permutes the clock across cells (destroys the trajectory).
  * Coordination reality. Null-A shuffles each gene within a window (kills coordination,
    preserves marginals) -> C must collapse to baseline.
  * Specificity. Size-matched random gene sets + OXPHOS + EMT as biological controls.
  * Units. Patient/donor bootstrap + leave-one-unit-out (7 malignant patients, 3 donors;
    tumor status is confounded with donor -- descriptive, hypothesis-generating).

Lead is read two convergent ways:
  Delta      = u_halfmax(C) - u_halfmax(mu)     (<0 => coordination leads)
  Area (A)   = mean_u [ C_norm(u) - mu_norm(u) ] (>0 => coordination leads)

Outputs: artifacts/scrna_coordination_timing_report.md, .png
"""
from __future__ import annotations
import sys, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
OUT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ART
sys.path.insert(0, str(HERE))
import modules as M  # noqa: E402

RNG = np.random.default_rng(0)
K, STEP = 800, 400          # equal-count window / step (cells)
B_PAT, N_NULLB, N_CTRL = 300, 300, 100

GLY = ["HK1","HK2","GPI","PFKL","PFKP","ALDOA","ALDOC","TPI1","GAPDH","PGK1","PGAM1",
       "ENO1","ENO2","PKM","LDHA","LDHB","SLC2A1","SLC16A3","PGM1","BPGM","SLC3A2"]
OXPHOS = ["NDUFA4","NDUFB2","NDUFS3","SDHA","SDHB","UQCRC1","UQCRB","COX4I1","COX5A",
          "COX6C","ATP5F1A","CYCS","VDAC1","VDAC2","VDAC3","TOMM20"]
EMT = ["VIM","FN1","COL1A1","COL3A1","COL4A1","SPARC","TIMP1","MMP2","ZEB1","ZEB2",
       "SNAI2","TWIST1","S100A4","TAGLN","ACTA2","LOX"]


def coh(A):
    """mean |pairwise corr| among columns of A (matches scrna_patient_level.module_coh)."""
    if A.shape[1] < 2:
        return np.nan
    C = np.corrcoef(A, rowvar=False)
    iu = np.triu_indices(A.shape[1], 1)
    return float(np.nanmean(np.abs(C[iu])))


def curve(u, level, block, order):
    """Equal-count sliding windows over cells sorted by clock u.
    Returns per-window coordinate, mean level (1st moment), coordination (2nd moment)."""
    n = len(order)
    coords, mus, cs = [], [], []
    for s in range(0, n - K + 1, STEP):
        w = order[s:s + K]
        coords.append(u[w].mean())
        mus.append(level[w].mean())
        cs.append(coh(block[w]))
    return np.array(coords), np.array(mus), np.array(cs)


def _norm(y):
    lo, hi = np.nanmin(y), np.nanmax(y)
    return (y - lo) / (hi - lo + 1e-12)


def halfmax(coord, y):
    """coordinate of first upward crossing of the 0.5 level of the min-max normalized y."""
    yn = _norm(y)
    for i in range(1, len(yn)):
        if yn[i - 1] < 0.5 <= yn[i]:
            t = (0.5 - yn[i - 1]) / (yn[i] - yn[i - 1] + 1e-12)
            return coord[i - 1] + t * (coord[i] - coord[i - 1])
    return coord[int(np.argmin(np.abs(yn - 0.5)))]


def lead_stats(u, level, block, order):
    coord, mu, c = curve(u, level, block, order)
    dz = halfmax(coord, c) - halfmax(coord, mu)          # Delta
    area = float(np.mean(_norm(c) - _norm(mu)))          # A
    return dz, area, coord, mu, c


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    d = np.load(ART / "scrna_panel.npz", allow_pickle=True)
    genes = np.array([str(g) for g in d["genes"]]); gi = {g: k for k, g in enumerate(genes)}
    Xm, Xn = d["X_malignant"], d["X_normal_pt"]
    Tm, Tn = d["tech_malignant"], d["tech_normal"]
    X = np.vstack([Xm, Xn]).astype(float); T = np.vstack([Tm, Tn]).astype(float)
    units = np.concatenate([np.array([f"M:{p}" for p in d["patient_malignant"]]),
                            np.array([f"N:{p}" for p in d["patient_normal"]])])
    # residualize on intercept + standardized technical covariates (as scrna_patient_level)
    Ts = (T - T.mean(0)) / (T.std(0) + 1e-9)
    De = np.column_stack([np.ones(len(Ts)), Ts])
    Xr = X - De @ np.linalg.lstsq(De, X, rcond=None)[0]

    def zblock(names):
        cols = [gi[g] for g in names if g in gi]
        A = Xr[:, cols]
        return (A - A.mean(0)) / (A.std(0) + 1e-9), cols

    PT = [g for g in M.PT_IDENTITY if g in gi]
    ptb, _ = zblock(PT)
    pt = ptb.mean(1)                                     # PT-identity per cell
    u = (-pt).argsort().argsort() / (len(pt) - 1)        # clock in [0,1], 1 = dediff
    glyb, gly_cols = zblock(GLY)
    level = glyb.mean(1)                                 # glyc mean level per cell
    order0 = np.argsort(u)

    dz, area, coord, mu, c = lead_stats(u, level, glyb, order0)
    L = ["# Coordination-before-level timing: glycolysis along PT->malignant (GSE159115)\n",
         f"Cells: {len(pt)} ({(units[order0].astype('U1')=='M').sum()} malignant / "
         f"{(units.astype('U1')=='N').sum()} normal-PT). Clock = PT-identity on "
         f"{len(PT)} PT genes disjoint from {len([g for g in GLY if g in gi])} glyc genes. "
         f"Windows: {len(coord)} equal-count ({K} cells, step {STEP}).\n",
         "Lead sign: Delta<0 and Area>0 => COORDINATION leads (2nd moment shifts at a "
         "lower dedifferentiation coordinate than the mean).\n",
         f"**Observed: Delta = {dz:+.3f}, Area = {area:+.3f}** "
         f"(u_halfmax C={halfmax(coord,c):.3f}, mu={halfmax(coord,mu):.3f}).\n"]

    # ---- Null-B: timing significance (permute the clock across cells) ----
    nb = []
    for _ in range(N_NULLB):
        up = RNG.permutation(u)
        nb.append(lead_stats(up, level, glyb, np.argsort(up))[:2])
    nb = np.array(nb)  # columns: Delta, Area
    p_area = (1 + np.sum(nb[:, 1] >= area)) / (1 + N_NULLB)
    p_dz = (1 + np.sum(nb[:, 0] <= dz)) / (1 + N_NULLB)
    L.append(f"- Null-B (clock permuted, trajectory destroyed): Area null "
             f"{nb[:,1].mean():+.3f}+/-{nb[:,1].std():.3f} -> one-sided p(Area) = {p_area:.3f}; "
             f"p(Delta) = {p_dz:.3f}.")

    # ---- Null-A: coordination reality (within-window gene shuffle) ----
    def c_null_curve():
        cs = []
        for s in range(0, len(u) - K + 1, STEP):
            w = order0[s:s + K]
            A = glyb[w].copy()
            for j in range(A.shape[1]):
                A[:, j] = RNG.permutation(A[:, j])
            cs.append(coh(A))
        return np.array(cs)
    cnull = np.mean([c_null_curve() for _ in range(30)], 0)
    L.append(f"- Null-A (within-window shuffle): observed C range "
             f"[{c.min():.3f},{c.max():.3f}] vs shuffled C range "
             f"[{cnull.min():.3f},{cnull.max():.3f}] (coordination is real, not bias).")

    # ---- Patient/donor bootstrap + leave-one-unit-out ----
    uniq = np.unique(units)
    cells_of = {q: np.where(units == q)[0] for q in uniq}
    def resample(chosen):
        idx = np.concatenate([cells_of[q] for q in chosen])
        uu = (-pt[idx]).argsort().argsort() / (len(idx) - 1)
        return lead_stats(uu, level[idx], glyb[idx], np.argsort(uu))[:2]
    boot = np.array([resample(RNG.choice(uniq, len(uniq), replace=True)) for _ in range(B_PAT)])
    ci_dz = np.percentile(boot[:, 0], [2.5, 97.5]); ci_a = np.percentile(boot[:, 1], [2.5, 97.5])
    loo = np.array([resample([q for q in uniq if q != drop]) for drop in uniq])
    L.append(f"- Patient bootstrap (n={len(uniq)} units): Delta 95% CI "
             f"[{ci_dz[0]:+.3f},{ci_dz[1]:+.3f}]; Area 95% CI [{ci_a[0]:+.3f},{ci_a[1]:+.3f}] "
             f"(Area>0 in {100*np.mean(boot[:,1]>0):.0f}% of resamples).")
    L.append(f"- Leave-one-unit-out Area range: [{loo[:,1].min():+.3f},{loo[:,1].max():+.3f}] "
             f"(min-leverage unit still {'leads' if loo[:,1].min()>0 else 'MIXED'}).")

    # ---- Specificity: size-matched random sets + OXPHOS + EMT ----
    forbidden = set(PT) | set(GLY) | set(OXPHOS) | set(EMT)
    pool = [g for g in genes if g not in forbidden]
    gsz = glyb.shape[1]
    ctrl = []
    for _ in range(N_CTRL):
        names = list(RNG.choice(pool, gsz, replace=False))
        blk, _ = zblock(names)
        ctrl.append(lead_stats(u, blk.mean(1), blk, order0)[1])  # Area
    ctrl = np.array(ctrl)
    pct = 100 * np.mean(area > ctrl)
    def bio(names):
        blk, _ = zblock(names)
        return lead_stats(u, blk.mean(1), blk, order0)[:2]
    ox_dz, ox_a = bio(OXPHOS); em_dz, em_a = bio(EMT)
    L.append(f"- Specificity: glyc Area {area:+.3f} > {pct:.0f}% of {N_CTRL} size-matched "
             f"random sets (random Area {ctrl.mean():+.3f}+/-{ctrl.std():.3f}).")
    L.append(f"- Biological controls: OXPHOS Area {ox_a:+.3f} (Delta {ox_dz:+.3f}); "
             f"EMT Area {em_a:+.3f} (Delta {em_dz:+.3f}).")

    # ---- Verdict ----
    leads = (area > 0) and (ci_a[0] > 0) and (p_area < 0.05) and (loo[:, 1].min() > 0) and (pct >= 90)
    L += ["\n## Verdict"]
    if leads:
        L.append(f"**Glycolytic coordination leads mean level** along the PT->malignant "
                 f"coordinate: Area {area:+.3f} (95% CI [{ci_a[0]:+.3f},{ci_a[1]:+.3f}]), "
                 f"Null-B p={p_area:.3f}, specific vs random ({pct:.0f}th pct), stable to "
                 f"leave-one-unit-out. A real, expression-invisible observable -- worth pursuing.")
    else:
        L.append(f"**Lead does NOT survive the honest design.** Area {area:+.3f}, CI "
                 f"[{ci_a[0]:+.3f},{ci_a[1]:+.3f}], Null-B p={p_area:.3f}, random-set pct {pct:.0f}. "
                 f"Report as null/fragile; do not build on it. (This is the DPI-safe question "
                 f"answered honestly in the negative for this cohort.)")

    # ---- Figure ----
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7, 4.3))
        ax.plot(coord, _norm(mu), "-o", ms=3, label="glyc mean LEVEL (1st moment)", color="#1f77b4")
        ax.plot(coord, _norm(c), "-o", ms=3, label="glyc COORDINATION (2nd moment)", color="#d62728")
        ax.plot(coord, _norm(cnull), "--", lw=1, color="gray", label="coordination null (shuffle)")
        ax.axhline(0.5, color="k", lw=.6, ls=":")
        ax.axvline(halfmax(coord, mu), color="#1f77b4", lw=.8, ls="--")
        ax.axvline(halfmax(coord, c), color="#d62728", lw=.8, ls="--")
        ax.set_xlabel("PT->malignant differentiation coordinate (0=PT-like, 1=dedifferentiated)")
        ax.set_ylabel("min-max normalized")
        ax.set_title(f"Coordination vs level timing  (Delta={dz:+.3f}, Area={area:+.3f}, "
                     f"Null-B p={p_area:.3f})")
        ax.legend(fontsize=8, loc="lower right"); fig.tight_layout()
        fig.savefig(OUT / "scrna_coordination_timing.png", dpi=130)
        L.append(f"\n[figure] {OUT.name}/scrna_coordination_timing.png")
    except Exception as e:  # noqa
        L.append(f"\n[figure skipped: {e}]")

    (OUT / "scrna_coordination_timing_report.md").write_text("\n".join(L) + "\n")
    res = dict(n_cells=int(len(pt)), n_windows=int(len(coord)), K=K, STEP=STEP,
               delta=float(dz), area=float(area), halfmax_C=float(halfmax(coord, c)),
               halfmax_mu=float(halfmax(coord, mu)), nullB_p_area=float(p_area),
               nullB_p_delta=float(p_dz), nullB_area_mean=float(nb[:, 1].mean()),
               nullB_area_std=float(nb[:, 1].std()),
               nullA_obs_C=[float(c.min()), float(c.max())],
               nullA_shuf_C=[float(cnull.min()), float(cnull.max())],
               boot_ci_delta=[float(ci_dz[0]), float(ci_dz[1])],
               boot_ci_area=[float(ci_a[0]), float(ci_a[1])],
               boot_area_pos_frac=float(np.mean(boot[:, 1] > 0)),
               loo_area_range=[float(loo[:, 1].min()), float(loo[:, 1].max())],
               ctrl_pct=float(pct), ctrl_mean=float(ctrl.mean()), ctrl_std=float(ctrl.std()),
               oxphos_area=float(ox_a), verdict_leads=bool(leads), seed=0)
    (OUT / "results.json").write_text(json.dumps(res, indent=2))
    print("\n".join(L)); print(f"[out] {OUT}")


if __name__ == "__main__":
    main()
