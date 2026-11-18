"""Tests for the stage 2 analyses: random-effects meta-analysis, probe collapsing, stage rule, partial correlation,
family multiplicity, leave-axis-out composites, swap and flag sets, and categorical covariate helpers."""
import numpy as np
import pandas as pd
import pytest
from scipy import stats

# BCG vaccine trials (Colditz et al. 1994), a standard example. metafor is not installed here; statsmodels and the
# REML estimating equation are the independent checks.
TPOS = np.array([4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27], float)
TNEG = np.array([119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886], float)
CPOS = np.array([11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29], float)
CNEG = np.array([128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825], float)


def bcg():
    y = np.log((TPOS / (TPOS + TNEG)) / (CPOS / (CPOS + CNEG)))
    v = 1 / TPOS - 1 / (TPOS + TNEG) + 1 / CPOS - 1 / (CPOS + CNEG)
    return y, v


def test_dl_and_hartung_knapp_match_statsmodels():
    import meta_re as MR
    from statsmodels.stats.meta_analysis import combine_effects
    y, v = bcg()
    ours = MR.random_effects(y, v, method="DL")
    theirs = combine_effects(y, v, method_re="chi2", use_t=False)
    assert ours["tau2"] == pytest.approx(theirs.tau2, rel=1e-6)
    assert ours["mu"] == pytest.approx(theirs.mean_effect_re, rel=1e-6)
    frame = combine_effects(y, v, method_re="chi2", use_t=True).summary_frame()
    wls = frame.loc["random effect wls"]  # Hartung-Knapp is the WLS scale correction on k-1 df
    assert ours["ci_hk"][0] == pytest.approx(wls["ci_low"], rel=1e-6)
    assert ours["ci_hk"][1] == pytest.approx(wls["ci_upp"], rel=1e-6)


def test_reml_solves_its_estimating_equation():
    import meta_re as MR
    y, v = bcg()
    tau2 = MR.tau2_reml(y, v)
    assert tau2 > 0.2
    w = 1 / (v + tau2)
    mu = (w * y).sum() / w.sum()
    score = -0.5 * w.sum() + 0.5 * ((w ** 2) * (y - mu) ** 2).sum() + 0.5 * (w ** 2).sum() / w.sum()
    assert abs(score) < 1e-3


def test_reml_returns_zero_for_homogeneous_effects():
    import meta_re as MR
    y = np.array([0.5, 0.5001, 0.4999, 0.5])
    v = np.array([0.1, 0.2, 0.15, 0.05])
    assert MR.tau2_reml(y, v) == 0.0
    r = MR.random_effects(y, v, method="REML")
    assert r["mu"] == pytest.approx(MR.fixed_effect(y, v)[0])
    assert r["I2"] == 0.0


def test_i_squared_equal_variances_is_q_form():
    import meta_re as MR
    rng = np.random.default_rng(3)
    y = rng.normal(0, 1, 12)
    v = np.full(12, 0.05)
    tau2 = MR.tau2_dl(y, v)
    q, df, _ = MR.q_statistic(y, v)
    assert MR.i_squared(y, v, tau2) == pytest.approx((q - df) / q, rel=1e-9)


def test_q_profile_interval_covers_estimate_and_uses_chi_square():
    import meta_re as MR
    y, v = bcg()
    tau2 = MR.tau2_reml(y, v)
    lo, hi = MR.tau2_q_profile(y, v)
    assert lo < tau2 < hi
    w = 1 / (v + hi)
    mu = (w * y).sum() / w.sum()
    assert (w * (y - mu) ** 2).sum() == pytest.approx(stats.chi2.ppf(0.025, y.size - 1), rel=1e-4)


def test_prediction_interval_rules():
    import meta_re as MR
    y, v = bcg()
    r = MR.random_effects(y, v)
    half = stats.t.ppf(0.975, y.size - 2) * np.sqrt(r["tau2"] + r["se_wald"] ** 2)
    assert r["pi"][1] - r["mu"] == pytest.approx(half)
    assert r["pi"][0] < r["ci_wald"][0] and r["pi"][1] > r["ci_wald"][1]
    two = MR.random_effects(y[:2], v[:2])
    assert np.isnan(two["pi"][0])


def test_spearman_fisher_variance_is_near_empirical():
    import meta_re as MR
    rng = np.random.default_rng(1)
    values = []
    for _ in range(4000):
        a = rng.normal(size=40)
        b = 0.5 * a + rng.normal(size=40)
        values.append(np.arctanh(stats.spearmanr(a, b).statistic))
    assert np.var(values) == pytest.approx(float(MR.spearman_z_var(40)), rel=0.1)


@pytest.mark.parametrize("tnm,high", [("pT1aN0M0", 0), ("pT1bN0M0", 0), ("pT2N0M0", 0), ("pT3aN0M0", 1), ("pT1aN0M1", 1), ("pT2N1M1", 1), ("pT1aN2M1", 1), ("pT3aN2M0", 1), ("pT4N0M1", 1), ("pT3bN1M0", 1), ("pT2N1M0", 1), ("pT1aN1M0", 1)])
def test_stage_high_rule(tnm, high):
    import s2a_third_cohort as S
    assert S.stage_high_from_tnm(tnm) == high


@pytest.mark.parametrize("tnm,group", [("pT1aN0M0", 1), ("pT2N0M0", 2), ("pT3aN0M0", 3), ("pT3bN1M0", 3), ("pT3aN2M0", 4), ("pT1aN0M1", 4), ("pT4N0M1", 4)])
def test_stage_group_rule_agrees_with_binary(tnm, group):
    import s2a_third_cohort as S
    import s2e_extra as E
    assert E.stage_group_from_tnm(tnm) == group
    assert S.stage_high_from_tnm(tnm) == (1.0 if group >= 3 else 0.0)


def test_probe_rule_keeps_highest_mean_and_breaks_ties_alphabetically():
    import s2a_third_cohort as S
    samples = ["s1", "s2"]
    per_probe = pd.DataFrame({"s1": [1.0, 5.0, 3.0, 3.0], "s2": [1.0, 7.0, 3.0, 3.0], "gene": ["G", "G", "H", "H"]}, index=["p1", "p2", "p9", "p3"])
    best, averaged, table, chosen = S.collapse_probes(per_probe, samples)
    assert best.loc["s1", "G"] == 5.0
    assert chosen.set_index("gene").loc["H", "probe"] == "p3"
    assert averaged.loc["s2", "G"] == pytest.approx(4.0)


def test_module_score_is_scale_invariant_to_log_base():
    """The spec reads the matrix as log2 from its range. Gene-wise z-scores do not depend on the log base."""
    import modules as mod
    rng = np.random.default_rng(2)
    frame = pd.DataFrame(rng.normal(8, 2, size=(30, 5)), columns=list("ABCDE"))
    a = mod.module_score(frame, list("ABCDE"))
    b = mod.module_score(frame * np.log(2), list("ABCDE"))
    assert np.allclose(a, b, atol=1e-6)


def test_partial_r_matches_regression_residuals_and_pearson():
    import s2c_module_axes as C
    rng = np.random.default_rng(4)
    z = rng.normal(size=(200, 2))
    a = z[:, 0] + rng.normal(size=200)
    b = z[:, 0] - z[:, 1] + 0.3 * a + rng.normal(size=200)
    assert C.partial_r(a, b) == pytest.approx(np.corrcoef(a, b)[0, 1])
    design = np.column_stack([np.ones(200), z])
    ra = a - design @ np.linalg.lstsq(design, a, rcond=None)[0]
    rb = b - design @ np.linalg.lstsq(design, b, rcond=None)[0]
    assert C.partial_r(a, b, z) == pytest.approx(np.corrcoef(ra, rb)[0, 1])


def test_by_is_bh_times_harmonic_sum_and_bh_is_monotone():
    import s2c_module_axes as C
    p = np.array([0.001, 0.01, 0.02, 0.5, 0.9])
    bh = C.bh(p)
    assert bh[0] == pytest.approx(0.005)
    assert (np.diff(bh[np.argsort(p)]) >= 0).all()
    assert C.by(p)[0] == pytest.approx(0.005 * (1 + 1 / 2 + 1 / 3 + 1 / 4 + 1 / 5))


def test_infiltration_drops_tested_axis_genes_and_avoids_the_mirror():
    import modules as mod
    import s2c_module_axes as C
    genes = sorted(set(mod.IMMUNE) | set(mod.STROMAL))
    index = {g: i for i, g in enumerate(genes)}
    rng = np.random.default_rng(5)
    zmat = rng.normal(size=(100, len(genes)))
    # With the immune axis under test nothing of the immune component is left, so the covariate is the stromal score alone.
    only_stromal = C.infiltration(zmat, index, set(mod.IMMUNE))
    assert np.allclose(only_stromal, C.z1(zmat[:, [index[g] for g in mod.STROMAL]].mean(1)))
    both = C.infiltration(zmat, index, set())
    expected = (C.z1(zmat[:, [index[g] for g in mod.IMMUNE]].mean(1)) + C.z1(zmat[:, [index[g] for g in mod.STROMAL]].mean(1))) / 2
    assert np.allclose(both, expected)
    # A tested axis that shares one gene with the immune set removes that gene only.
    shared = mod.IMMUNE[0]
    partly = C.infiltration(zmat, index, {shared})
    kept = [index[g] for g in mod.IMMUNE if g != shared]
    expected = (C.z1(zmat[:, kept].mean(1)) + C.z1(zmat[:, [index[g] for g in mod.STROMAL]].mean(1))) / 2
    assert np.allclose(partly, expected)


def test_axis_family_covers_every_gene_set_once():
    import modules as mod
    import s2c_module_axes as C
    members = [a for f in C.FAMILIES.values() for a in f]
    assert len(members) == len(set(members)) == 20
    assert set(members) <= set(C.GENE_SETS)
    assert "pt_identity" not in members


def test_no_pt_gene_in_any_axis():
    import modules as mod
    import s2c_module_axes as C
    for axis in (a for f in C.FAMILIES.values() for a in f):
        assert not set(C.GENE_SETS[axis]) & set(mod.PT_DIFFERENTIATION_NO_FBP1)


def test_swap_and_flag_sets(monkeypatch, tmp_path):
    import s2d_flag_swap as D
    table = pd.DataFrame(dict(flag_non_ccrcc_phenotype=[True, True, False, False]), index=[D.SWAP, "P2", "P3", "P4"])
    directory = tmp_path / "d02a_nephron_index"
    directory.mkdir()
    table.to_csv(directory / "tumor_table_TCGA.csv")
    monkeypatch.setattr(D, "OUT_ROOT", tmp_path)
    tumor = pd.DataFrame({"G1": [1.0, 2.0, 3.0, 4.0]}, index=[D.SWAP, "P2", "P3", "P4"])
    normal = pd.DataFrame({"G1": [9.0, 8.0]}, index=[f"{D.SWAP}-11A", "P9-11A"])
    sets, flagged, barcode = D.tcga_sets(tumor, normal)
    assert barcode == f"{D.SWAP}-11A"
    assert set(flagged) == {D.SWAP, "P2"}
    assert sets["D TCGA-CW-5591 uses -11A RNA"].loc[D.SWAP, "G1"] == 9.0
    assert D.SWAP not in sets["B flagged excluded"].index
    assert D.SWAP not in sets["C TCGA-CW-5591 excluded"].index
    e = sets["E flagged excluded, TCGA-CW-5591 uses -11A RNA"]
    assert list(e.index) == [D.SWAP, "P3", "P4"] and e.loc[D.SWAP, "G1"] == 9.0
    assert tumor.loc[D.SWAP, "G1"] == 1.0  # the input frame is not modified


def test_merge_sparse_moves_a_zero_event_level_inward():
    import s2e_extra as E
    frame = pd.DataFrame(dict(grade4=[1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0], os_event=[0, 0, 1, 0, 1, 0, 0, 0]))
    merged, notes = E.merge_sparse(frame, "grade4")
    assert sorted(merged.grade4.unique()) == [2.0, 3.0]
    assert any("1.0 into 2.0" in note for note in notes) and any("4.0 into 3.0" in note for note in notes)


def test_site_cox_with_fixed_linear_predictor_recovers_planted_effect():
    from lifelines import CoxPHFitter
    rng = np.random.default_rng(7)
    n = 4000
    pt, lp = rng.normal(size=n), rng.normal(size=n)
    time = rng.exponential(1 / np.exp(-0.45 * pt + 1.0 * lp))
    cens = rng.exponential(1.5, n)
    frame = pd.DataFrame(dict(pt=pt, lp=lp, os_time=np.minimum(time, cens), os_event=(time <= cens).astype(float)))
    fitted = CoxPHFitter().fit(frame, "os_time", "os_event").params_
    assert fitted["pt"] == pytest.approx(-0.45, abs=0.07)
    assert fitted["lp"] == pytest.approx(1.0, abs=0.08)


def test_firth_information_gives_a_usable_standard_error():
    import s2b_site_heterogeneity as B
    from lifelines import CoxPHFitter
    rng = np.random.default_rng(9)
    n = 300
    pt, other = rng.normal(size=n), rng.normal(size=n)
    time = rng.exponential(1 / np.exp(-0.5 * pt))
    cens = rng.exponential(1.0, n)
    frame = pd.DataFrame(dict(pt=pt, other=other, os_time=np.minimum(time, cens), os_event=(time <= cens).astype(float)))
    beta, se = B.firth_log_hr(frame, ["pt", "other"])
    summary = CoxPHFitter().fit(frame, "os_time", "os_event").summary.loc["pt"]
    assert beta == pytest.approx(summary["coef"], abs=0.03)
    assert se == pytest.approx(summary["se(coef)"], rel=0.05)


class _FakeSlide:
    """Pixel value encodes the level-0 coordinate, so geometry can be read back from the output."""

    def read_region(self, location, level, size):
        from PIL import Image
        x, y = location
        w, h = size
        xs, ys = np.meshgrid(np.arange(x, x + w), np.arange(y, y + h))
        array = np.stack([xs % 251, ys % 251, np.zeros_like(xs), np.full_like(xs, 255)], axis=-1).astype(np.uint8)
        return Image.fromarray(array, "RGBA")


def test_tile_contexts_are_four_corners_at_the_model_scale():
    import s2f_slide_texture as F
    contexts = F.tile_contexts(_FakeSlide(), 1000, 2000, 448, 0.25)
    assert len(contexts) == 4 and all(c.shape == (256, 256, 3) for c in contexts)
    assert contexts[0][0, 0, 0] == 1000 % 251 and contexts[0][0, 0, 1] == 2000 % 251
    assert contexts[1][0, 0, 0] == (1000 + 192) % 251 and contexts[1][0, 0, 1] == 2000 % 251
    assert contexts[2][0, 0, 0] == 1000 % 251 and contexts[2][0, 0, 1] == (2000 + 192) % 251
    assert contexts[3][255, 255, 0] == (1000 + 447) % 251 and contexts[3][255, 255, 1] == (2000 + 447) % 251


def test_tile_contexts_resample_a_half_micron_slide_to_the_same_field():
    import s2f_slide_texture as F
    contexts = F.tile_contexts(_FakeSlide(), 0, 0, 224, 0.5)
    assert all(c.shape == (256, 256, 3) for c in contexts)
    # The canvas spans 224 level-0 pixels in 448 output pixels, so the last column of the last corner is near pixel 223.
    assert abs(int(contexts[3][255, 255, 0]) - 223) <= 1


def test_partial_spearman_removes_a_shared_share():
    import s2f_analysis as A
    rng = np.random.default_rng(11)
    share = rng.normal(size=400)
    a = share + 0.1 * rng.normal(size=400)
    b = share + 0.1 * rng.normal(size=400)
    X = np.column_stack([share, rng.normal(size=400)])
    assert stats.spearmanr(a, b).statistic > 0.9
    assert abs(A.partial_spearman(a, b, X)) < 0.2


def test_restricted_oof_refuses_a_site_that_crosses_folds():
    import s2f_analysis as A
    rng = np.random.default_rng(12)
    patients = [f"P{i}" for i in range(40)]
    assignments = pd.DataFrame(dict(patient=patients, tss=[f"S{i % 8}" for i in range(40)], repeat=0, fold=[i % 3 for i in range(40)]))
    X, y = rng.normal(size=(40, 5)), rng.normal(size=40)
    with pytest.raises(ValueError):
        A.restricted_oof(X, y, patients, assignments)
    assignments["fold"] = [int(s[1:]) % 2 for s in assignments.tss]
    assert A.restricted_oof(X, y, patients, assignments).shape == (40,)


def test_reml_against_documented_bcg_example():
    """Values match the output printed in the metafor documentation for this data set, as recalled. They were not retrieved through a tool,
    so the statsmodels and estimating-equation tests above are the independent checks and this one is a regression guard."""
    import meta_re as MR
    y, v = bcg()
    r = MR.random_effects(y, v, method="REML")
    assert r["mu"] == pytest.approx(-0.7145, abs=5e-4)
    assert r["se_wald"] == pytest.approx(0.1798, abs=5e-4)
    assert r["tau2"] == pytest.approx(0.3132, abs=5e-4)
    assert r["I2"] == pytest.approx(0.9222, abs=5e-4)
    assert r["Q"] == pytest.approx(152.233, abs=5e-3)
