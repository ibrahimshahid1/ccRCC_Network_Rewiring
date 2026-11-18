"""Focused tests for the statistical remediation (defects D01, D07, D11, D15, D18, D22, D30, and D02 helpers)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
XPS = ROOT / "results" / "hne_pt_morphology" / "runs" / "xps_2026-11-04_v1"


# ---------- D01: leave-self-out reference ----------
def _exchangeable_units(n_units=6, cells=250, genes=60, seed=0):
    """Every unit is drawn from one correlation structure, so no group differs from any other."""
    rng = np.random.default_rng(seed)
    loadings = rng.normal(size=(genes, 5))
    data, labels = [], []
    for unit in range(n_units):
        data.append(rng.normal(size=(cells, 5)) @ loadings.T + rng.normal(size=(cells, genes)))
        labels += [f"U{unit}"] * cells
    return np.vstack(data), np.array(labels)


def _full_skeleton(genes):
    skeleton = np.ones((genes, genes), bool)
    np.fill_diagonal(skeleton, False)
    return skeleton


def test_reference_excludes_own_donor():
    import sc_reference as SR
    assert SR.reference_donors("A", ["A", "B", "C"], "leave_self_out") == ["B", "C"]


def test_leave_self_out_has_no_null_deflation_under_exchangeability():
    """Under exchangeability a normal unit must not look closer to its reference than a malignant unit does."""
    import sc_reference as SR
    X, labels = _exchangeable_units()
    normal = np.isin(labels, ["U0", "U1", "U2"])
    Xn, pn, Xm, pm = X[normal], labels[normal], X[~normal], labels[~normal]
    skeleton = _full_skeleton(X.shape[1])
    R_m, R_n, _, _ = SR.rewiring_matrix(Xm, pm, Xn, pn, skeleton, malignant_mode="leave_self_out", normal_mode="leave_self_out", min_cells=10)
    # Normal units use two donors, malignant units use all three: the normal-unit R must not sit below the malignant one.
    assert R_n.mean() >= R_m.mean() * 0.99


def test_self_inclusive_reference_is_visibly_biased():
    """A control on the simulator: the old estimator deflates normal units, which is the defect."""
    import sc_reference as SR
    X, labels = _exchangeable_units()
    normal = np.isin(labels, ["U0", "U1", "U2"])
    skeleton = _full_skeleton(X.shape[1])
    Zpool = SR.fisher_z(SR.standardized_corr(X[normal]))
    self_inclusive = np.mean([SR.rewiring(SR.standardized_corr(X[labels == u]), Zpool, skeleton).mean() for u in ("U0", "U1", "U2")])
    outside = np.mean([SR.rewiring(SR.standardized_corr(X[labels == u]), Zpool, skeleton).mean() for u in ("U3", "U4", "U5")])
    assert self_inclusive < outside * 0.95


def test_matched_rewiring_excludes_own_donor_and_is_balanced():
    """With exchangeable units the malignant and normal mean rewiring agree on average across simulated cohorts."""
    import sc_reference as SR
    gaps = []
    for seed in range(12):
        X, labels = _exchangeable_units(seed=seed)
        normal = np.isin(labels, ["U0", "U1", "U2"])
        Xm = X[np.isin(labels, ["U3", "U4", "U5"])]
        pm = labels[np.isin(labels, ["U3", "U4", "U5"])].copy()
        pm[pm == "U3"] = "U0"  # a paired donor: its malignant unit must not see normal donor U0 in its reference
        skeleton = _full_skeleton(X.shape[1])
        R_m, R_n, malignant, donors = SR.matched_rewiring(Xm, pm, X[normal], labels[normal], skeleton, np.random.default_rng(seed), unit_cells=200, donor_cells=200, min_cells=10)
        assert "U0" in malignant and "U0" in donors
        gaps.append((R_m.mean() - R_n.mean()) / R_n.mean())
    assert abs(np.mean(gaps)) < 0.03


def test_saved_artifact_reproduces_only_with_self_inclusive_reference():
    panel = ROOT / "ccrcc_analysis/artifacts/scrna_panel.npz"
    if not panel.exists():
        pytest.skip("single-cell panel not on disk")
    import d01_leave_self_out as D
    import methodology as M
    import sc_reference as SR
    genes, Xm, Xn, pm, pn, Xr = D.load()
    skeleton = M.build_skeleton(M.corr_matrix(Xr), 120)
    saved = pd.read_csv(ROOT / "ccrcc_analysis/artifacts/scrna_patient_level_genes.csv").set_index("gene").loc[genes]
    pool = SR.fisher_z(SR.standardized_corr(Xn))
    units = sorted(set(pn))
    R_old = np.array([SR.rewiring(SR.standardized_corr(Xn[pn == d]), pool, skeleton) for d in units if (pn == d).sum() >= 100])
    assert np.allclose(R_old.mean(0), saved.mean_norm_rewiring.to_numpy(), atol=1e-6)
    _, R_new, _, _ = SR.rewiring_matrix(Xm, pm, Xn, pn, skeleton)
    assert R_new.mean() > R_old.mean() * 1.2


def test_exact_p_floor_at_7_versus_3():
    import sc_reference as SR
    assert SR.exact_p_greater(np.arange(10, 17), np.arange(3)) == pytest.approx(1 / 120)


def test_bh_matches_definition():
    import sc_reference as SR
    p = np.array([0.01, 0.04, 0.03, 0.2])
    assert np.allclose(SR.bh(p), [0.04, 0.0533333, 0.0533333, 0.2], atol=1e-6)


# ---------- D22: CV leakage ----------
def test_cv_leakage_check_catches_patient_and_site_crossing():
    import cv
    patients = np.array([f"P{i}" for i in range(6)])
    groups = np.array(["a", "a", "b", "b", "c", "c"])
    with pytest.raises(AssertionError):
        cv.assert_no_leakage(patients, [(np.array([0, 1, 2]), np.array([3, 4, 5]))], groups)


def test_site_splits_never_cross_sites():
    import cv
    patients = np.array([f"P{i}" for i in range(60)])
    groups = np.array([f"S{i % 9}" for i in range(60)])
    for train, test in cv.patient_cv_splits(patients, 3, 2, 0, groups):
        assert not set(groups[train]) & set(groups[test])


def test_saved_folds_have_no_site_leakage():
    assignments = pd.read_csv(XPS / "cv_assignments.csv", dtype={"tss": str})
    assert (assignments.groupby(["repeat", "tss"]).fold.nunique() == 1).all()
    assert (assignments.groupby(["repeat", "patient"]).size() == 1).all()
    import cv
    patients = assignments[assignments["repeat"] == 0].patient.to_numpy()
    splits = cv.splits_from_assignments(patients, assignments)
    assert len(splits) == 25


# ---------- Ridge pipeline ----------
def test_fast_ridge_matches_sklearn_pipeline():
    from sklearn.linear_model import Ridge
    from sklearn.model_selection import GridSearchCV, GroupKFold
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    import fast_ridge as FR
    rng = np.random.default_rng(0)
    n, p = 120, 40
    X = rng.normal(size=(n, p)) + rng.normal(size=(n, 1))
    y = X[:, :5].sum(1) + rng.normal(size=n)
    groups = np.array([f"S{i % 10}" for i in range(n)])
    test = np.flatnonzero(np.isin(groups, ["S0", "S1"]))
    train = np.setdiff1d(np.arange(n), test)
    fold = FR.OuterFold(X, train, test, groups)
    _, pred = fold.predict(y[:, None])
    model = GridSearchCV(make_pipeline(StandardScaler(), Ridge(solver="cholesky")), {"ridge__alpha": FR.ALPHAS}, cv=GroupKFold(n_splits=3), scoring="neg_mean_squared_error")
    expected = model.fit(X[train], y[train], groups=groups[train]).predict(X[test])
    assert np.allclose(pred[:, 0], expected, atol=1e-6)


def test_within_site_permutation_keeps_site_multisets():
    import d09_d11_ridge as D
    y = np.arange(30.0)
    groups = np.array(["a"] * 10 + ["b"] * 20)
    shuffled = D.within_site_permutation(y, groups, np.random.default_rng(0))
    assert sorted(shuffled[:10]) == sorted(y[:10]) and sorted(shuffled[10:]) == sorted(y[10:])
    assert not np.array_equal(shuffled, y)


# ---------- Cox on a planted effect (D07, D22) ----------
def _simulate_cox(n, beta, seed=0, censor_rate=0.05):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(n, 2))
    event_time = rng.exponential(np.exp(-(x @ beta)))
    censor = rng.exponential(1 / censor_rate, n)
    return x, np.minimum(event_time, censor), (event_time <= censor).astype(float)


def test_lifelines_cox_recovers_planted_effect():
    from lifelines import CoxPHFitter
    x, time, event = _simulate_cox(1500, np.array([-0.5, 0.3]))
    frame = pd.DataFrame(x, columns=["a", "b"]).assign(time=time, event=event)
    params = CoxPHFitter().fit(frame, "time", "event").params_
    assert params["a"] == pytest.approx(-0.5, abs=0.1)
    assert params["b"] == pytest.approx(0.3, abs=0.1)


def test_firth_cox_recovers_planted_effect_and_interval_covers():
    import firth_cox as FC
    beta_true = np.array([-0.5, 0.3])
    x, time, event = _simulate_cox(400, beta_true, seed=3)
    beta, lo, hi, full = FC.profile_interval(x, time, event, 0)
    assert lo < beta_true[0] < hi
    assert abs(beta - beta_true[0]) < 0.25
    assert beta < 0


def test_firth_stays_finite_under_separation():
    import firth_cox as FC
    rng = np.random.default_rng(0)
    x = np.column_stack([np.r_[np.ones(10), np.zeros(30)], rng.normal(size=40)])
    time = np.r_[rng.uniform(0.1, 1, 10), rng.uniform(1, 5, 30)]
    event = np.r_[np.ones(10), np.zeros(30)]
    beta, _ = FC.fit(x, time, event)
    assert np.isfinite(beta).all() and abs(beta[0]) < 20


# ---------- CPTAC filtering and scale (D30) ----------
@pytest.fixture
def tiny_cptac(tmp_path):
    frame = pd.DataFrame({"Name": ["Database_ID", "Patient_ID", "T1", "T2", "T3", "T1.N"], "A": ["e", None, 100.0, 300.0, 700.0, 9000.0], "B": ["e", None, 400.0, 200.0, 100.0, 1000.0]})
    frame.to_csv(tmp_path / "transcriptomics.csv", index=False)
    frame.to_csv(tmp_path / "proteomics.csv", index=False)
    return tmp_path


def test_cptac_loader_drops_normal_rows(tiny_cptac):
    from cptac_io import load_omic
    result, present = load_omic("proteomics.csv", ["A", "B", "C"], root=tiny_cptac)
    assert present == ["A", "B"]
    assert list(result.index) == ["T1", "T2", "T3"]


def test_cptac_rna_is_log2_tpm(tiny_cptac):
    from cptac_io import load_omic
    result, _ = load_omic("transcriptomics.csv", ["A", "B"], root=tiny_cptac)
    # T1 has totals 500, so A = 100 / 500 * 1e6 = 200000 TPM.
    assert result.loc["T1", "A"] == pytest.approx(np.log2(200000 + 1))


def test_cptac_real_file_is_linear_and_loader_scales_it():
    path = ROOT / "ccrcc_data/cptac_ccrcc/transcriptomics.csv"
    if not path.exists():
        pytest.skip("CPTAC RNA not on disk")
    from cptac_io import load_omic
    linear, _ = load_omic("transcriptomics.csv", ["GAPDH"], rna_scale="linear")
    logged, _ = load_omic("transcriptomics.csv", ["GAPDH"])
    assert linear.GAPDH.median() > 100
    assert 8 < logged.GAPDH.median() < 16
    assert not linear.index.str.endswith(".N").any()


# ---------- D18: tie-aware ranks ----------
def test_spearman_to_ref_handles_ties():
    import buttner_headtohead as BH
    rng = np.random.default_rng(0)
    ref = np.round(rng.normal(size=200), 0)
    X = np.round(ref[None, :] + rng.normal(size=(5, 200)), 0)
    expected = [stats.spearmanr(row, ref).statistic for row in X]
    assert np.allclose(BH.spearman_to_ref(X, ref), expected, atol=1e-6)


# ---------- D15: tautology and self-inclusive amplitude ----------
@pytest.fixture
def toy_modules():
    rng = np.random.default_rng(0)
    genes = [f"g{i}" for i in range(40)]
    factor = rng.normal(size=300)
    expr = pd.DataFrame(rng.normal(size=(300, 40)) + factor[:, None], columns=genes)
    defs = {"hif_target": genes[:5], "glycolysis": genes[3:9], "oxphos_tca": genes[9:13], "fatty_acid_oxidation": genes[13:17],
            "mtorc1": genes[17:21], "nutrient_stress_upr": genes[21:25], "vegf_ligand_hypoxia": genes[2:6], "immune": genes[25:30], "stromal": genes[30:35]}
    return expr, defs


def test_infiltration_adjustment_has_no_algebraic_mirror(toy_modules):
    import module_axes as MA
    import modules as mod
    expr, defs = toy_modules
    scores = pd.DataFrame({n: mod.module_score(expr, g) for n, g in defs.items()})
    scores["immune_stromal_infiltration_score"] = (MA.z(scores["immune"]) + MA.z(scores["stromal"])) / 2
    pt = pd.Series(np.random.default_rng(1).normal(size=len(expr))) + scores["immune"] * 0.3
    r_i, _ = MA.partial_corr(pt.to_numpy(), scores["immune"].to_numpy(), MA.infiltration_covariate(scores, "immune").to_numpy()[:, None])
    r_s, _ = MA.partial_corr(pt.to_numpy(), scores["stromal"].to_numpy(), MA.infiltration_covariate(scores, "stromal").to_numpy()[:, None])
    assert abs(r_i + r_s) > 1e-3


def test_leave_out_amplitude_excludes_axis_genes(toy_modules):
    import module_axes as MA
    import modules as mod
    expr, defs = toy_modules
    amplitude = MA.leave_out_amplitude(expr, defs, "hif_target")
    # Change only genes of the tested axis: the leave-out amplitude must not move.
    changed = expr.copy()
    changed[defs["hif_target"]] = np.random.default_rng(2).normal(size=(len(expr), len(defs["hif_target"])))
    assert np.allclose(amplitude, MA.leave_out_amplitude(changed, defs, "hif_target"))


# ---------- D02 helpers ----------
def test_frozen_list_hash_and_content():
    import nephron_index as NI
    genes = NI.all_frozen_genes()
    assert len(genes) == 16
    assert not set(genes) & {"LRP2", "CUBN", "ALDOB", "PCK1", "GATM", "MIOX", "GLYAT", "CDHR5", "SLC22A5", "SLC34A1", "FBP1"}


def test_mix_is_linear_in_tpm_and_estimator_recovers_fraction():
    import nephron_index as NI
    rng = np.random.default_rng(0)
    genes = [f"g{i}" for i in range(16)]
    normal = pd.Series(rng.uniform(50, 2000, 16), index=genes)
    background = pd.Series(np.zeros(16), index=genes)
    tumor = np.zeros((1, 16))
    for f in (0.01, 0.05, 0.2):
        mixed = pd.DataFrame(NI.mix(tumor, normal.to_numpy()[None, :], f), columns=genes)
        assert NI.f_hat_median(mixed, normal, background).iloc[0] == pytest.approx(f, rel=1e-6)
        assert NI.f_hat_pooled(mixed, normal, background).iloc[0] == pytest.approx(f, rel=1e-6)


def test_consensus_estimator_ignores_a_single_lineage_segment():
    import nephron_index as NI
    segments = {"IC": [f"ic{i}" for i in range(7)], "TAL": ["t1", "t2"], "PC": ["p1", "p2"], "DCT": ["d1", "d2"], "THIN": ["n1"]}
    genes = [g for members in segments.values() for g in members]
    normal = pd.Series(1000.0, index=genes)
    background = pd.Series(0.0, index=genes)
    row = pd.Series(0.0, index=genes)
    row[segments["IC"]] = 1500.0   # an intercalated-cell lineage tumor with no benign kidney
    frame = row.to_frame().T
    assert NI.f_hat_median(frame, normal, background).iloc[0] > 0.5
    assert NI.f_consensus(frame, normal, background, segments).iloc[0] == 0


def test_subtract_benign_is_bounded_and_inverts_mix():
    import nephron_index as NI
    genes = ["a", "b"]
    tumor = pd.DataFrame([[10.0, 100.0]], columns=genes, index=["t"])
    normal = pd.Series([1000.0, 50.0], index=genes)
    mixed = pd.DataFrame(NI.mix(tumor.to_numpy(), normal.to_numpy()[None, :], 0.1), columns=genes, index=["t"])
    back = NI.subtract_benign(mixed, normal, pd.Series({"t": 0.1}))
    assert np.allclose(back.to_numpy(), tumor.to_numpy())
    assert (NI.subtract_benign(tumor, normal, pd.Series({"t": 0.5})).to_numpy() >= 0).all()


def test_cortical_anchor_rule_ignores_pt_genes():
    import nephron_index as NI
    frame = pd.DataFrame({"SLC12A3": [150.0, 5.0, 300.0], "CA9": [0.5, 0.5, 400.0], "LRP2": [1.0, 1000.0, 5.0]}, index=["cortex", "medulla", "tumor_like"])
    assert list(NI.cortical_normals(frame)) == ["cortex"]


def test_frozen_labels_reproduce_from_bulk_cache():
    labels_path = ROOT / "results/hne_pt_morphology/pt_morphology_labels.csv"
    cache = ROOT / "results/remediation_2026-11-05/_cache/tcga_log2tpm.npz"
    if not cache.exists():
        pytest.skip("bulk cache not built")
    import bulk_io as B
    import modules as mod
    tumor, _ = B.tcga_split()
    labels = pd.read_csv(labels_path, index_col=0)
    score = mod.module_score(tumor.loc[labels.index], mod.PT_DIFFERENTIATION_NO_FBP1)
    assert (score - labels.pt_identity_no_fbp1).abs().max() < 1e-5


# ---------- Claims registry ----------
def test_claims_registry_schema():
    path = ROOT / "research_review/claims_registry.csv"
    if not path.exists():
        pytest.skip("registry not built yet")
    import common
    table = pd.read_csv(path)
    assert list(table.columns) == common.FIELDS
    assert table.claim_id.is_unique
    assert set(table.status) <= common.STATUSES
    for output in table.output_path.dropna():
        assert (ROOT / output).exists(), output
