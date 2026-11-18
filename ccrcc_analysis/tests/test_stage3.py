"""Stage 3 guards: spline, fold safety, partial correlation, matched sets, block permutation, decision rules, gene set parsing."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "remediation"))
import s3_common as C  # noqa: E402


def test_rcs_linear_beyond_boundary_knots():
    x = np.linspace(-5, 15, 401)
    knots = np.array([0.0, 2.0, 5.0, 10.0])
    B = C.rcs_basis(x, knots)
    assert B.shape == (401, 3)
    for j in range(B.shape[1]):
        tail = B[x >= 10, j]
        assert np.allclose(np.diff(tail, 2), 0, atol=1e-8)
        assert np.allclose(B[x <= 0, j][1:], B[x <= 0, j][1:], atol=1e-12)
    # Left of the first knot, the nonlinear terms are zero.
    assert np.allclose(B[x <= 0, 1:], 0)


def test_rcs_captures_a_curve():
    rng = np.random.default_rng(1)
    x = rng.normal(size=500)
    y = np.sin(x) + 0.02 * rng.normal(size=500)
    D = C.design(C.rcs_basis(x, C.rcs_knots(x)))
    r = C.residual_matrix(y[:, None], D)[:, 0]
    assert r.var() / y.var() < 0.05


def test_fold_residuals_ignore_test_rows():
    rng = np.random.default_rng(2)
    pt = rng.normal(size=200)
    Y = (pt * 2 + rng.normal(size=200))[:, None]
    train = np.arange(150)
    first = C.fold_residuals(Y, pt, train)
    changed = Y.copy()
    changed[150:] += 1000.0
    pt2 = pt.copy()
    second = C.fold_residuals(changed, pt2, train)
    assert np.allclose(first[train], second[train])
    # Test rows keep their own deviation: coefficients did not move.
    assert np.allclose(second[150:] - first[150:], 1000.0)


def test_fold_residuals_are_orthogonal_on_train_only():
    rng = np.random.default_rng(3)
    pt = rng.normal(size=300)
    Y = (np.exp(pt / 2) + rng.normal(size=300))[:, None]
    train = np.arange(200)
    res = C.fold_residuals(Y, pt, train)
    assert abs(np.corrcoef(res[train, 0], pt[train])[0, 1]) < 1e-8


def test_partial_r_planted():
    rng = np.random.default_rng(4)
    z = rng.normal(size=4000)
    a = z + rng.normal(size=4000)
    b = z + rng.normal(size=4000)
    assert abs(np.corrcoef(a, b)[0, 1] - 0.5) < 0.05
    assert abs(C.partial_r(a, b, C.design(z))[0]) < 0.05


def test_partial_spearman_removes_a_confounder():
    rng = np.random.default_rng(55)
    c = rng.normal(size=2000)
    a = c + 0.5 * rng.normal(size=2000)
    b = c + 0.5 * rng.normal(size=2000)
    assert abs(C.partial_spearman(a, b, [c])[0]) < 0.08
    assert C.partial_spearman(a, b, [rng.normal(size=2000)])[0] > 0.6


def test_partial_spearman_invariant_to_monotone_transform():
    rng = np.random.default_rng(5)
    c = rng.normal(size=400)
    a = c + rng.normal(size=400)
    b = 0.5 * a + c + rng.normal(size=400)
    first = C.partial_spearman(a, b, [c])[0]
    second = C.partial_spearman(np.exp(a), b ** 3, [c])[0]
    assert abs(first - second) < 1e-12
    assert first > 0.1


def _pool(seed=6, n=120, g=1500):
    rng = np.random.default_rng(seed)
    factor = rng.normal(size=n)
    loading = rng.uniform(-0.6, 0.9, size=g)
    values = factor[:, None] * loading + rng.normal(size=(n, g)) + rng.uniform(1, 9, size=g)
    expr = pd.DataFrame(values, columns=[f"G{i}" for i in range(g)])
    return expr, factor, rng


def test_matched_expression_keeps_deciles():
    expr, _, rng = _pool()
    pool = C.Pool(expr, list(expr.columns[:1200]))
    target = list(expr.columns[1200:1240])
    deciles = pool.target_deciles(expr, target)
    sets = C.matched_expression(pool, deciles, 20, rng)
    for s in sets:
        assert len(s) == 40 and len(set(s.tolist())) == 40
        assert sorted(pool.decile[s].tolist()) == sorted(deciles.tolist())


def test_matched_pt_hits_target_and_deciles():
    expr, factor, rng = _pool()
    pool = C.Pool(expr, list(expr.columns[:1200]))
    target = list(expr.columns[1200:1240])
    deciles = pool.target_deciles(expr, target)
    sets, tol, _ = C.matched_pt(pool, deciles, factor, 0.5, 30, rng, tol=0.03)
    assert len(sets) == 30
    for s in sets:
        r = np.corrcoef(pool.score(s), factor)[0, 1]
        assert abs(r - 0.5) <= tol + 1e-9
        assert len(set(s.tolist())) == 40
        assert sorted(pool.decile[s].tolist()) == sorted(deciles.tolist())


def test_matched_pt_coherence():
    expr, factor, rng = _pool()
    pool = C.Pool(expr, list(expr.columns[:1200]))
    target = list(expr.columns[1200:1230])
    deciles = pool.target_deciles(expr, target)
    # One planted factor: coherence c needs a mean gene-factor r of sqrt(c), so r 0.85 with c 0.08 is attainable.
    sets, tol, _ = C.matched_pt(pool, deciles, factor, 0.85, 10, rng, tol=0.03, target_coherence=0.08, coherence_tol=0.02)
    assert len(sets) == 10
    for s in sets:
        assert abs(C.coherence(pool.score(s), 30) - 0.08) <= 0.02 + 1e-9
        Z = pool.Z[:, s].astype(float)
        off = np.corrcoef(Z.T)[np.triu_indices(30, 1)].mean()
        assert abs(off - C.coherence(pool.score(s), 30)) < 0.02


def test_block_permutation_stays_in_site_and_block():
    rng = np.random.default_rng(7)
    pt = rng.normal(size=100)
    sites = np.array(["A"] * 47 + ["B"] * 31 + ["C"] * 2 + ["D"] * 20)
    blocks = C.block_labels(pt, sites, 5)
    for block in np.unique(blocks):
        members = np.flatnonzero(blocks == block)
        assert len(set(sites[members])) == 1
        assert len(members) <= 7
    # Blocks hold PT neighbors.
    site_a = np.flatnonzero(sites == "A")
    ranks = pd.Series(pt[site_a]).rank().to_numpy()
    for block in np.unique(blocks[site_a]):
        inside = ranks[blocks[site_a] == block]
        assert inside.max() - inside.min() + 1 == len(inside)
    values = np.arange(100, dtype=float)
    shuffled = C.permute_within(values, blocks, rng)
    assert not np.array_equal(values, shuffled)
    for block in np.unique(blocks):
        members = blocks == block
        assert sorted(shuffled[members].tolist()) == sorted(values[members].tolist())


def test_spearman_brown_on_noise_and_factor():
    rng = np.random.default_rng(8)
    n = 400
    D = np.ones((n, 1))
    noise = C.zscore(rng.normal(size=(n, 40)))
    assert abs(C.split_half(noise, D, 50, rng)) < 0.25
    f = rng.normal(size=n)
    coherent = C.zscore(f[:, None] + rng.normal(size=(n, 40)))
    assert C.split_half(coherent, D, 50, rng) > 0.9


GOOD_IMMUNE = dict(tcga_r=0.3, tcga_lo=0.2, tcga_hi=0.4, tcga_q=0.001, tcga_beyond=True, cptac_r=0.3, cptac_lo=0.1, cptac_hi=0.5, cptac_beyond=True, excess_lo=0.1, excess_hi=0.3)


def test_immune_label_truth_table():
    assert C.immune_label(**GOOD_IMMUNE) == "SUPPORTED"
    assert C.immune_label(**{**GOOD_IMMUNE, "cptac_r": -0.3, "cptac_lo": -0.5, "cptac_hi": -0.1}) == "INDETERMINATE"
    assert C.immune_label(**{**GOOD_IMMUNE, "tcga_q": 0.2}) == "INDETERMINATE"
    assert C.immune_label(**{**GOOD_IMMUNE, "tcga_r": 0.19, "tcga_lo": 0.05, "tcga_hi": 0.25}) == "INDETERMINATE"
    assert C.immune_label(**{**GOOD_IMMUNE, "cptac_beyond": False}) == "INDETERMINATE"
    assert C.immune_label(**{**GOOD_IMMUNE, "tcga_r": 0.05, "tcga_lo": -0.1, "tcga_hi": 0.15}) == "EXCLUDED"
    # Large but inside the random range, with a small excess: excluded.
    assert C.immune_label(**{**GOOD_IMMUNE, "tcga_beyond": False, "excess_lo": -0.1, "excess_hi": 0.15}) == "EXCLUDED"
    # Inside the random range with a wide excess interval: indeterminate.
    assert C.immune_label(**{**GOOD_IMMUNE, "tcga_beyond": False, "excess_lo": -0.1, "excess_hi": 0.25}) == "INDETERMINATE"
    # Negative association handled symmetrically.
    assert C.immune_label(tcga_r=-0.3, tcga_lo=-0.4, tcga_hi=-0.2, tcga_q=0.001, tcga_beyond=True, cptac_r=-0.3, cptac_lo=-0.5, cptac_hi=-0.1, cptac_beyond=True, excess_lo=-0.3, excess_hi=-0.1) == "SUPPORTED"


def test_immune_limb():
    assert C.immune_limb(["SUPPORTED", "EXCLUDED"]) == "SUPPORTED"
    assert C.immune_limb(["EXCLUDED", "EXCLUDED"]) == "EXCLUDED"
    assert C.immune_limb(["EXCLUDED", "INDETERMINATE"]) == "INDETERMINATE"


def test_morphology_label_truth_table():
    good = dict(validity_ok=True, t1=0.2, t2=0.2, t1_pct=99, t2_pct=99, t1_q=0.01, t2_q=0.01, excess_hi=0.3)
    assert C.morphology_label(**good) == "SUPPORTED"
    assert C.morphology_label(**{**good, "validity_ok": False}) == "INDETERMINATE"
    assert C.morphology_label(**{**good, "t2_pct": 90}) == "INDETERMINATE"
    assert C.morphology_label(**{**good, "t2_pct": 90, "excess_hi": 0.05}) == "EXCLUDED"
    assert C.morphology_label(**{**good, "t1_q": 0.2}) == "INDETERMINATE"
    assert C.morphology_label(**{**good, "t1": -0.01, "t1_pct": 99}) == "INDETERMINATE"


def test_gate_thresholds():
    assert C.gate_cohort(0.70, 0.50, 0.70, 97.5, 0.70) is True
    assert C.gate_cohort(0.71, 0.5, 0.7, 97.5, 0.7) is False
    assert C.gate_cohort(0.7, 0.49, 0.7, 97.5, 0.7) is False
    assert C.gate_cohort(0.7, 0.5, 0.69, 97.5, 0.7) is False
    assert C.gate_cohort(0.7, 0.5, 0.7, 97.4, 0.7) is False
    assert C.gate_cohort(0.7, 0.5, 0.7, 97.5, 0.71) is False


@pytest.mark.parametrize("gate,immune,morph,expected", [
    (False, "SUPPORTED", "SUPPORTED", "NOT_CURRENTLY_TESTABLE"),
    (True, "SUPPORTED", "SUPPORTED", "FEASIBLE_NOW"),
    (True, "EXCLUDED", "SUPPORTED", "FEASIBLE_NOW"),
    (True, "EXCLUDED", "EXCLUDED", "FEASIBLE_NOW"),
    (True, "SUPPORTED", "INDETERMINATE", "PARTIALLY_TESTABLE"),
    (True, "INDETERMINATE", "EXCLUDED", "PARTIALLY_TESTABLE"),
    (True, "INDETERMINATE", "INDETERMINATE", "FEASIBLE_WITH_ADDITIONAL_DATA"),
])
def test_verdict(gate, immune, morph, expected):
    assert C.verdict(gate, immune, morph) == expected


def test_role():
    assert C.manuscript_role(True, "SUPPORTED", "SUPPORTED", True, True, True, True) == "central_hypothesis"
    assert C.manuscript_role(True, "SUPPORTED", "SUPPORTED", True, False, True, True) == "additional_result"
    assert C.manuscript_role(True, "EXCLUDED", "INDETERMINATE", False, False, False, False) == "additional_result"
    assert C.manuscript_role(True, "INDETERMINATE", "INDETERMINATE", True, True, True, True) == "future_investigation"
    assert C.manuscript_role(False, "SUPPORTED", "SUPPORTED", True, True, True, True) == "future_investigation"


def test_bh_matches_hand_calculation():
    q = C.bh([0.01, 0.04, 0.03, 0.2])
    assert np.allclose(q, [0.04, 0.0533333, 0.0533333, 0.2], atol=1e-6)
    assert np.isnan(C.bh([0.01, np.nan])[1])


def test_gene_sets_built_from_sources():
    path = C.GENE_SETS
    if not path.exists():
        pytest.skip("gene_sets.json not built")
    data = json.loads(path.read_text(encoding="utf-8"))
    sets = data["sets"]
    # Hand-typed lists would fail at least one of these: sizes come from the retrieved source.
    assert len(sets["hallmark_hypoxia"]["genes"]) == 200
    assert sets["hallmark_hypoxia"]["removed_pt_fao"] == ["ALDOB", "FBP1", "PCK1"]
    assert len(sets["buffa_metagene"]["genes"]) == 51
    assert "ALDOA" in sets["buffa_metagene"]["genes"]
    assert len(sets["winter_up"]["genes"]) == 95
    assert len(sets["ragnum32"]["genes"]) == 32
    assert set(sets["immotion_angio"]["genes"]) == {"VEGFA", "KDR", "ESM1", "PECAM1", "ANGPTL4", "CD34"}
    assert all(item["found_in_retrieved_text"] for item in data["isoform_evidence"])
    pt = set(data["pt_and_fbp1"]) | set(data["fao"])
    for value in sets.values():
        assert not set(value["genes_after_removal"]) & pt
    # hif_target and vegf_ligand_hypoxia share 7 genes, a starting point of the stage.
    assert len(set(sets["hif_target"]["genes"]) & set(sets["vegf_ligand_hypoxia"]["genes"])) == 7


def test_card_parser_reads_symbols():
    import s3_gene_sets as G
    if not (G.CARDS / "BUFFA_HYPOXIA_METAGENE.html").exists():
        pytest.skip("cards not retrieved")
    genes, sources, mapped, _ = G.parse_card("BUFFA_HYPOXIA_METAGENE")
    assert mapped == 50 and len(genes) == 50
    assert {"VEGFA", "NDRG1", "LDHA", "ADM"} <= set(genes)
    assert not any(g.isdigit() for g in genes)
    # The trap on MSigDB: the set named METAGENE is the literature seed list, and the derived genes are in WINTER_HYPOXIA_UP.
    assert G.parse_card("WINTER_HYPOXIA_UP")[2] == 95


def test_frozen_files_match():
    if not C.SPEC.exists():
        pytest.skip("spec not present")
    C.check_frozen()


def test_reported_tolerance_stays_tight_when_all_sets_are_found():
    rng = np.random.default_rng(11)
    Z = rng.normal(size=(120, 400)).astype(np.float32)
    Z = (Z - Z.mean(0)) / Z.std(0)
    class Toy:
        pass
    pool = Toy()
    pool.Z = Z
    pool.decile = np.zeros(400, int)
    pool.by_decile = {0: np.arange(400)}
    pool.draw = lambda deciles, generator: generator.choice(400, len(deciles), replace=False)
    pt = rng.normal(size=120)
    sets, used, attempts = C.matched_pt(pool, np.zeros(12, int), pt, 0.0, 5, rng, tol=0.2)
    assert len(sets) == 5 and attempts == 5
    assert used == 0.2
