"""Stage 4 guards: Q-based I squared, truncated Hartung-Knapp, provenance hashes in READMEs, replay comparison, qualified verdict, and the post hoc reading rules."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "remediation"))
import meta_re as MR  # noqa: E402

Y_LOW_Q = np.array([0.50, 0.51, 0.49, 0.50, 0.52])
V_LOW_Q = np.array([0.01, 0.012, 0.015, 0.011, 0.02])
Y_HIGH_Q = np.array([-1.8, -0.2, -0.4, -0.3])
V_HIGH_Q = np.array([0.12, 0.05, 0.05, 0.05])


def test_i2_q_is_the_higgins_formula():
    q, df, _ = MR.q_statistic(Y_HIGH_Q, V_HIGH_Q)
    assert MR.i_squared_q(Y_HIGH_Q, V_HIGH_Q) == pytest.approx((q - df) / q)
    assert MR.random_effects(Y_HIGH_Q, V_HIGH_Q)["I2_q"] == pytest.approx((q - df) / q)


def test_i2_q_is_zero_when_q_below_df():
    q, df, _ = MR.q_statistic(Y_LOW_Q, V_LOW_Q)
    assert q < df
    assert MR.i_squared_q(Y_LOW_Q, V_LOW_Q) == 0.0


def test_i2_q_does_not_depend_on_the_tau2_estimator():
    a = MR.random_effects(Y_HIGH_Q, V_HIGH_Q, method="REML")
    b = MR.random_effects(Y_HIGH_Q, V_HIGH_Q, method="DL")
    assert a["I2_q"] == pytest.approx(b["I2_q"])
    assert a["I2"] != pytest.approx(b["I2"])
    # With a DL tau squared the generalized and the Q-based value agree exactly, which identifies the definition.
    assert b["I2"] == pytest.approx(b["I2_q"], rel=1e-9)


def test_trunc_hk_never_narrower_than_t_on_the_usual_variance():
    rng = np.random.default_rng(3)
    for _ in range(200):
        k = rng.integers(3, 9)
        v = rng.uniform(0.01, 0.2, k)
        y = rng.normal(0, np.sqrt(v))
        r = MR.random_effects(y, v)
        half_t = stats.t.ppf(0.975, k - 1) * r["se_wald"]
        half = (r["ci_hk_trunc"][1] - r["ci_hk_trunc"][0]) / 2
        assert half >= half_t - 1e-12
        assert half >= (r["ci_hk"][1] - r["ci_hk"][0]) / 2 - 1e-12


def test_trunc_hk_matches_plain_hk_when_multiplier_at_least_one():
    r = MR.random_effects(Y_HIGH_Q, V_HIGH_Q)
    assert r["hk_multiplier"] >= 1
    assert r["ci_hk_trunc"] == pytest.approx(r["ci_hk"])
    low = MR.random_effects(Y_LOW_Q, V_LOW_Q)
    assert low["hk_multiplier"] < 1
    assert (low["ci_hk_trunc"][1] - low["ci_hk_trunc"][0]) > (low["ci_hk"][1] - low["ci_hk"][0])


def test_new_fields_leave_old_fields_unchanged():
    """Saved stage 2 values depend on these; the same inputs must give the same numbers through the old keys."""
    r = MR.random_effects(Y_HIGH_Q, V_HIGH_Q)
    w = 1 / (V_HIGH_Q + r["tau2"])
    mu = (w * Y_HIGH_Q).sum() / w.sum()
    se = np.sqrt(((w * (Y_HIGH_Q - mu) ** 2).sum() / (len(Y_HIGH_Q) - 1)) / w.sum())
    half = stats.t.ppf(0.975, len(Y_HIGH_Q) - 1) * se
    assert r["ci_hk"] == pytest.approx((mu - half, mu + half))
    assert r["I2"] == pytest.approx(MR.i_squared(Y_HIGH_Q, V_HIGH_Q, r["tau2"]))


def test_labels_on_the_s2b_thresholds():
    import s4a_meta_recompute as A
    assert A.i2_label(0.0) == "low"
    assert A.i2_label(0.2499) == "low"
    assert A.i2_label(0.25) == "moderate"
    assert A.i2_label(0.75) == "moderate"
    assert A.i2_label(0.7501) == "high"


def test_readme_records_code_hash(tmp_path):
    from common import sha256, write_readme
    source = tmp_path / "script.py"
    source.write_text("print(1)\n")
    data = tmp_path / "input.csv"
    data.write_text("a\n1\n")
    path = write_readme(tmp_path, "python script.py", 7, [data], code=[source])
    text = path.read_text()
    assert "## Code SHA-256" in text
    assert sha256(source) in text
    assert sha256(data) in text


def test_replay_comparison_flags_a_difference(tmp_path):
    import s4b_replay_immune as R
    a, b = tmp_path / "a", tmp_path / "b"
    a.mkdir(), b.mkdir()
    frame = pd.DataFrame(dict(x=[1.0, 2.0, np.nan], label=["p", "q", "r"]))
    frame.to_csv(a / "t.csv", index=False)
    frame.to_csv(b / "t.csv", index=False)
    same = R.compare_tables(a, b, tables=["t.csv"])
    assert same.within_tolerance.all()
    frame.loc[0, "x"] = 1.001
    frame.to_csv(b / "t.csv", index=False)
    diff = R.compare_tables(a, b, tables=["t.csv"])
    assert not diff.within_tolerance.all()
    assert diff.set_index("column").loc["x", "max_abs_diff"] == pytest.approx(0.001)
    frame.loc[1, "x"] = np.nan
    frame.to_csv(b / "t.csv", index=False)
    assert not R.compare_tables(a, b, tables=["t.csv"]).set_index("column").loc["x", "missing_agree"]


def test_gate_reading_rules():
    import s4c_gate_calibration as G
    assert G.criteria_without_a4(0.11, 0.90, 0.95, 0.50)
    assert not G.criteria_without_a4(0.71, 0.90, 0.95, 0.50)
    assert not G.criteria_without_a4(0.11, 0.49, 0.95, 0.50)
    assert not G.criteria_without_a4(0.11, 0.90, 0.69, 0.50)
    assert not G.criteria_without_a4(0.11, 0.90, 0.95, 0.71)
    assert G.read_curated(45, 50) == "non-specific for hypoxia"
    assert G.read_curated(44, 50) == "selects among curated sets"
    assert "do not separate" in G.read_random([0.95, 0.97])
    assert "separate Hallmark from some" in G.read_random([0.95, 0.94])


def test_rule_per_score_uses_the_written_functions():
    import s4d_sensitivities as D
    verdict = dict(immune_labels=dict(myeloid_inflammation="SUPPORTED", immune="INDETERMINATE"),
                   secondary_immune_labels={f"{n}|{o}": ("EXCLUDED" if n == "hif_target" else "INDETERMINATE") for n in D.C.SECONDARY for o in ("myeloid_inflammation", "immune")},
                   secondary_morphology_labels={n: ("EXCLUDED" if n == "ragnum32" else "INDETERMINATE") for n in D.C.SEVEN})
    gate = pd.DataFrame([dict(score=n, set="all tumors", cohort=c, gate=True) for n in D.C.SEVEN for c in ("TCGA", "CPTAC")])
    reads = pd.DataFrame([dict(score=n, adds_discrimination=False, direction_replicated=False) for n in D.C.SEVEN]).set_index("score")
    empty_i = pd.DataFrame(columns=["score", "outcome", "beyond_RPC", "partial_r", "RPC_q975"])
    empty_m = pd.DataFrame(columns=["score", "percentile_RPC_T2"])
    table = D.rule_per_score(verdict, gate, reads, empty_i, empty_m).set_index("score")
    assert table.loc["hallmark_hypoxia", "immune_limb"] == "SUPPORTED"
    assert table.loc["hallmark_hypoxia", "verdict"] == "PARTIALLY_TESTABLE"
    assert table.loc["hif_target", "immune_limb"] == "EXCLUDED"
    assert table.loc["ragnum32", "verdict"] == "PARTIALLY_TESTABLE"
    assert table.loc["vegf_ligand_hypoxia", "verdict"] == "FEASIBLE_WITH_ADDITIONAL_DATA"
    gate.loc[(gate.score == "hif_target") & (gate.cohort == "CPTAC"), "gate"] = False
    assert D.rule_per_score(verdict, gate, reads, empty_i, empty_m).set_index("score").loc["hif_target", "verdict"] == "NOT_CURRENTLY_TESTABLE"


def test_buffa_reading_rule():
    import s4d_sensitivities as D
    good = pd.DataFrame(dict(r_50_51=[0.995, 0.999], abs_change=[0.005, 0.01]))
    assert D.read_buffa(good) == "immaterial"
    assert D.read_buffa(good.assign(abs_change=[0.005, 0.011])) == "material"
    assert D.read_buffa(good.assign(r_50_51=[0.98, 0.999])) == "material"


def test_qualified_verdict_keeps_every_label():
    import s4e_verdict_qualified as Q
    from common import sha256
    original = json.loads((Q.H / "verdict.json").read_text())
    out = Q.build()
    assert out["rule_labels"] == original
    assert out["source_sha256"] == sha256(Q.H / "verdict.json")
    immune = out["post_hoc_qualifiers"]["immune"]
    assert immune["rank_among_50"]["TCGA"] == 4 and immune["rank_among_50"]["CPTAC"] == 5
    assert "TNF-alpha Signaling via NF-kB" in immune["sets_above"]["TCGA"]
    survival = out["post_hoc_qualifiers"]["survival"]
    assert survival["rule_flags"]["direction_replicated"] is True
    assert survival["cohorts"]["TCGA"]["lo"] < 1 < survival["cohorts"]["TCGA"]["hi"]
    assert "below" in survival["cohorts"]["TCGA"]["position"]
    morphology = out["post_hoc_qualifiers"]["morphology"]
    assert morphology["point_excess_below_margin"] and morphology["interval_includes_zero"]
    assert morphology["flagged_excluded_label"] == "EXCLUDED"


def test_side_of_reference():
    import s4e_verdict_qualified as Q
    row = pd.Series(dict(score_m2_hr=1.0, RP_q025_hr=1.03, RP_q975_hr=1.08))
    assert "below" in Q.side_of_reference(row)
    assert "above" in Q.side_of_reference(row.replace(1.0, 1.2))
    assert "inside" in Q.side_of_reference(row.replace(1.0, 1.05))
