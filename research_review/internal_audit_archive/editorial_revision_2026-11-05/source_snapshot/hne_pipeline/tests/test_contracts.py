"""Regression checks for failures that can invalidate patient-level inference."""
import sys
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
import pytest
import h5py

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "hne_pipeline"), str(ROOT / "ccrcc_analysis")]
from contracts import verify_labels, validate_bag
from import_outputs import import_archive
from cv import patient_cv_splits, assert_no_leakage, assignment_table, splits_from_assignments, inner_holdout
from cptac_io import tumor_rows
from purity import match_absolute
import evaluate as E


def test_frozen_labels_unchanged(tmp_path):
    source = ROOT / "results/hne_pt_morphology/pt_morphology_labels.csv"
    verify_labels(source)
    changed = tmp_path / "labels.csv"
    changed.write_bytes(source.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="hash changed"):
        verify_labels(changed)


def test_archive_traversal_and_collision(tmp_path):
    archive = tmp_path / "bad.zip"
    with zipfile.ZipFile(archive, "w") as z:
        z.writestr("../escape.txt", "unsafe")
    with pytest.raises(ValueError, match="Unsafe"):
        import_archive(archive, tmp_path / "output")
    assert not (tmp_path / "escape.txt").exists()
    with zipfile.ZipFile(archive, "w") as z:
        z.writestr("snapshot/file.txt", "okay")
    receipt = import_archive(archive, tmp_path / "output")
    assert receipt["n_files"] == 1
    with pytest.raises(FileExistsError):
        import_archive(archive, tmp_path / "output")


def test_site_disjoint_outer_inner_and_saved_splits():
    ids = np.array([f"P{i}" for i in range(90)])
    sites = np.repeat([f"S{i}" for i in range(9)], 10)
    splits = patient_cv_splits(ids, 5, 5, 0, sites)
    assert_no_leakage(ids, splits, sites)
    saved = assignment_table(ids, sites, splits, 5)
    assert (saved.groupby(["repeat", "patient"]).size() == 1).all()
    restored = splits_from_assignments(ids, saved)
    assert all(np.array_equal(a[1], b[1]) for a, b in zip(splits, restored))
    train, _ = splits[0]
    inner, val = inner_holdout(train, sites, .15, 0)
    assert not set(sites[inner]) & set(sites[val])
    with pytest.raises(ValueError, match="pooled"):
        patient_cv_splits(ids, groups=np.repeat("other", len(ids)))


def test_normal_samples_do_not_affect_tumor_scores():
    base = pd.DataFrame({"A": [1., 3., 7.], "B": [2., 8., 4.]}, index=["C1", "C2", "C3"])
    extra = pd.DataFrame({"A": [1e18, -1e20], "B": [-1e17, 1e25]}, index=["C4.N", "Database_ID"])
    def scores(frame):
        tumor = tumor_rows(frame)
        return ((tumor - tumor.mean()) / tumor.std()).mean(axis=1)
    pd.testing.assert_series_equal(scores(base), scores(pd.concat([base, extra])))


def test_absolute_ambiguity_vial_and_missing_are_not_imputed():
    selected = pd.DataFrame({"rna_barcode": ["TCGA-AA-0001-01A", "TCGA-AA-0002-01A", "TCGA-AA-0003-01A"],
                             "rna_sample_type_barcode": ["TCGA-AA-0001-01", "TCGA-AA-0002-01", "TCGA-AA-0003-01"]},
                            index=["P1", "P2", "P3"])
    raw = pd.DataFrame({"array": ["TCGA-AA-0001-01", "TCGA-AA-0002-01", "TCGA-AA-0002-01"],
                        "sample": ["TCGA-AA-0001-01B-11D", "legacy", "legacy"],
                        "call status": ["called"]*3, "purity": [.8, .7, .6]})
    result = match_absolute(selected, raw)
    assert result.purity_absolute.isna().all()
    assert result.absolute_match.tolist() == ["vial_mismatch", "ambiguous_duplicate", "unmatched"]


def test_invalid_bag_fails_before_analysis(tmp_path):
    path = tmp_path / "bad.h5"
    with h5py.File(path, "w") as bag:
        bag.create_dataset("emb", data=np.full((3, 1024), np.nan, np.float32))
        bag.create_dataset("coords", data=np.array([[0, 0], [1, 0], [2, 0]]))
    with pytest.raises(ValueError, match="finite float32"):
        validate_bag(path)


def test_h1_failure_never_calls_survival(monkeypatch):
    rng = np.random.default_rng(0)
    n = 100
    d = pd.DataFrame({"rna_pt_identity_no_fbp1": np.arange(n),
                      "img_pt_identity_no_fbp1": -np.arange(n),
                      "tss": np.repeat(list("ABCDEFGHIJ"), 10)}, index=[f"P{i}" for i in range(n)])
    monkeypatch.setattr(E, "h1_baselines", lambda *a, **kw: pd.DataFrame({"status": ["test"]}))
    def fail(*a, **kw):
        raise AssertionError("H2 must not run after H1 fails")
    monkeypatch.setattr(E, "h2_beat_grade", fail)
    assert "gate" in "\n".join(E.real_section(d, None, None))


def test_baseline_complete_cases_keep_missing_purity_missing():
    rng = np.random.default_rng(3)
    n = 100
    d = pd.DataFrame({"rna_pt_identity_no_fbp1": rng.normal(size=n),
                      "img_pt_identity_no_fbp1": rng.normal(size=n),
                      "purity_absolute": rng.random(n), "tss": np.repeat(list("ABCDEFGHIJ"), 10)})
    d.loc[:9, "purity_absolute"] = np.nan
    result = E.h1_baselines(d, B=20)
    assert result.set_index("baseline").loc["purity (ABSOLUTE)", "n"] == 90
    assert d.purity_absolute.isna().sum() == 10


def test_transactional_bag_and_ledger(tmp_path, monkeypatch):
    import importlib.util
    from types import SimpleNamespace
    import config as C
    from ledger import Ledger
    spec = importlib.util.spec_from_file_location("extraction", ROOT / "hne_pipeline/03_extract_embeddings.py")
    stage = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(stage)
    monkeypatch.setattr(C, "EMB_DIR", tmp_path / "bags")
    row = SimpleNamespace(patient="P1", file_id="uuid", file_name="slide.svs")
    emb = np.random.default_rng(0).normal(size=(8,1024)).astype(np.float32)
    coords = np.column_stack([np.arange(8), np.zeros(8, int)])
    stage.write_bag("P1", row, emb, coords, dict(mpp=.25, tile_l0=448))
    path = C.EMB_DIR / "P1.h5"
    np.testing.assert_array_equal(validate_bag(path, row)[0], emb)
    with pytest.raises(FileExistsError):
        stage.write_bag("P1", row, emb, coords, dict(mpp=.25, tile_l0=448))
    assert not list(C.EMB_DIR.glob("*.tmp"))
    ledger = Ledger(tmp_path / "ledger.sqlite", "manifest1")
    ledger.register(pd.DataFrame([vars(row)]))
    assert not ledger.committed("uuid", "a"*64)
    with pytest.raises(ValueError, match="verified SHA"):
        ledger.set("uuid", "bag_committed")
    ledger.set("uuid", "bag_committed", bag_sha256="a"*64)
    assert ledger.committed("uuid", "a"*64)
    assert not ledger.committed("uuid", "b"*64)
    with pytest.raises(ValueError, match="another manifest"):
        Ledger(tmp_path / "ledger.sqlite", "manifest2")


def test_mpp_missing_is_not_assumed_and_blank_tile_rejected():
    from types import SimpleNamespace
    from wsi_tiling import slide_mpp, tile_qc
    with pytest.raises(ValueError, match="MPP"):
        slide_mpp(SimpleNamespace(properties={}))
    reason, _ = tile_qc(np.full((224,224,3), 255, np.uint8))
    assert reason == "low_tissue"


def test_preprocessing_is_fit_only_on_the_training_fold(monkeypatch):
    from sklearn.preprocessing import StandardScaler
    observed = []
    original = StandardScaler.fit
    def fit(self, X, *args, **kwargs):
        observed.append(np.asarray(X).copy())
        return original(self, X, *args, **kwargs)
    monkeypatch.setattr(StandardScaler, "fit", fit)
    monkeypatch.setattr(E, "BASELINES", {"purity": ["purity_absolute"]})
    rng = np.random.default_rng(0)
    d = pd.DataFrame(dict(rna_pt_identity_no_fbp1=rng.normal(size=50),
        purity_absolute=np.r_[np.arange(30), np.repeat(1e9,20)],
        tss=np.repeat(list("ABCDE"),10)))
    E.h1_baselines(d, B=5, splits=[(np.arange(30),np.arange(30,50))])
    assert len(observed) == 1 and observed[0].max() == 29


def test_survival_reduced_and_full_share_complete_cases(monkeypatch):
    from lifelines import CoxPHFitter
    observed = []
    original = CoxPHFitter.fit
    def fit(self, frame, *args, **kwargs):
        observed.append(frame.index.tolist())
        return original(self, frame, *args, **kwargs)
    monkeypatch.setattr(CoxPHFitter, "fit", fit)
    rng = np.random.default_rng(4)
    n = 100
    d = pd.DataFrame(dict(os_time=rng.exponential(100,size=n)+1, os_event=rng.integers(0,2,n),
                          age=rng.normal(size=n), rna_pt_identity_no_fbp1=rng.normal(size=n)))
    d.loc[:4,"age"] = np.nan
    d.loc[5:9,"rna_pt_identity_no_fbp1"] = np.nan
    E.h2_beat_grade(d, prefix="rna_", covariates=["age"], B=0)
    assert observed[0] == observed[1] and len(observed[0]) == 90


def test_cox_convergence_warning_cannot_be_reported_as_a_result(monkeypatch):
    import warnings
    from lifelines import CoxPHFitter
    from lifelines.exceptions import ConvergenceWarning
    def failed_fit(*args, **kwargs):
        warnings.warn("did not converge", ConvergenceWarning)
    monkeypatch.setattr(CoxPHFitter, "fit", failed_fit)
    with pytest.raises(ConvergenceWarning):
        E.fit_cox(pd.DataFrame())


def test_negative_nested_likelihood_is_rejected(monkeypatch):
    from types import SimpleNamespace
    fits = iter([SimpleNamespace(log_likelihood_=-100), SimpleNamespace(log_likelihood_=-101)])
    monkeypatch.setattr(E, "fit_cox", lambda *args, **kwargs: next(fits))
    rng = np.random.default_rng(0)
    d = pd.DataFrame(dict(os_time=np.arange(1,21),os_event=np.tile([0,1],10),
        age=rng.normal(size=20),rna_pt_identity_no_fbp1=rng.normal(size=20)))
    with pytest.raises(ValueError, match="likelihood decreased"):
        E.h2_beat_grade(d,prefix="rna_",covariates=["age"],B=0)
