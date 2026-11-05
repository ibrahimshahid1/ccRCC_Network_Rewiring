"""Scientific geometry, identity, review and denominator checks for area annotations."""
from copy import deepcopy
import csv
import hashlib
import json

import pytest

from hne_pipeline.slide_annotations import (
    COORDINATE_SPACE, SCHEMA_VERSION, _load_json, load_expected_slide, main,
    measure_annotations,
)


SLIDE = {
    "patient": "TCGA-AA-0001",
    "file_id": "06ef22fc-5867-47c9-af1e-a43c4d217171",
    "file_name": "TCGA-AA-0001-01Z-00-DX1.exact-slide.svs",
    "native_width": 100, "native_height": 100, "mpp_x": 0.25, "mpp_y": 0.5,
}


def metadata(**changes):
    value = {
        "schema_version": SCHEMA_VERSION, "review_id": "R_opaque_01", **SLIDE,
        "coordinate_space": COORDINATE_SPACE,
        "coverage_scope": "selected_regions", "status": "draft",
        "reviewer_type": None, "reviewer_id": "", "reviewer_role": "",
        "annotation_method": "", "blinded_to_rna": None, "blinded_to_outcomes": None,
        "annotation_assistance": "none", "evidence_files": [],
    }
    value.update(changes)
    return value


def rect(feature_id, label, x, y, width, height, **changes):
    feature = {
        "type": "Feature", "id": feature_id, "properties": {"class": label},
        "geometry": {"type": "Polygon", "coordinates": [[
            [x, y], [x + width, y], [x + width, y + height], [x, y + height], [x, y],
        ]]},
    }
    feature.update(changes)
    return feature


def collection(*features):
    return {"type": "FeatureCollection", "review_id": "R_opaque_01", "features": list(features)}


def hashed_file(tmp_path, name, content):
    path = tmp_path / name
    path.write_text(content, encoding="utf-8")
    return {"path": name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def reviewed(tmp_path, **changes):
    return metadata(
        status="reviewed", reviewer_type="human", reviewer_id="reviewer-01",
        reviewer_role="pathologist", annotation_method="Manual exact-slide polygon review",
        blinded_to_rna=True, blinded_to_outcomes=True,
        evidence_files=[hashed_file(tmp_path, "review-note.txt", "Identified reviewer attestation fixture.")],
        **changes,
    )


def test_area_denominator_excludes_non_evaluable_regions_and_uses_native_mpp():
    # A tumor ring has 400 - 100 = 300 pixels². Other non-overlapping rectangles
    # contribute 100 evaluable and 150 excluded pixels², so tumor area is 3/4,
    # not 300/550. Anisotropic pixels have 0.125 µm² per pixel².
    tumor = rect("tumor", "Tumor", 0, 0, 20, 20)
    tumor["geometry"]["coordinates"].append([[5, 5], [5, 15], [15, 15], [15, 5], [5, 5]])
    result = measure_annotations(collection(
        tumor, rect("benign", "Benign kidney", 20, 0, 5, 10),
        rect("stroma", "Stroma/other", 25, 0, 5, 10),
        rect("necrosis", "Necrosis", 30, 0, 5, 10),
        rect("artifact", "Artifact", 35, 0, 5, 10),
        rect("unknown", "Unknown", 40, 0, 5, 10),
    ), metadata(), SLIDE)
    assert result["class_area_native_pixels2"]["tumor"] == 300
    assert result["class_area_um2"]["tumor"] == 37.5
    assert result["classified_evaluable_area_native_pixels2"] == 400
    assert result["total_annotated_area_native_pixels2"] == 550
    assert result["area_fraction_of_classified_evaluable_annotation"]["tumor"] == 0.75
    assert result["classified_evaluable_fraction_of_annotated_area"] == pytest.approx(400 / 550)
    assert result["excluded_area_fraction_of_total_annotation"]["necrosis"] == pytest.approx(50 / 550)
    assert result["whole_slide_tumor_area_fraction_of_classified_evaluable_tissue"] is None
    assert result["automatically_eligible_for_primary_h2"] is False
    assert "slide_purity" not in result
    assert result["measurement_basis"] == "histologic_polygon_area_not_nuclei_counts_or_DNA_purity"


def test_empty_draft_records_unknown_review_and_missing_fractions():
    result = measure_annotations(collection(), metadata(coverage_scope="whole_slide_tissue"), SLIDE)
    assert result["measurement_status"] == "awaiting_annotations"
    assert result["total_annotated_area_native_pixels2"] == 0
    assert all(value is None for value in result["area_fraction_of_classified_evaluable_annotation"].values())
    assert result["classified_evaluable_fraction_of_annotated_area"] is None
    assert result["blinded_to_rna"] is None
    assert result["both_blindings_attested"] is False
    assert result["reference_partition_verified"] is False


def test_unknown_only_annotation_is_not_zero_tumor_fraction(tmp_path):
    document = collection(rect("unknown", "unknown", 0, 0, 10, 10))
    result = measure_annotations(document, reviewed(tmp_path), SLIDE, base_dir=tmp_path)
    assert result["total_annotated_area_native_pixels2"] == 100
    assert result["classified_evaluable_area_native_pixels2"] == 0
    assert result["area_fraction_of_classified_evaluable_annotation"]["tumor"] is None
    assert result["excluded_area_fraction_of_total_annotation"]["unknown"] == 1
    with pytest.raises(ValueError, match="cannot be empty"):
        measure_annotations(collection(), reviewed(tmp_path), SLIDE, base_dir=tmp_path)


@pytest.mark.parametrize("other_class", ["tumor", "benign_kidney", "unknown"])
def test_same_class_and_cross_class_positive_area_overlap_is_rejected(other_class):
    with pytest.raises(ValueError, match="Overlapping polygons"):
        measure_annotations(collection(rect("a", "tumor", 0, 0, 10, 10),
                                       rect("b", other_class, 9, 0, 10, 10)), metadata(), SLIDE)


def test_touching_boundaries_and_separate_islands_are_not_overlaps():
    island = rect("b", "benign_kidney", 10, 0, 10, 10)
    second = rect("c", "benign_kidney", 30, 0, 10, 10)
    island["geometry"] = {"type": "MultiPolygon", "coordinates": [
        island["geometry"]["coordinates"], second["geometry"]["coordinates"],
    ]}
    result = measure_annotations(collection(rect("a", "tumor", 0, 0, 10, 10), island), metadata(), SLIDE)
    assert result["class_area_native_pixels2"]["benign_kidney"] == 200
    assert result["area_fraction_of_classified_evaluable_annotation"]["tumor"] == pytest.approx(1 / 3)


@pytest.mark.parametrize("coordinates,error", [
    ([[[0, 0], [10, 10], [10, 0], [0, 10], [0, 0]]], "invalid or zero-area"),
    ([[[0, 0], [101, 0], [101, 10], [0, 10], [0, 0]]], "out of native slide bounds"),
    ([[[0, 0], [float("nan"), 0], [10, 10], [0, 10], [0, 0]]], "finite numbers"),
    ([[[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 0, 0]]], "2D native-level0"),
    ([[[0, 0], [10, 0], [10, 10], [0, 10]]], "explicitly closed"),
    ([[[False, 0], [10, 0], [10, 10], [0, 10], [False, 0]]], "finite numbers"),
])
def test_invalid_geometry_is_rejected_without_repair(coordinates, error):
    feature = rect("a", "tumor", 0, 0, 10, 10)
    feature["geometry"]["coordinates"] = coordinates
    with pytest.raises(ValueError, match=error):
        measure_annotations(collection(feature), metadata(), SLIDE)


def test_polygon_with_nested_benign_leaf_is_rejected_even_for_expert():
    expert = metadata(reviewer_type="human", reviewer_id="expert-01", reviewer_role="pathologist")
    with pytest.raises(ValueError, match="Overlapping polygons"):
        measure_annotations(collection(rect("a", "benign_kidney", 0, 0, 20, 20),
                                       rect("b", "benign_proximal_tubule", 5, 5, 2, 2)), expert, SLIDE)


def test_duplicate_ids_and_ambiguous_or_conflicting_classes_are_rejected():
    with pytest.raises(ValueError, match="Duplicate feature id"):
        measure_annotations(collection(rect(1, "tumor", 0, 0, 10, 10),
                                       rect("1", "tumor", 10, 0, 10, 10)), metadata(), SLIDE)
    with pytest.raises(ValueError, match="explicit annotation taxonomy"):
        measure_annotations(collection(rect("a", "normal", 0, 0, 10, 10)), metadata(), SLIDE)
    feature = rect("a", "tumor", 0, 0, 10, 10)
    feature["properties"]["classification"] = {"name": "Benign kidney"}
    with pytest.raises(ValueError, match="conflicting class"):
        measure_annotations(collection(feature), metadata(), SLIDE)


def test_qupath_classification_name_is_explicitly_supported():
    feature = rect("a", "tumor", 0, 0, 10, 10, properties={"classification": {"name": "Tumor"}})
    assert measure_annotations(collection(feature), metadata(), SLIDE)["class_area_native_pixels2"]["tumor"] == 100


@pytest.mark.parametrize("key,value", [
    ("patient", "TCGA-AA-0002"),
    ("file_id", "06ef22fc-5867-47c9-af1e-a43c4d217172"),
    ("file_name", "same-patient-different-section.svs"),
    ("coordinate_space", "thumbnail_pixels"),
    ("native_width", 99), ("native_height", 99), ("mpp_x", 0.5), ("mpp_y", float("inf")),
])
def test_exact_slide_and_native_geometry_are_required(key, value):
    with pytest.raises(ValueError):
        measure_annotations(collection(), metadata(**{key: value}), SLIDE)


def test_opaque_review_id_must_match_when_present_in_export():
    document = collection()
    document["review_id"] = "R_wrong_slide"
    with pytest.raises(ValueError, match="review_id does not match"):
        measure_annotations(document, metadata(), SLIDE)


def test_benign_pt_requires_identified_expert_even_in_draft():
    document = collection(rect("pt", "Benign proximal tubule", 0, 0, 10, 10))
    with pytest.raises(ValueError, match="identified human expert"):
        measure_annotations(document, metadata(), SLIDE)
    expert = metadata(reviewer_type="human", reviewer_id="expert-01", reviewer_role="pathologist")
    result = measure_annotations(document, expert, SLIDE)
    assert result["area_fraction_of_classified_evaluable_annotation"]["benign_proximal_tubule"] == 1
    assert result["measurement_status"] == "exploratory_unreviewed_area"


def test_reviewed_requires_human_identity_explicit_flags_and_hashed_evidence(tmp_path):
    document = collection(rect("a", "tumor", 0, 0, 10, 10))
    for changes, error in [
        ({"reviewer_type": "model"}, "human reviewer"),
        ({"reviewer_id": ""}, "reviewer_id"),
        ({"blinded_to_rna": None}, "explicit boolean"),
        ({"blinded_to_outcomes": "true"}, "boolean or null"),
        ({"evidence_files": []}, "nonempty"),
        ({"evidence_files": [{"path": "missing", "sha256": "0" * 64}]}, "missing file"),
    ]:
        sidecar = reviewed(tmp_path)
        sidecar.update(changes)
        with pytest.raises(ValueError, match=error):
            measure_annotations(document, sidecar, SLIDE, base_dir=tmp_path)
    sidecar = reviewed(tmp_path)
    (tmp_path / "review-note.txt").write_text("changed after annotation", encoding="utf-8")
    with pytest.raises(ValueError, match="sha256 mismatch"):
        measure_annotations(document, sidecar, SLIDE, base_dir=tmp_path)


def test_reviewed_roi_and_unblinded_review_stay_explicit_and_exploratory(tmp_path):
    sidecar = reviewed(tmp_path)
    sidecar.update(blinded_to_rna=False, annotation_assistance="model_proposals")
    result = measure_annotations(collection(rect("a", "tumor", 0, 0, 10, 10)),
                                 sidecar, SLIDE, base_dir=tmp_path)
    assert result["measurement_status"] == "reviewer_attested_area_unvalidated"
    assert result["both_blindings_attested"] is False
    assert result["annotation_assistance"] == "model_proposals"
    assert result["measured_scope"] == "annotated_classified_evaluable_regions"
    assert result["whole_slide_tumor_area_fraction_of_classified_evaluable_tissue"] is None
    assert result["analysis_use"] == "exploratory"


def test_whole_slide_claim_requires_complete_tissue_partition_and_review(tmp_path):
    document = collection(rect("tumor", "tumor", 0, 0, 10, 10),
                          rect("benign", "benign_kidney", 10, 0, 10, 10))
    sidecar = reviewed(tmp_path, coverage_scope="whole_slide_tissue")
    with pytest.raises(ValueError, match="requires a hashed reference"):
        measure_annotations(document, sidecar, SLIDE, base_dir=tmp_path)
    reference = collection(rect("tissue", None, 0, 0, 20, 10))
    sidecar["reference_tissue_geojson"] = hashed_file(tmp_path, "tissue.geojson", json.dumps(reference))
    result = measure_annotations(document, sidecar, SLIDE, base_dir=tmp_path)
    assert result["reference_partition_verified"] is True
    assert result["whole_slide_tumor_area_fraction_of_classified_evaluable_tissue"] == 0.5
    assert result["automatically_eligible_for_primary_h2"] is False
    draft = deepcopy(sidecar)
    draft["status"] = "draft"
    draft_result = measure_annotations(document, draft, SLIDE, base_dir=tmp_path)
    assert draft_result["reference_partition_verified"] is True
    assert draft_result["whole_slide_tumor_area_fraction_of_classified_evaluable_tissue"] is None
    with pytest.raises(ValueError, match="uncovered=100"):
        measure_annotations(collection(document["features"][0]), sidecar, SLIDE, base_dir=tmp_path)
    with pytest.raises(ValueError, match="excess=100"):
        measure_annotations(collection(*document["features"], rect("outside", "unknown", 20, 0, 10, 10)),
                            sidecar, SLIDE, base_dir=tmp_path)


def test_validated_status_requires_distinct_reviewer_and_validation_evidence(tmp_path):
    sidecar = reviewed(tmp_path)
    sidecar.update(status="validated", independent_reviewer_id="reviewer-01")
    document = collection(rect("a", "tumor", 0, 0, 10, 10))
    with pytest.raises(ValueError, match="validation_evidence_files"):
        measure_annotations(document, sidecar, SLIDE, base_dir=tmp_path)
    sidecar["validation_evidence_files"] = [hashed_file(tmp_path, "validation.txt", "Second review fixture.")]
    with pytest.raises(ValueError, match="different independent_reviewer_id"):
        measure_annotations(document, sidecar, SLIDE, base_dir=tmp_path)
    sidecar["independent_reviewer_id"] = "reviewer-02"
    result = measure_annotations(document, sidecar, SLIDE, base_dir=tmp_path)
    assert result["measurement_status"] == "independent_review_attested_area"
    assert result["analysis_use"] == "exploratory"


def write_sources(tmp_path):
    manifest = tmp_path / "manifest.csv"
    geometry = tmp_path / "native.csv"
    with manifest.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=["patient", "file_id", "file_name"])
        writer.writeheader()
        writer.writerow({key: SLIDE[key] for key in ("patient", "file_id", "file_name")})
    with geometry.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=["patient", "file_id", "raw_path", "width", "height",
                                                   "mpp_x", "mpp_y", "status"])
        writer.writeheader()
        writer.writerow({"patient": SLIDE["patient"], "file_id": SLIDE["file_id"],
                         "raw_path": "/not-read/" + SLIDE["file_name"], "width": 100, "height": 100,
                         "mpp_x": 0.25, "mpp_y": 0.5, "status": "sampled_reads_passed"})
    return manifest, geometry


def test_geometry_identity_join_refuses_stale_or_ambiguous_sources(tmp_path):
    manifest, geometry = write_sources(tmp_path)
    assert load_expected_slide(metadata(), manifest, geometry) == SLIDE
    original = geometry.read_text(encoding="utf-8")
    geometry.write_text(original.replace(SLIDE["file_name"], "other-slide.svs"), encoding="utf-8")
    with pytest.raises(ValueError, match="full filename"):
        load_expected_slide(metadata(), manifest, geometry)
    geometry.write_text(original + original.splitlines()[1] + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="one native geometry row"):
        load_expected_slide(metadata(), manifest, geometry)


def test_cli_keeps_drafts_missing_and_outputs_immutable_hash_bound_measurements(tmp_path):
    manifest, geometry = write_sources(tmp_path)
    sidecar, export, output = tmp_path / "owner.json", tmp_path / "R_opaque_01.annotations.geojson", tmp_path / "result.json"
    sidecar.write_text(json.dumps(metadata(coverage_scope="whole_slide_tissue")), encoding="utf-8")
    export.write_text(json.dumps(collection()), encoding="utf-8")
    args = ["--metadata", str(sidecar), "--geojson", str(export), "--output", str(output),
            "--manifest", str(manifest), "--geometry", str(geometry)]
    assert main(args) == 0
    original = output.read_bytes()
    result = json.loads(original)
    assert result["measurement_status"] == "awaiting_annotations"
    assert result["source_sha256"]["geojson"] == hashlib.sha256(export.read_bytes()).hexdigest()
    assert main(args) == 0
    assert output.read_bytes() == original
    export.write_text(json.dumps(collection(rect("a", "tumor", 0, 0, 10, 10))), encoding="utf-8")
    with pytest.raises(FileExistsError, match="Refusing to overwrite"):
        main(args)
    assert output.read_bytes() == original


@pytest.mark.parametrize("raw,error", [
    ('{"type":"FeatureCollection","features":[],"features":[]}', "Duplicate JSON key"),
    ('{"value":NaN}', "Nonfinite JSON value"),
])
def test_json_parser_rejects_ambiguous_or_nonfinite_inputs(tmp_path, raw, error):
    path = tmp_path / "bad.json"
    path.write_text(raw, encoding="utf-8")
    with pytest.raises(ValueError, match=error):
        _load_json(path)


def test_json_hash_must_describe_the_bytes_actually_parsed(tmp_path):
    path = tmp_path / "source.json"
    path.write_text('{"value":1}', encoding="utf-8")
    original_hash = hashlib.sha256(path.read_bytes()).hexdigest()
    path.write_text('{"value":2}', encoding="utf-8")
    with pytest.raises(ValueError, match="sha256 mismatch while loading"):
        _load_json(path, expected_sha256=original_hash)
