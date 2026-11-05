"""Measure exact-slide, native-level-0 GeoJSON annotations without changing models.

The measured quantity is histologic AREA within explicitly classified regions. It
is not a fraction of nuclei and is not DNA purity. No result from this module is
automatically eligible for primary H2 analysis or copied to ``slide_purity``.

Reviewer GeoJSON exports may contain only an opaque ``review_id``. The separate
owner sidecar binds that ID to the exact GDC UUID, full filename and native slide
geometry. See ``measure_annotations`` for the sidecar contract. A blank draft is
valid and produces missing fractions, not a negative annotation.

Example::

    python -m hne_pipeline.slide_annotations --geojson REVIEW.annotations.geojson \
        --metadata owner/REVIEW.json --output measurements/REVIEW.json
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import tempfile
from typing import Any, Mapping
import uuid

import shapely
from shapely.geometry import box, shape
from shapely.ops import unary_union
from shapely.strtree import STRtree
from shapely.validation import explain_validity

from . import config as C

SCHEMA_VERSION = "slide_area_annotations_v1"
COORDINATE_SPACE = "native_level0_pixels"
CLASSES = (
    "tumor", "benign_kidney", "benign_proximal_tubule", "stroma_other",
    "necrosis", "artifact", "unknown",
)
EVALUABLE_CLASSES = ("tumor", "benign_kidney", "benign_proximal_tubule", "stroma_other")
EXPERT_ROLES = {"pathologist", "expert_pathology_reviewer"}
AREA_TOLERANCE_PIXELS2 = 1e-7

# Deliberately explicit: vague labels such as "normal" or "proximal tubule" do
# not establish benign tissue. Benign kidney is the other/unspecified benign leaf;
# a separately annotated benign proximal tubule must not overlap that leaf.
CLASS_ALIASES = {name: name for name in CLASSES} | {
    "Tumor": "tumor", "Tumour": "tumor",
    "Benign kidney": "benign_kidney", "Benign Kidney": "benign_kidney",
    "Benign kidney (other/unspecified)": "benign_kidney",
    "Benign proximal tubule": "benign_proximal_tubule",
    "Benign Proximal Tubule": "benign_proximal_tubule",
    "Stroma/other": "stroma_other", "Stroma/Other": "stroma_other",
    "Necrosis": "necrosis", "Artifact": "artifact", "Artefact": "artifact",
    "Unknown": "unknown",
}


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _required_text(data: Mapping[str, Any], key: str) -> str:
    value = data.get(key)
    if not isinstance(value, str) or not value.strip() or value != value.strip():
        raise ValueError(f"{key} must be a nonempty string without outer whitespace")
    return value


def _positive_number(value: Any, label: str, *, integer: bool = False) -> float | int:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{label} must be a positive finite number")
    try:
        finite = math.isfinite(value)
    except OverflowError:
        finite = False
    if not finite or value <= 0 or (integer and not isinstance(value, int)):
        raise ValueError(f"{label} must be a positive finite {'integer' if integer else 'number'}")
    return value


def _evidence(entries: Any, base_dir: Path, label: str, *, required: bool) -> list[dict]:
    if not isinstance(entries, list) or (required and not entries):
        raise ValueError(f"{label} must be {'a nonempty' if required else 'a'} list of hashed evidence files")
    verified = []
    seen = set()
    for entry in entries:
        if not isinstance(entry, dict):
            raise ValueError(f"{label} entries must contain path and sha256")
        raw_path = _required_text(entry, "path")
        expected_hash = entry.get("sha256")
        if not isinstance(expected_hash, str) or not re.fullmatch(r"[0-9a-f]{64}", expected_hash):
            raise ValueError(f"{label}: sha256 must be 64 lowercase hexadecimal characters")
        path = Path(raw_path).expanduser()
        path = (base_dir / path).resolve() if not path.is_absolute() else path.resolve()
        if path in seen:
            raise ValueError(f"{label}: duplicate evidence path {raw_path}")
        seen.add(path)
        if not path.is_file() or _sha256(path) != expected_hash:
            raise ValueError(f"{label}: missing file or sha256 mismatch: {raw_path}")
        verified.append({"path": raw_path, "sha256": expected_hash})
    return verified


def _validate_metadata(metadata: Mapping[str, Any], expected: Mapping[str, Any],
                       base_dir: Path) -> dict:
    if metadata.get("schema_version") != SCHEMA_VERSION:
        raise ValueError(f"schema_version must be {SCHEMA_VERSION}")
    _required_text(metadata, "review_id")
    for key in ("patient", "file_id", "file_name"):
        actual = _required_text(metadata, key)
        if actual != expected.get(key):
            raise ValueError(f"Exact-slide {key} does not match the trusted manifest")
    file_id = metadata["file_id"]
    try:
        canonical_uuid = str(uuid.UUID(file_id))
    except ValueError as exc:
        raise ValueError("file_id must be a canonical GDC UUID") from exc
    if canonical_uuid != file_id or Path(metadata["file_name"]).name != metadata["file_name"]:
        raise ValueError("file_id must be canonical and file_name must be a full basename")
    if metadata.get("coordinate_space") != COORDINATE_SPACE:
        raise ValueError(f"coordinate_space must be {COORDINATE_SPACE}; thumbnail coordinates are not accepted")
    for key in ("native_width", "native_height"):
        value = _positive_number(metadata.get(key), key, integer=True)
        if value != expected.get(key):
            raise ValueError(f"{key} does not match trusted native slide geometry")
    for key in ("mpp_x", "mpp_y"):
        value = _positive_number(metadata.get(key), key)
        trusted = _positive_number(expected.get(key), f"trusted {key}")
        if not math.isclose(value, trusted, rel_tol=0, abs_tol=1e-6):
            raise ValueError(f"{key} does not match trusted native slide geometry")
    status = metadata.get("status")
    if status not in {"draft", "reviewed", "validated"}:
        raise ValueError("status must be draft, reviewed, or validated")
    if metadata.get("coverage_scope") not in {"selected_regions", "whole_slide_tissue"}:
        raise ValueError("coverage_scope must be selected_regions or whole_slide_tissue")
    assistance = metadata.get("annotation_assistance", "none")
    if assistance not in {"none", "model_proposals"}:
        raise ValueError("annotation_assistance must be none or model_proposals")
    reviewer_type = metadata.get("reviewer_type")
    if reviewer_type not in {None, "human", "model"}:
        raise ValueError("reviewer_type must be null, human, or model")
    role = metadata.get("reviewer_role", "")
    if role not in {"", "pathologist", "expert_pathology_reviewer", "other"}:
        raise ValueError("reviewer_role is not a supported reviewer role")
    for key in ("reviewer_id", "annotation_method"):
        value = metadata.get(key, "")
        if not isinstance(value, str) or value != value.strip():
            raise ValueError(f"{key} must be a string without outer whitespace")
    for key in ("blinded_to_rna", "blinded_to_outcomes"):
        value = metadata.get(key)
        if value is not None and not isinstance(value, bool):
            raise ValueError(f"{key} must be boolean or null")
    is_reviewed = status != "draft"
    if is_reviewed:
        if reviewer_type != "human":
            raise ValueError("Reviewed annotations require a human reviewer; a model is not a reviewer")
        for key in ("reviewer_id", "reviewer_role", "annotation_method"):
            _required_text(metadata, key)
        for key in ("blinded_to_rna", "blinded_to_outcomes"):
            if not isinstance(metadata.get(key), bool):
                raise ValueError(f"Reviewed annotations require an explicit boolean {key}")
    evidence = _evidence(metadata.get("evidence_files", []), base_dir, "evidence_files", required=is_reviewed)
    validation_evidence = _evidence(metadata.get("validation_evidence_files", []), base_dir,
                                    "validation_evidence_files", required=status == "validated")
    if status == "validated":
        independent = _required_text(metadata, "independent_reviewer_id")
        if independent == metadata["reviewer_id"]:
            raise ValueError("Validated annotations require a different independent_reviewer_id")
    return {"evidence_files": evidence, "validation_evidence_files": validation_evidence,
            "annotation_assistance": assistance}


def _polygon_coordinates(geometry: dict, label: str) -> None:
    geometry_type = geometry.get("type")
    coordinates = geometry.get("coordinates")
    if geometry_type not in {"Polygon", "MultiPolygon"} or not isinstance(coordinates, list):
        raise ValueError(f"{label}: only Polygon and MultiPolygon geometries are accepted")
    polygons = [coordinates] if geometry_type == "Polygon" else coordinates
    if not polygons:
        raise ValueError(f"{label}: empty polygon")
    for polygon in polygons:
        if not isinstance(polygon, list) or not polygon:
            raise ValueError(f"{label}: polygon requires an exterior ring")
        for ring in polygon:
            if not isinstance(ring, list) or len(ring) < 4:
                raise ValueError(f"{label}: polygon rings require at least four positions")
            for point in ring:
                if not isinstance(point, list) or len(point) != 2:
                    raise ValueError(f"{label}: positions must be 2D native-level0 x,y pixels")
                for value in point:
                    try:
                        finite = (not isinstance(value, bool) and isinstance(value, (int, float))
                                  and math.isfinite(value))
                    except OverflowError:
                        finite = False
                    if not finite:
                        raise ValueError(f"{label}: coordinates must be finite numbers")
            if ring[0] != ring[-1]:
                raise ValueError(f"{label}: polygon rings must be explicitly closed")


def _canonical_class(properties: Any, feature_id: str) -> str:
    if not isinstance(properties, dict):
        raise ValueError(f"Feature {feature_id}: properties must specify a class")
    values = []
    if "class" in properties:
        values.append(properties["class"])
    if "classification" in properties:
        classification = properties["classification"]
        if not isinstance(classification, dict) or "name" not in classification:
            raise ValueError(f"Feature {feature_id}: classification requires name")
        values.append(classification["name"])
    if not values or any(not isinstance(v, str) or v not in CLASS_ALIASES for v in values):
        raise ValueError(f"Feature {feature_id}: class must use the explicit annotation taxonomy")
    canonical = {CLASS_ALIASES[v] for v in values}
    if len(canonical) != 1:
        raise ValueError(f"Feature {feature_id}: conflicting class and classification.name")
    return canonical.pop()


def _parse_features(document: Any, metadata: Mapping[str, Any], *, classified: bool) -> list[dict]:
    if not isinstance(document, dict) or document.get("type") != "FeatureCollection":
        raise ValueError("Annotations must be a GeoJSON FeatureCollection")
    if "crs" in document:
        raise ValueError("Geographic CRS is incompatible with native-level0 pixel coordinates")
    for key in ("review_id", "coordinate_space"):
        if key in document and document[key] != metadata[key]:
            raise ValueError(f"GeoJSON {key} does not match the owner sidecar")
    features = document.get("features")
    if not isinstance(features, list):
        raise ValueError("GeoJSON features must be a list")
    slide_bounds = box(0, 0, metadata["native_width"], metadata["native_height"])
    parsed, seen = [], set()
    for index, feature in enumerate(features):
        if not isinstance(feature, dict) or feature.get("type") != "Feature":
            raise ValueError(f"Feature {index}: type must be Feature")
        feature_id = feature.get("id")
        if (isinstance(feature_id, bool) or not isinstance(feature_id, (str, int))
                or not str(feature_id).strip()):
            raise ValueError(f"Feature {index}: a nonempty unique id is required")
        feature_id = str(feature_id)
        if feature_id in seen:
            raise ValueError(f"Duplicate feature id: {feature_id}")
        seen.add(feature_id)
        geometry = feature.get("geometry")
        if not isinstance(geometry, dict):
            raise ValueError(f"Feature {feature_id}: missing polygon geometry")
        _polygon_coordinates(geometry, f"Feature {feature_id}")
        polygon = shape(geometry)
        if polygon.is_empty or not polygon.is_valid or polygon.area <= 0:
            raise ValueError(f"Feature {feature_id}: invalid or zero-area polygon: {explain_validity(polygon)}")
        if not slide_bounds.covers(polygon):
            raise ValueError(f"Feature {feature_id}: polygon is out of native slide bounds")
        class_name = _canonical_class(feature.get("properties"), feature_id) if classified else None
        parsed.append({"id": feature_id, "class": class_name, "geometry": polygon})
    if parsed:
        geometries = [feature["geometry"] for feature in parsed]
        tree = STRtree(geometries)
        for left, polygon in enumerate(geometries):
            for candidate in tree.query(polygon):
                right = int(candidate)
                if right > left and polygon.intersection(geometries[right]).area > AREA_TOLERANCE_PIXELS2:
                    raise ValueError(f"Overlapping polygons {parsed[left]['id']} and {parsed[right]['id']}; "
                                     "same-class and cross-class overlaps must be resolved explicitly")
    return parsed


def measure_annotations(geojson: Mapping[str, Any], metadata: Mapping[str, Any],
                        expected_slide: Mapping[str, Any], *, base_dir: str | Path = ".") -> dict:
    """Validate an annotation pair and return explicitly scoped area measurements.

    ``expected_slide`` is trusted owner data with patient, file_id, file_name,
    native_width, native_height, mpp_x, mpp_y; it must not be copied from the
    reviewer sidecar. The CLI joins the frozen slide manifest to native read QC.

    The sidecar additionally requires schema_version, review_id,
    coordinate_space, coverage_scope and status. Drafts allow blank reviewer_id,
    reviewer_role and annotation_method, null reviewer_type and blinding flags,
    and no evidence. Reviewed/validated annotations require human identity, role,
    method, boolean blinded_to_rna/blinded_to_outcomes and evidence_files entries
    {path, sha256}. Paths resolve relative to base_dir. Validated status requires
    a different independent_reviewer_id and validation_evidence_files. These are
    recorded attestations, not software verification of credentials or accuracy.

    Whole-slide coverage additionally requires reference_tissue_geojson
    {path, sha256}: a separately defined native-level0 tissue footprint that all
    annotation classes fully partition. A draft without a reference remains
    measurable only within its annotated regions. Unknown, artifact and necrosis
    are excluded from classified evaluable area. Benign proximal tubule requires
    an identified human expert even in a draft. Boundary-touching polygons are
    allowed; every positive-area overlap is rejected within numerical tolerance.
    """
    if not isinstance(metadata, Mapping) or not isinstance(expected_slide, Mapping):
        raise ValueError("metadata and expected_slide must be mappings")
    base_dir = Path(base_dir)
    checked = _validate_metadata(metadata, expected_slide, base_dir)
    features = _parse_features(geojson, metadata, classified=True)
    if metadata["status"] != "draft" and not features:
        raise ValueError("Reviewed annotations cannot be empty")
    if any(feature["class"] == "benign_proximal_tubule" for feature in features):
        if (metadata.get("reviewer_role") not in EXPERT_ROLES or metadata.get("reviewer_type") != "human"
                or not metadata.get("reviewer_id")):
            raise ValueError("Benign proximal tubule requires an identified human expert pathology reviewer")
    class_areas = {name: 0.0 for name in CLASSES}
    for feature in features:
        class_areas[feature["class"]] += float(feature["geometry"].area)
    total = sum(class_areas.values())
    evaluable = sum(class_areas[name] for name in EVALUABLE_CLASSES)
    reference_entry = metadata.get("reference_tissue_geojson")
    reference_area = uncovered_area = excess_area = None
    coverage_verified = False
    if reference_entry is not None:
        _evidence([reference_entry], base_dir, "reference_tissue_geojson", required=True)
        reference_path = Path(reference_entry["path"]).expanduser()
        if not reference_path.is_absolute():
            reference_path = base_dir / reference_path
        reference = _parse_features(_load_json(reference_path, expected_sha256=reference_entry["sha256"]),
                                    metadata, classified=False)
        if not reference:
            raise ValueError("reference_tissue_geojson must contain a nonempty tissue footprint")
        reference_union = unary_union([feature["geometry"] for feature in reference])
        annotation_union = unary_union([feature["geometry"] for feature in features])
        reference_area = float(reference_union.area)
        uncovered_area = float(reference_union.difference(annotation_union).area)
        excess_area = float(annotation_union.difference(reference_union).area)
        tolerance = max(AREA_TOLERANCE_PIXELS2, reference_area * 1e-12)
        coverage_verified = uncovered_area <= tolerance and excess_area <= tolerance
        if metadata["coverage_scope"] == "whole_slide_tissue" and not coverage_verified:
            raise ValueError("Whole-slide polygons must partition the reference tissue footprint: "
                             f"uncovered={uncovered_area:g}, excess={excess_area:g} native pixels²")
    if (metadata["coverage_scope"] == "whole_slide_tissue" and metadata["status"] != "draft"
            and not coverage_verified):
        raise ValueError("Reviewed whole_slide_tissue requires a hashed reference_tissue_geojson and complete coverage")
    whole_slide = (metadata["coverage_scope"] == "whole_slide_tissue"
                   and coverage_verified and metadata["status"] != "draft")
    scale = float(metadata["mpp_x"]) * float(metadata["mpp_y"])
    fractions = {name: class_areas[name] / evaluable if evaluable else None for name in EVALUABLE_CLASSES}
    excluded_fractions = {name: class_areas[name] / total if total else None
                          for name in ("necrosis", "artifact", "unknown")}
    status = metadata["status"]
    measurement_status = ("awaiting_annotations" if not features else
                          "exploratory_unreviewed_area" if status == "draft" else
                          "reviewer_attested_area_unvalidated" if status == "reviewed" else
                          "independent_review_attested_area")
    return {
        "schema_version": SCHEMA_VERSION,
        "review_id": metadata["review_id"],
        "patient": metadata["patient"], "file_id": metadata["file_id"], "file_name": metadata["file_name"],
        "coordinate_space": COORDINATE_SPACE,
        "native_width": metadata["native_width"], "native_height": metadata["native_height"],
        "mpp_x": metadata["mpp_x"], "mpp_y": metadata["mpp_y"],
        "annotation_status": status, "measurement_status": measurement_status,
        "analysis_use": "exploratory", "automatically_eligible_for_primary_h2": False,
        "measurement_basis": "histologic_polygon_area_not_nuclei_counts_or_DNA_purity",
        "fraction_denominator": "tumor + benign_kidney_other_or_unspecified + benign_proximal_tubule + stroma_other",
        "excluded_from_evaluable_denominator": ["necrosis", "artifact", "unknown"],
        "requested_coverage_scope": metadata["coverage_scope"],
        "measured_scope": "whole_slide_classified_evaluable_tissue" if whole_slide else "annotated_classified_evaluable_regions",
        "reference_partition_verified": coverage_verified,
        "coverage_verification_limit": "Partition checks establish agreement with the supplied tissue footprint; coverage of all physical slide tissue remains a reviewer attestation.",
        "reference_tissue_area_native_pixels2": reference_area,
        "reference_uncovered_area_native_pixels2": uncovered_area,
        "annotation_outside_reference_area_native_pixels2": excess_area,
        "n_features": len(features),
        "class_area_native_pixels2": class_areas,
        "class_area_um2": {name: area * scale for name, area in class_areas.items()},
        "total_annotated_area_native_pixels2": total,
        "classified_evaluable_area_native_pixels2": evaluable,
        "classified_evaluable_fraction_of_annotated_area": evaluable / total if total else None,
        "area_fraction_of_classified_evaluable_annotation": fractions,
        "excluded_area_fraction_of_total_annotation": excluded_fractions,
        "whole_slide_tumor_area_fraction_of_classified_evaluable_tissue": fractions["tumor"] if whole_slide else None,
        "reviewer_type": metadata.get("reviewer_type"), "reviewer_id": metadata.get("reviewer_id", ""),
        "reviewer_role": metadata.get("reviewer_role", ""),
        "independent_reviewer_id": metadata.get("independent_reviewer_id", ""),
        "blinded_to_rna": metadata.get("blinded_to_rna"),
        "blinded_to_outcomes": metadata.get("blinded_to_outcomes"),
        "both_blindings_attested": (status != "draft" and metadata.get("blinded_to_rna") is True
                                    and metadata.get("blinded_to_outcomes") is True),
        "annotation_method": metadata.get("annotation_method", ""),
        "annotation_assistance": checked["annotation_assistance"],
        "evidence_files": checked["evidence_files"],
        "validation_evidence_files": checked["validation_evidence_files"],
        "reference_tissue_geojson": reference_entry,
        "review_attestation_limit": "Reviewer identity, credentials, blinding and scientific accuracy are attestations, not independently verified by software.",
        "overlap_area_tolerance_native_pixels2": AREA_TOLERANCE_PIXELS2,
        "shapely_version": shapely.__version__,
    }


def _load_json(path: str | Path, *, expected_sha256: str | None = None) -> dict:
    def reject_constant(value):
        raise ValueError(f"Nonfinite JSON value is not allowed: {value}")

    def unique_object(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"Duplicate JSON key: {key}")
            result[key] = value
        return result

    raw = Path(path).read_bytes()
    if expected_sha256 is not None and hashlib.sha256(raw).hexdigest() != expected_sha256:
        raise ValueError(f"{path}: sha256 mismatch while loading JSON")
    value = json.loads(raw.decode("utf-8"), parse_constant=reject_constant, object_pairs_hook=unique_object)
    if not isinstance(value, dict):
        raise ValueError(f"{path}: expected a JSON object")
    return value


def _csv_rows(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"{path}: missing or duplicate CSV column names")
        return list(reader)


def load_expected_slide(metadata: Mapping[str, Any], manifest_path: str | Path,
                        native_geometry_path: str | Path) -> dict:
    """Join independently recorded slide identity to successful native read QC."""
    file_id = _required_text(metadata, "file_id")
    manifest_rows = [row for row in _csv_rows(Path(manifest_path)) if row.get("file_id") == file_id]
    geometry_rows = [row for row in _csv_rows(Path(native_geometry_path)) if row.get("file_id") == file_id]
    if len(manifest_rows) != 1 or len(geometry_rows) != 1:
        raise ValueError("Exact UUID must have one manifest row and one native geometry row")
    slide, native = manifest_rows[0], geometry_rows[0]
    if slide.get("patient") != native.get("patient") or native.get("status") != "sampled_reads_passed":
        raise ValueError("Native geometry patient or successful read status does not match manifest")
    if Path(native.get("raw_path", "")).name != slide.get("file_name"):
        raise ValueError("Native geometry raw filename does not match the manifest full filename")
    try:
        return {"patient": slide["patient"], "file_id": slide["file_id"], "file_name": slide["file_name"],
                "native_width": int(native["width"]), "native_height": int(native["height"]),
                "mpp_x": float(native["mpp_x"]), "mpp_y": float(native["mpp_y"])}
    except (KeyError, ValueError) as exc:
        raise ValueError("Native geometry requires valid width, height, mpp_x and mpp_y") from exc


def _write_new_or_verify(path: Path, content: str) -> None:
    """Publish a complete output without replacing an existing result, even on races."""
    path.parent.mkdir(parents=True, exist_ok=True)
    data = content.encode("utf-8")
    if path.exists():
        if not path.is_file() or path.read_bytes() != data:
            raise FileExistsError(f"Refusing to overwrite different annotation measurement: {path}")
        return
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.", delete=False) as stream:
            temporary = Path(stream.name)
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        try:
            os.link(temporary, path)
        except FileExistsError:
            if path.read_bytes() != data:
                raise FileExistsError(f"Refusing to overwrite different annotation measurement: {path}") from None
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--geojson", required=True, type=Path)
    parser.add_argument("--metadata", required=True, type=Path, help="Separate owner sidecar with exact slide identity")
    parser.add_argument("--output", required=True, type=Path, help="New immutable measurement JSON")
    parser.add_argument("--manifest", type=Path, default=C.MANIFEST_CSV)
    parser.add_argument("--geometry", type=Path,
                        default=C.STUDY / "runs" / "raw_slides_2026-11-05" / "native_qc_completed.csv")
    args = parser.parse_args(argv)
    source_paths = {"geojson": args.geojson, "metadata": args.metadata,
                    "slide_manifest": args.manifest, "native_geometry": args.geometry}
    source_hashes = {name: _sha256(path) for name, path in source_paths.items()}
    metadata = _load_json(args.metadata, expected_sha256=source_hashes["metadata"])
    geojson = _load_json(args.geojson, expected_sha256=source_hashes["geojson"])
    review_id = _required_text(metadata, "review_id")
    if args.geojson.stem not in {review_id, review_id + ".annotations"}:
        raise ValueError("Reviewer GeoJSON filename must be review_id.geojson or review_id.annotations.geojson")
    expected = load_expected_slide(metadata, args.manifest, args.geometry)
    result = measure_annotations(geojson, metadata, expected, base_dir=args.metadata.parent)
    if any(_sha256(path) != source_hashes[name] for name, path in source_paths.items()):
        raise ValueError("An annotation or identity source changed during measurement; no output was written")
    result["source_sha256"] = source_hashes
    _write_new_or_verify(args.output, json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(f"{result['review_id']}: {result['measurement_status']}; {result['n_features']} polygons; {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
