"""Exploratory CTM texture composition on complete probability-sampled frames.

Reads original WSI pixels, never annotated screenshots. The primary 0.25 µm/pixel
grid is an engineering scale choice, with a separate native-grid sensitivity.
Model contexts are full 256x256; their assigned cells are clipped to the sampled
inner frame. Every sampling stratum and model class, including empty, is retained.
Outputs describe fixed-model texture assignments, not validated histology, benign
proximal tubules, nuclei fractions, DNA purity, or primary H2 covariates.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
import platform
from typing import Any

import numpy as np
import pandas as pd
import PIL
from PIL import Image

from . import config as C
from .slide_annotations import COORDINATE_SPACE, load_expected_slide

CLASS_NAMES = ("empty", "blood", "cancer", "normal", "stroma", "other")
TTA_VIEWS = ("identity", "horizontal_flip", "vertical_flip", "horizontal_vertical_flip")
PRIMARY_SCALE = "primary_0p25_um_per_pixel"
NATIVE_SCALE = "native_input_grid"
SCALES = (PRIMARY_SCALE, NATIVE_SCALE)
UNKNOWN_THRESHOLDS = (0.5, 0.7, 0.9)
RUN = C.STUDY / "runs" / "raw_slides_2026-11-05"
DEFAULT_PACKET = RUN / "annotation_methodology" / "review_packet_v1"
DEFAULT_PIXELS = C.REPO / "data" / "processed" / "raw_slides_2026-11-05" / "annotation_review_v1"


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _json(path):
    def reject(value):
        raise ValueError(f"Nonfinite JSON constant: {value}")
    return json.loads(Path(path).read_text(encoding="utf-8"), parse_constant=reject)


def _write_json(path, value):
    with Path(path).open("x", encoding="utf-8") as stream:
        json.dump(value, stream, indent=2, allow_nan=False, sort_keys=True)
        stream.write("\n")


def _bool_values(series):
    if series.isna().any() or not series.astype(str).str.lower().isin(["true", "false"]).all():
        raise ValueError("Selection flags must be explicit booleans")
    return series.astype(str).str.lower().eq("true")


def _identity(metadata, expected):
    if metadata.get("coordinate_space") != COORDINATE_SPACE:
        raise ValueError("Owner metadata must specify native_level0_pixels")
    for name in ("patient", "file_id", "file_name", "native_width", "native_height"):
        if metadata.get(name) != expected.get(name):
            raise ValueError(f"Exact slide identity/native geometry mismatch: {name}")
    for name in ("mpp_x", "mpp_y"):
        if (not isinstance(metadata.get(name), (int, float)) or isinstance(metadata[name], bool)
                or not math.isfinite(metadata[name]) or metadata[name] <= 0
                or not math.isclose(metadata[name], expected[name], rel_tol=0, abs_tol=1e-6)):
            raise ValueError(f"Exact native pixel scale mismatch: {name}")
    if not isinstance(metadata.get("review_id"), str) or not metadata["review_id"].strip():
        raise ValueError("Opaque slide review_id is required")


def validate_sampling_plan(plan, population, metadata, *, frame_um=250.0):
    """Check full-image frame population and unchanged complete SRS selection."""
    columns = {"frame_id", "review_id", "x", "y", "width", "height", "area_um2", "stratum",
               "population_n", "sample_n", "inclusion_probability", "selected"}
    if not columns <= set(plan) or not columns <= set(population) or plan.empty or population.empty:
        raise ValueError("A nonempty plan and full frame population with design columns are required")
    for table in (plan, population):
        if table.frame_id.isna().any() or table.frame_id.duplicated().any():
            raise ValueError("Missing or duplicate frame IDs")
        if not table.review_id.eq(metadata["review_id"]).all() or not table.stratum.isin(["candidate", "other"]).all():
            raise ValueError("Sampling slide identity or strata changed")
        numeric = table[["x", "y", "width", "height", "area_um2", "population_n", "sample_n", "inclusion_probability"]].to_numpy(float)
        if not np.isfinite(numeric).all():
            raise ValueError("Finite sampling geometry and design parameters required")
        integers = table[["x", "y", "width", "height", "population_n", "sample_n"]].to_numpy(float)
        if (integers != np.floor(integers)).any() or (table[["x", "y"]].to_numpy() < 0).any() or (table[["width", "height"]].to_numpy() <= 0).any():
            raise ValueError("Native frame geometry and counts must be valid integers")
        area = table.width * table.height * metadata["mpp_x"] * metadata["mpp_y"]
        if not np.allclose(table.area_um2, area, rtol=1e-12, atol=1e-7):
            raise ValueError("Sampling physical area does not match native geometry/MPP")
    width, height = metadata["native_width"], metadata["native_height"]
    fw, fh = max(1, round(frame_um / metadata["mpp_x"])), max(1, round(frame_um / metadata["mpp_y"]))
    expected = {(x, y, min(fw, width-x), min(fh, height-y))
                for y in range(0, height, fh) for x in range(0, width, fw)}
    actual = list(population[["x", "y", "width", "height"]].itertuples(index=False, name=None))
    if len(actual) != len(expected) or set(actual) != expected:
        raise ValueError("Finite frame population must partition the entire native image, including edge/background frames")
    selected = population.loc[_bool_values(population.selected)].set_index("frame_id")
    if not _bool_values(plan.selected).all() or set(selected.index) != set(plan.frame_id):
        raise ValueError("Plan must contain every selected frame exactly once")
    a, b = plan.set_index("frame_id").sort_index(), selected.sort_index()
    for column in sorted(columns - {"frame_id", "selected"}):
        if column in {"review_id", "stratum"}:
            equal = a[column].equals(b[column])
        else:
            equal = np.allclose(a[column], b[column], rtol=1e-12, atol=1e-9)
        if not equal:
            raise ValueError(f"Frozen selected frame changed: {column}")
    for stratum, group in population.groupby("stratum"):
        N = len(group)
        n = int((selected.stratum == stratum).sum())
        if (n < 1 or not group.population_n.eq(N).all() or not group.sample_n.eq(n).all()
                or not np.allclose(group.inclusion_probability, n/N, rtol=1e-12, atol=1e-14)):
            raise ValueError(f"Every nonempty stratum requires complete positive-probability SRS metadata: {stratum}")
    return plan.sort_values("frame_id").reset_index(drop=True)


def tessellate_frame(frame, metadata, scale=PRIMARY_SCALE):
    """Partition the actual inner frame while retaining full-size model contexts.

    Coordinates are continuous native-level0 pixel boundaries. Harmonized contexts
    have exactly 64x64 µm field of view; native contexts have 256x256 source pixels.
    A clipped edge cell inherits its full-context prediction, an explicit spatial
    approximation rather than an independent pixel segmentation.
    """
    if scale not in SCALES:
        raise ValueError("Unknown physical scale")
    mpp_x, mpp_y = metadata["mpp_x"], metadata["mpp_y"]
    target_x, target_y = (0.25, 0.25) if scale == PRIMARY_SCALE else (mpp_x, mpp_y)
    step_x, step_y = 256 * target_x/mpp_x, 256 * target_y/mpp_y
    x, y, width, height = [float(frame[key]) for key in ("x", "y", "width", "height")]
    if (not np.isfinite([x, y, width, height, step_x, step_y]).all() or min(width, height, step_x, step_y) <= 0
            or min(x, y) < 0 or x+width > metadata["native_width"] or y+height > metadata["native_height"]):
        raise ValueError("Frame must be positive and inside the exact native image")
    records = []
    for row in range(math.ceil(height/step_y)):
        y0, y1 = y + row*step_y, min(y+height, y + (row+1)*step_y)
        for column in range(math.ceil(width/step_x)):
            x0, x1 = x + column*step_x, min(x+width, x + (column+1)*step_x)
            physical_area = (x1-x0)*(y1-y0)*mpp_x*mpp_y
            in_width = max(0.0, min(x0+step_x, metadata["native_width"]) - max(0.0, x0))
            in_height = max(0.0, min(y0+step_y, metadata["native_height"]) - max(0.0, y0))
            records.append(dict(cell_id=f"{frame['frame_id']}__{scale}__r{row:03}c{column:03}",
                frame_id=frame["frame_id"], review_id=metadata["review_id"], scale=scale,
                stratum=frame["stratum"], frame_x=x, frame_y=y, frame_width=width, frame_height=height,
                frame_area_um2=float(frame["area_um2"]), inclusion_probability=float(frame["inclusion_probability"]),
                cell_row=row, cell_column=column, cell_x_l0=x0, cell_y_l0=y0,
                cell_width_l0=x1-x0, cell_height_l0=y1-y0, cell_area_um2=physical_area,
                cell_ht_area_um2=physical_area/float(frame["inclusion_probability"]),
                context_x_l0=x0, context_y_l0=y0, context_width_l0=step_x, context_height_l0=step_y,
                context_outside_image_fraction=max(0.0, 1-in_width*in_height/(step_x*step_y)),
                input_mpp_x=target_x, input_mpp_y=target_y))
    actual_area = sum(record["cell_area_um2"] for record in records)
    if not math.isclose(actual_area, float(frame["area_um2"]), rel_tol=1e-10, abs_tol=1e-7):
        raise ValueError("Cell tessellation does not preserve the sampled frame physical area")
    return records


def read_context(slide, cell):
    """Read original level0 RGB pixels and resample a precise physical context."""
    x, y = cell["context_x_l0"], cell["context_y_l0"]
    width, height = cell["context_width_l0"], cell["context_height_l0"]
    left, top = math.floor(x), math.floor(y)
    right, bottom = math.ceil(x+width), math.ceil(y+height)
    region = slide.read_region((left, top), 0, (right-left, bottom-top))
    # OpenSlide returns transparent pixels beyond the image. Preserve real RGB
    # pixels and explicitly use white padding for out-of-image context only.
    if region.mode == "RGBA":
        rgb = Image.new("RGB", region.size, "white")
        rgb.paste(region, mask=region.getchannel("A"))
    else:
        rgb = region.convert("RGB")
    if width == height == 256 and x == left and y == top:
        result = rgb
    else:
        result = rgb.transform((256, 256), Image.Transform.EXTENT,
            (x-left, y-top, x+width-left, y+height-top), resample=Image.Resampling.BICUBIC)
    array = np.asarray(result, dtype=np.uint8)
    if array.shape != (256, 256, 3):
        raise ValueError("Native model contexts must become exact 256x256 RGB")
    return array


def prediction_records(cells, predictions):
    """Flatten every raw/TTA output; no class bias, filtering or calibration."""
    n = len(cells)
    arrays = {key: np.asarray(value) for key, value in predictions.items()}
    shapes = {"logits": (n, 6), "probabilities": (n, 6), "tta_mean_probabilities": (n, 6),
              "tta_probabilities": (n, 4, 6)}
    shapes.update({key: (n,) for key in ("predicted_class", "entropy", "tta_predicted_class",
        "tta_predictive_entropy", "tta_expected_entropy", "tta_js_disagreement", "tta_vote_disagreement")})
    if any(key not in arrays or arrays[key].shape != size or not np.isfinite(arrays[key]).all()
           for key, size in shapes.items()):
        raise ValueError("Model must return all finite raw identity and four-view TTA outputs")
    for key in ("probabilities", "tta_mean_probabilities", "tta_probabilities"):
        p = arrays[key]
        if (p < 0).any() or (p > 1).any() or not np.allclose(p.sum(axis=-1), 1, atol=1e-5):
            raise ValueError("Model probabilities must be nonnegative normalized class distributions")
    for pred_key, p_key in (("predicted_class", "probabilities"), ("tta_predicted_class", "tta_mean_probabilities")):
        if not np.array_equal(arrays[pred_key], arrays[p_key].argmax(axis=1)):
            raise ValueError("Raw/mean-TTA argmax disagrees with class probabilities")
    records = []
    for index, cell in enumerate(cells):
        record = dict(cell)
        record.update(raw_class=CLASS_NAMES[int(arrays["predicted_class"][index])],
                      raw_class_index=int(arrays["predicted_class"][index]),
                      tta_class=CLASS_NAMES[int(arrays["tta_predicted_class"][index])],
                      tta_class_index=int(arrays["tta_predicted_class"][index]),
                      raw_max_probability=float(arrays["probabilities"][index].max()))
        for key in ("entropy", "tta_predictive_entropy", "tta_expected_entropy", "tta_js_disagreement", "tta_vote_disagreement"):
            record[key] = float(arrays[key][index])
        for class_index, class_name in enumerate(CLASS_NAMES):
            for key, prefix in (("logits", "raw_logit"), ("probabilities", "raw_probability"),
                                ("tta_mean_probabilities", "tta_mean_probability")):
                record[f"{prefix}_{class_name}"] = float(arrays[key][index, class_index])
            for view, view_name in enumerate(TTA_VIEWS):
                record[f"tta_{view_name}_probability_{class_name}"] = float(arrays["tta_probabilities"][index, view, class_index])
        records.append(record)
    return records


def _ratio_se(frame_values, frame_denominator, plan, ratio, denominator_total):
    variance, noncensus = 0.0, False
    residual = frame_values - ratio*frame_denominator
    for _, group in plan.groupby("stratum"):
        n, N = len(group), float(group.population_n.iloc[0])
        if n == N:
            continue
        noncensus = True
        if n < 2:
            return None, "unavailable_n1_noncensus_stratum"
        values = residual.loc[group.frame_id].to_numpy(float)
        variance += N*N*(1-n/N)*float(np.var(values, ddof=1))/n
    if noncensus and variance <= 1e-20:
        return None, "degenerate_observed_variance_not_evidence_of_absence"
    return math.sqrt(max(0.0, variance))/denominator_total, "sampling_only_fixed_model_ratio_linearization"


def summarize_cells(cells, plan, metadata, scale):
    """Estimate fixed-model class area with frame SRS weights, never cell CIs."""
    if cells.empty or cells.cell_id.duplicated().any() or set(cells.frame_id) != set(plan.frame_id):
        raise ValueError("Every sampled frame requires complete unique model cells")
    expected_cells = {cell["cell_id"]: cell for frame in plan.to_dict("records")
                      for cell in tessellate_frame(frame, metadata, scale)}
    if set(cells.cell_id) != set(expected_cells):
        raise ValueError("Every cell of every inner frame must be measured; no foreground selection")
    for row in cells.to_dict("records"):
        for key in ("cell_x_l0", "cell_y_l0", "cell_width_l0", "cell_height_l0", "cell_area_um2", "inclusion_probability"):
            if not math.isclose(row[key], expected_cells[row["cell_id"]][key], rel_tol=1e-10, abs_tol=1e-8):
                raise ValueError(f"Cell geometry/area weight changed: {key}")
    plan = plan.set_index("frame_id", drop=False)
    weighted_area = cells.cell_area_um2/cells.inclusion_probability
    estimated_image_area = float(weighted_area.sum())
    known_image_area = metadata["native_width"]*metadata["native_height"]*metadata["mpp_x"]*metadata["mpp_y"]
    raw = cells[[f"raw_probability_{name}" for name in CLASS_NAMES]].to_numpy(float)
    tta = cells[[f"tta_mean_probability_{name}" for name in CLASS_NAMES]].to_numpy(float)
    if any((not np.isfinite(p).all() or (p < 0).any() or (p > 1).any()
            or not np.allclose(p.sum(1), 1, atol=1e-5)) for p in (raw, tta)):
        raise ValueError("All cells require valid raw and TTA class probabilities")
    hard = np.eye(6)[raw.argmax(1)]
    tta_hard = np.eye(6)[tta.argmax(1)]
    methods = {}
    for method, probabilities in (("raw_softmax", raw), ("raw_argmax", hard),
                                   ("tta_mean_softmax", tta), ("tta_mean_argmax", tta_hard)):
        cell_class_area = probabilities*cells.cell_area_um2.to_numpy()[:, None]
        area = (probabilities*weighted_area.to_numpy()[:, None]).sum(0)
        nonempty_area = float(area[1:].sum())
        frame_class = pd.DataFrame(cell_class_area, index=cells.frame_id, columns=CLASS_NAMES).groupby(level=0).sum()
        frame_area = cells.groupby("frame_id").cell_area_um2.sum()
        classes = {}
        for index, name in enumerate(CLASS_NAMES):
            ratio = float(area[index]/estimated_image_area)
            se, status = _ratio_se(frame_class[name], frame_area, plan, ratio, estimated_image_area)
            classes[name] = dict(area_ht_um2=float(area[index]), full_image_area_ratio=ratio,
                area_ht_over_known_image_area=float(area[index]/known_image_area),
                conditional_on_model_nonempty_area=float(area[index]/nonempty_area) if index and nonempty_area else None,
                full_image_area_ratio_sampling_se=se, sampling_se_status=status)
        methods[method] = dict(classes=classes, nonempty_model_area_ht_um2=nonempty_area,
            model_nonempty_fraction_of_estimated_full_image=nonempty_area/estimated_image_area,
            nonempty_denominator="sum of this method's blood+cancer+normal+stroma+other model areas; not nuclei or validated tissue")
    thresholds = {}
    for threshold in UNKNOWN_THRESHOLDS:
        accepted = raw.max(1) >= threshold
        assignments = np.where(accepted, raw.argmax(1), 6)
        area = np.bincount(assignments, weights=weighted_area, minlength=7)
        known_nonempty = float(area[1:6].sum())
        thresholds[str(threshold)] = dict(
            threshold_basis="engineering raw softmax maximum; uncalibrated, not an error probability",
            full_image_area_ratio={name: float(area[i]/estimated_image_area)
                                   for i, name in enumerate((*CLASS_NAMES, "engineering_unknown"))},
            conditional_on_accepted_model_nonempty_area={name: float(area[i]/known_nonempty) if known_nonempty else None
                                                        for i, name in enumerate(CLASS_NAMES) if i},
            accepted_nonempty_area_ht_um2=known_nonempty)
    return dict(schema_version="automated_renal_texture_audit_v1", review_id=metadata["review_id"],
        patient=metadata["patient"], file_id=metadata["file_id"], file_name=metadata["file_name"], scale=scale,
        status="exploratory_unvalidated_automated_texture_composition", human_review_used=False,
        automatically_eligible_for_primary_h2=False, n_frames=len(plan), n_cells=len(cells),
        known_full_image_area_um2=float(known_image_area), estimated_full_image_area_ht_um2=estimated_image_area,
        methods=methods, engineering_unknown_sensitivity=thresholds,
        weighted_mean_diagnostics={key: float(np.average(cells[key], weights=weighted_area)) for key in
            ("entropy", "tta_predictive_entropy", "tta_expected_entropy", "tta_js_disagreement", "tta_vote_disagreement", "context_outside_image_fraction")},
        measurement_basis="classifying full 256x256 contexts and assigning each class distribution to its clipped inner-frame cell",
        design="stratified SRS frame inclusion probabilities; all cells within every selected frame; no foreground filtering",
        full_image_ratio_denominator="ratio of class HT area total to total HT image area; ratio estimator is not exactly unbiased",
        known_area_diagnostic="class HT area divided by known full image area can exceed one under sampling variation and is not clipped",
        uncertainty_limit="Sampling SE treats the fixed classifier as truth and does not include classification error; softmax/TTA are uncalibrated",
        biological_limit="CTM normal is not benign proximal tubule; cancer texture area is not nuclei/cell/DNA purity; TCGA overlap prevents independent validation")


def infer_slide(slide, plan, metadata, model, scale, *, batch_size=64):
    """Infer complete frames in bounded chunks; callers own source verification."""
    if isinstance(batch_size, bool) or not isinstance(batch_size, int) or not 1 <= batch_size <= 64:
        raise ValueError("batch_size must be an integer from 1 to 64")
    records, pending, images = [], [], []
    for frame in plan.to_dict("records"):
        for cell in tessellate_frame(frame, metadata, scale):
            image = read_context(slide, cell)
            cell["input_rgb_sha256"] = hashlib.sha256(image.tobytes()).hexdigest()
            pending.append(cell)
            images.append(image)
            if len(pending) == batch_size:
                records.extend(prediction_records(pending, model.predict_tiles(np.stack(images), batch_size=batch_size, tta=True)))
                pending, images = [], []
    if pending:
        records.extend(prediction_records(pending, model.predict_tiles(np.stack(images), batch_size=batch_size, tta=True)))
    cells = pd.DataFrame(records)
    return cells, summarize_cells(cells, plan, metadata, scale)


@dataclass
class SlideInputs:
    metadata: dict
    plan: pd.DataFrame
    alias: Path
    expected_md5: str
    expected_bytes: int
    source_hashes: dict


def prepare_inputs(packet, pixels, manifest, geometry, review_ids=None):
    """Verify frozen design/owner metadata; this does not run a model/read pixels."""
    packet, pixels = Path(packet), Path(pixels)
    receipt_path, key_path = packet/"packet_receipt.json", packet/"owner_only/owner_key.csv"
    receipt = _json(receipt_path)
    sources = {str(receipt_path.resolve()): sha256(receipt_path), str(Path(manifest).resolve()): sha256(manifest),
               str(Path(geometry).resolve()): sha256(geometry)}
    def verified(path):
        relative = str(path.relative_to(packet))
        digest = sha256(path)
        if receipt["output_sha256"].get(relative) != digest:
            raise ValueError(f"Input no longer matches frozen packet: {relative}")
        sources[str(path.resolve())] = digest
        return digest
    verified(key_path)
    key = pd.read_csv(key_path)
    if key.review_id.duplicated().any() or key.file_id.duplicated().any():
        raise ValueError("Owner key has duplicate slide identities")
    available = key.loc[_bool_values(key.full_slide_available)]
    if review_ids:
        if len(set(review_ids)) != len(review_ids) or not set(review_ids) <= set(available.review_id):
            raise ValueError("Requested review IDs must be unique, available full-slide identities")
        available = available[available.review_id.isin(review_ids)]
    inputs = []
    for row in available.sort_values("review_id").to_dict("records"):
        rid = row["review_id"]
        paths = [packet/"owner_only/metadata"/f"{rid}.json", packet/"reviewer/sampling"/f"{rid}.plan.csv",
                 packet/"reviewer/sampling"/f"{rid}.population.csv"]
        local_hashes = {str(path.resolve()): verified(path) for path in paths}
        metadata = _json(paths[0])
        _identity(metadata, load_expected_slide(metadata, manifest, geometry))
        if any(row[name] != metadata[name] for name in ("review_id", "patient", "file_id", "file_name")):
            raise ValueError("Owner key and exact slide sidecar disagree")
        if Path(row["source_path"]).name != row["file_name"]:
            raise ValueError("Original source full filename differs from the exact slide owner record")
        plan = validate_sampling_plan(pd.read_csv(paths[1]), pd.read_csv(paths[2]), metadata)
        alias = pixels/"slides"/f"{rid}.svs"
        if not alias.is_file() or alias.stat().st_size != int(row["expected_bytes"]):
            raise ValueError("Missing or incorrect-size full-slide alias; field screenshots cannot substitute")
        inputs.append(SlideInputs(metadata, plan, alias, row["expected_md5"], int(row["expected_bytes"]), local_hashes))
    if not inputs:
        raise ValueError("No verified full slides selected")
    return inputs, sources


def _verify_slide_file(inputs):
    before = inputs.alias.stat()
    md5, sha = hashlib.md5(), hashlib.sha256()
    with inputs.alias.open("rb") as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b""):
            md5.update(block)
            sha.update(block)
    after = inputs.alias.stat()
    if (before.st_size != inputs.expected_bytes or md5.hexdigest() != inputs.expected_md5
            or (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns)):
        raise ValueError("Full-slide GDC size/checksum mismatch or source changed while hashing")
    return dict(path=str(inputs.alias.resolve()), bytes=after.st_size, md5=md5.hexdigest(), sha256=sha.hexdigest(),
                st_mtime_ns=after.st_mtime_ns)


def _flatten_summary(summary):
    row = {key: summary[key] for key in ("review_id", "patient", "file_id", "scale", "n_frames", "n_cells",
        "known_full_image_area_um2", "estimated_full_image_area_ht_um2")}
    for method, values in summary["methods"].items():
        row[f"{method}_nonempty_fraction"] = values["model_nonempty_fraction_of_estimated_full_image"]
        for name, metrics in values["classes"].items():
            for metric in ("area_ht_um2", "full_image_area_ratio", "conditional_on_model_nonempty_area", "full_image_area_ratio_sampling_se"):
                row[f"{method}_{name}_{metric}"] = metrics[metric]
    row.update(summary["weighted_mean_diagnostics"])
    return row


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet", type=Path, default=DEFAULT_PACKET)
    parser.add_argument("--pixels", type=Path, default=DEFAULT_PIXELS)
    parser.add_argument("--manifest", type=Path, default=C.MANIFEST_CSV)
    parser.add_argument("--geometry", type=Path, default=RUN/"native_qc_completed.csv")
    parser.add_argument("--checkpoint", type=Path)
    parser.add_argument("--output", type=Path, required=True, help="A new immutable run directory")
    parser.add_argument("--review-id", action="append", help="Optional available-slide subset; repeat for multiple slides")
    parser.add_argument("--device", default="auto", choices=["auto", "cpu", "mps", "cuda"])
    parser.add_argument("--batch-size", type=int, default=64)
    args = parser.parse_args(argv)
    if not 1 <= args.batch_size <= 64:
        raise ValueError("batch-size must be from 1 to 64")
    if args.output.exists():
        raise FileExistsError("Refusing to replace an existing automated audit run")
    from . import renal_texture_model as M
    import openslide
    if tuple(M.CLASS_NAMES) != CLASS_NAMES or tuple(M.TTA_VIEWS) != TTA_VIEWS:
        raise ValueError("Model class order or augmentation views differ from the audit contract")
    inputs, source_hashes = prepare_inputs(args.packet, args.pixels, args.manifest, args.geometry, args.review_id)
    code_paths = [Path(__file__), Path(M.__file__), Path(__file__).with_name("slide_annotations.py")]
    code_hashes = {str(path.resolve()): sha256(path) for path in code_paths}
    model = M.load_texture_model(args.checkpoint, device=args.device)
    weight_path = Path(model.provenance["checkpoint_path"])
    weight_hash = sha256(weight_path)
    if weight_hash != model.provenance["checkpoint_sha256"]:
        raise ValueError("Loaded model checkpoint provenance changed")
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output/"cells").mkdir()
    (args.output/"summaries").mkdir()
    summaries, slide_sources = [], []
    for item in inputs:
        md = item.metadata
        slide_source = _verify_slide_file(item)
        slide_sources.append({"review_id": md["review_id"], "file_id": md["file_id"], **slide_source})
        with openslide.OpenSlide(str(item.alias)) as slide:
            if (slide.dimensions != (md["native_width"], md["native_height"])
                    or any(not math.isclose(float(slide.properties[f"openslide.mpp-{axis}"]), md[f"mpp_{axis}"], rel_tol=0, abs_tol=1e-6)
                           for axis in ("x", "y"))):
                raise ValueError("Current original WSI native geometry/MPP differs from owner metadata")
            for scale in SCALES:
                cells, summary = infer_slide(slide, item.plan, md, model, scale, batch_size=args.batch_size)
                for field in ("patient", "file_id", "file_name"):
                    cells[field] = md[field]
                path = args.output/"cells"/f"{md['review_id']}.{scale}.csv"
                with path.open("x", encoding="utf-8", newline="") as stream:
                    cells.to_csv(stream, index=False)
                _write_json(args.output/"summaries"/f"{md['review_id']}.{scale}.json", summary)
                summaries.append(summary)
                print(f"{md['review_id']} {scale}: {len(item.plan)} complete frames / {len(cells)} cells", flush=True)
        if (item.alias.stat().st_size, item.alias.stat().st_mtime_ns) != (slide_source["bytes"], slide_source["st_mtime_ns"]):
            raise ValueError("Full-slide source changed during inference")
    with (args.output/"slide_summary.csv").open("x", encoding="utf-8", newline="") as stream:
        pd.DataFrame([_flatten_summary(summary) for summary in summaries]).to_csv(stream, index=False)
    comparisons = []
    for rid in sorted({s["review_id"] for s in summaries}):
        pair = {s["scale"]: s for s in summaries if s["review_id"] == rid}
        for method in pair[PRIMARY_SCALE]["methods"]:
            for name in CLASS_NAMES:
                primary = pair[PRIMARY_SCALE]["methods"][method]["classes"][name]["full_image_area_ratio"]
                native = pair[NATIVE_SCALE]["methods"][method]["classes"][name]["full_image_area_ratio"]
                comparisons.append(dict(review_id=rid, method=method, model_class=name, primary_0p25_fraction=primary,
                    native_fraction=native, primary_minus_native=primary-native,
                    interpretation="engineering physical-scale sensitivity; not an accuracy comparison"))
    with (args.output/"scale_comparison.csv").open("x", encoding="utf-8", newline="") as stream:
        pd.DataFrame(comparisons).to_csv(stream, index=False)
    checked = {**source_hashes, **code_hashes, str(weight_path.resolve()): weight_hash}
    if any(sha256(path) != digest for path, digest in checked.items()):
        raise ValueError("Design, identity, code or checkpoint source changed during inference; run incomplete")
    _write_json(args.output/"run_receipt.json", dict(schema_version="automated_renal_texture_audit_v1",
        status="completed_exploratory_automated_fixed_model_texture_audit_not_validation", human_review_used=False,
        n_slides=len(inputs), n_frames=sum(len(item.plan) for item in inputs), n_scales=len(SCALES),
        source_sha256=source_hashes, code_sha256=code_hashes, full_slide_sources=slide_sources,
        model_provenance=model.provenance, batch_size=args.batch_size,
        image_read="OpenSlide original level0 RGBA composited onto white; exact continuous native extent resampled with Pillow BICUBIC",
        scale_handling="primary 0.25um/px engineering harmonization; separate native 256px grid sensitivity; no claim of published CTM training MPP",
        assigned_area="clipped inner-frame cells, never model-context or halo area",
        automatically_eligible_for_primary_h2=False,
        dependency_versions=dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
                                 pillow=PIL.__version__, openslide=openslide.__version__, openslide_library=openslide.__library_version__),
        output_sha256={str(path.relative_to(args.output)): sha256(path) for path in sorted(args.output.rglob("*")) if path.is_file()}))
    return summaries


if __name__ == "__main__":
    main()
