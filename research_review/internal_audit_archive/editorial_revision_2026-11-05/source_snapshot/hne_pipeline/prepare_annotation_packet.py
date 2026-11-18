"""Prepare opaque review aliases, empty annotation templates, and sampling fields.

Only checksum-receipted local working copies receive pixel review fields. The
external drive is never opened. No model runs and no histological labels are made.
The packet owner directory must not be sent to blinded reviewers.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import openslide

import config as C
from annotation_sampling import plan_fields, field_geojson
from contracts import file_sha256

RUN = C.STUDY / "runs/raw_slides_2026-11-05"


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def md5_file(path):
    digest = hashlib.md5()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b""):
            digest.update(block)
    return digest.hexdigest()


def prepare(output, pixels, *, seed=20261105, export_pixels=True):
    output, pixels = Path(output), Path(pixels)
    if output.exists() or pixels.exists():
        raise FileExistsError("Refusing to replace a possible annotation packet")
    plan_path = RUN / "pilot_pixel_plan.csv"
    native_path = RUN / "native_qc_completed.csv"
    receipts_path = RUN / "gdc_working_copies/working_copy_receipts.json"
    pilot = pd.read_csv(plan_path).sort_values("file_id").reset_index(drop=True)
    if pilot.patient.duplicated().any() or pilot.file_id.duplicated().any():
        raise ValueError("Pilot identity is not unique")
    native = pd.read_csv(native_path).set_index("patient")
    receipts = {r["file_id"]: r for r in json.loads(receipts_path.read_text()) if r.get("verified") is True}
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(pilot))
    ids = {int(i): f"R{j+1:03}" for j,i in enumerate(order)}
    reviewer = output / "reviewer"
    owner = output / "owner_only"
    for directory in (reviewer / "annotations", reviewer / "sampling", owner / "metadata", pixels / "slides", pixels / "fields", pixels / "thumbnails"):
        directory.mkdir(parents=True, exist_ok=True)
    manifest, key, hashes = [], [], []
    for i, r in pilot.iterrows():
        rid = ids[i]
        geometry = native.loc[r.patient]
        if geometry.file_id != r.file_id or geometry.status != "sampled_reads_passed":
            raise ValueError("Native QC identity/status mismatch")
        local = receipts.get(r.file_id)
        available = local is not None and Path(local["local_path"]).is_file()
        record = dict(review_id=rid, whole_slide_available=available,
                      annotation_status="not_reviewed", model_proposals="none", sampling_frames=0)
        metadata = dict(schema_version="slide_area_annotations_v1", review_id=rid,
            patient=r.patient, file_id=r.file_id, file_name=r.file_name,
            coordinate_space="native_level0_pixels", native_width=int(geometry.width),
            native_height=int(geometry.height), mpp_x=float(geometry.mpp_x), mpp_y=float(geometry.mpp_y),
            coverage_scope="selected_regions", status="draft", reviewer_type=None,
            reviewer_id="", reviewer_role="", blinded_to_rna=None, blinded_to_outcomes=None,
            annotation_method="", annotation_assistance="none", evidence_files=[])
        write_json(owner / "metadata" / f"{rid}.json", metadata)
        write_json(reviewer / "annotations" / f"{rid}.geojson",
            dict(type="FeatureCollection", review_id=rid, features=[]))
        if available:
            source = Path(local["local_path"])
            if source.stat().st_size != int(r.expected_bytes) or local["md5"] != r.expected_md5:
                raise ValueError("Working-copy receipt/manifest mismatch")
            if md5_file(source) != r.expected_md5:
                raise ValueError("Local whole-slide checksum changed")
            alias = pixels / "slides" / f"{rid}.svs"
            os.link(source, alias)  # Same local filesystem: no second 7 GB copy.
            with openslide.OpenSlide(str(alias)) as slide:
                if (slide.dimensions != (int(geometry.width), int(geometry.height))
                        or not np.isclose(float(slide.properties["openslide.mpp-x"]), geometry.mpp_x)
                        or not np.isclose(float(slide.properties["openslide.mpp-y"]), geometry.mpp_y)):
                    raise ValueError("Current slide geometry differs from the frozen native geometry")
                thumbnail = slide.get_thumbnail((2048,2048)).convert("RGB")
                thumbnail.save(pixels / "thumbnails" / f"{rid}.png")
                population, sample = plan_fields(int(geometry.width), int(geometry.height),
                    float(geometry.mpp_x), float(geometry.mpp_y), thumbnail, rid, seed=seed)
                # Native-resolution halo allows centroid decisions at inner-frame
                # boundaries. Only the original inner frame contributes counts.
                halo_x, halo_y = round(25/geometry.mpp_x), round(25/geometry.mpp_y)
                sample["image_x"] = (sample.x-halo_x).clip(lower=0)
                sample["image_y"] = (sample.y-halo_y).clip(lower=0)
                sample["image_width"] = (sample.x+sample.width+halo_x).clip(upper=int(geometry.width))-sample.image_x
                sample["image_height"] = (sample.y+sample.height+halo_y).clip(upper=int(geometry.height))-sample.image_y
                sample["inner_frame_offset_x"] = sample.x-sample.image_x
                sample["inner_frame_offset_y"] = sample.y-sample.image_y
                sample["image_file"] = sample.frame_id.map(lambda f: f"fields/{rid}/{f}.png" if export_pixels else "")
                population.to_csv(reviewer / "sampling" / f"{rid}.population.csv", index=False)
                sample.to_csv(reviewer / "sampling" / f"{rid}.plan.csv", index=False)
                sample.to_csv(reviewer / "sampling" / f"{rid}.counts.csv", index=False)
                write_json(reviewer / "sampling" / f"{rid}.frames.geojson", field_geojson(sample))
                point_features = [dict(type="Feature", id=f"{s.frame_id}_point",
                    properties=dict(objectType="annotation", name=f"{s.frame_id}_point",
                                    purpose="uniform_random_area_point_not_a_label"),
                    geometry=dict(type="Point", coordinates=[s.point_x,s.point_y])) for s in sample.itertuples()]
                write_json(reviewer / "sampling" / f"{rid}.points.geojson", dict(type="FeatureCollection", features=point_features))
                if export_pixels:
                    folder = pixels / "fields" / rid
                    folder.mkdir()
                    for s in sample.itertuples():
                        image = slide.read_region((int(s.image_x),int(s.image_y)),0,(int(s.image_width),int(s.image_height))).convert("RGB")
                        dest = folder / f"{s.frame_id}.png"
                        image.save(dest)
                        hashes.append(dict(path=str(dest.relative_to(pixels)), sha256=file_sha256(dest), bytes=dest.stat().st_size))
            record.update(slide_alias=f"slides/{rid}.svs", thumbnail=f"thumbnails/{rid}.png",
                          sampling_frames=len(sample), sampling_plan=f"sampling/{rid}.plan.csv")
            print(f"{rid}: {len(sample)} probability-sampled frames; no labels", flush=True)
        else:
            record.update(slide_alias="", thumbnail="", sampling_plan="")
        manifest.append(record)
        key.append(dict(review_id=rid, patient=r.patient, file_id=r.file_id, file_name=r.file_name,
            original_pilot=bool(r.pilot_review), full_slide_available=available,
            source_path=local["local_path"] if available else r.raw_path,
            expected_md5=r.expected_md5, expected_bytes=int(r.expected_bytes)))
    pd.DataFrame(manifest).sort_values("review_id").to_csv(reviewer / "slide_manifest.csv", index=False)
    pd.DataFrame(key).sort_values("review_id").to_csv(owner / "owner_key.csv", index=False)
    output_hashes = {str(p.relative_to(output)):file_sha256(p)
                     for p in sorted(output.rglob("*")) if p.is_file()}
    receipt = dict(created_utc=dt.datetime.now(dt.timezone.utc).isoformat(), seed=seed,
        status="unannotated engineering packet; not purity validation", pilot_slides=len(pilot),
        local_verified_slides=sum(m["whole_slide_available"] for m in manifest),
        sampled_fields=sum(m["sampling_frames"] for m in manifest), tumor_labels_created=0,
        raw_slide_checksum_rechecked=True, raw_slide_alias_type="hardlink; embedded slide metadata can reveal TCGA identity",
        blinding="Reviewer materials contain no RNA/outcomes/predictions/provider notes. This is not identity anonymization.",
        pixel_root=str(pixels.resolve()),
        output_sha256=output_hashes,
        inputs={str(p.relative_to(C.REPO)): file_sha256(p) for p in (plan_path,native_path,receipts_path)},
        source_sha256={Path(p).name:file_sha256(p) for p in (__file__,Path(__file__).with_name("annotation_sampling.py"))},
        files=hashes)
    write_json(output / "packet_receipt.json", receipt)
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--pixels", type=Path, required=True)
    parser.add_argument("--no-field-pixels", action="store_true")
    args = parser.parse_args()
    receipt = prepare(args.output,args.pixels,export_pixels=not args.no_field_pixels)
    print(json.dumps({k:v for k,v in receipt.items() if k not in ("files",)},indent=2))
