"""S2F step 1: CTM renal texture classes for the 1000 embedded tiles of each available diagnostic slide.
Spec: SPEC_2026-11-05_S2F.md. Slides are read only. One process, 4 threads, one small checkpoint per slide, resumable.
    OMP_NUM_THREADS=4 .venv/bin/python -I ccrcc_analysis/remediation/s2f_slide_texture.py --device mps [--limit N]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "4")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, REPO, XPS, outdir, sha256  # noqa: E402
import h5py  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402

import openslide  # noqa: E402
from PIL import Image  # noqa: E402

import renal_texture_model as M  # noqa: E402

SPEC_SHA256 = "9562ebcdcee51727dce754135d4e702c94895a062ca517473b3acbd7282e8fa0"
OUT = outdir("s2f_slide_texture")
TILES = OUT / "tiles"
PLAN = REPO / "results" / "hne_pt_morphology" / "runs" / "raw_slides_2026-11-05" / "available_slide_plan.csv"
EMB = REPO / "data" / "embeddings"
CHECKPOINT = REPO / "data" / "external" / "renal_texture_models" / "resnet18_tissue_classification.pth"
RECEIPTS = REPO / "results" / "hne_pt_morphology" / "runs" / "raw_slides_2026-11-05" / "gdc_working_copies" / "working_copy_receipts.json"
TILE_UM = 112.0
CONTEXT_MPP = 0.25
CANVAS = int(round(TILE_UM / CONTEXT_MPP))  # 448
OFFSETS = ((0, 0), (CANVAS - 256, 0), (0, CANVAS - 256), (CANVAS - 256, CANVAS - 256))
TILES_PER_BATCH = 16
MIN_FREE = 3 * 1024 ** 3


def md5_of(path, chunk=1 << 22):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def slide_mpp(slide, fallback):
    try:
        return float(slide.properties[openslide.PROPERTY_NAME_MPP_X])
    except (KeyError, ValueError):
        return float(fallback)


def tile_contexts(slide, x, y, tile_l0, mpp):
    """Four corner contexts of 256 pixels at 0.25 microns per pixel covering the central 112 microns of the tile."""
    side = TILE_UM / mpp
    left = x + (tile_l0 - side) / 2
    top = y + (tile_l0 - side) / 2
    x0, y0 = int(np.floor(left)), int(np.floor(top))
    width = int(np.ceil(left + side)) - x0
    height = int(np.ceil(top + side)) - y0
    region = slide.read_region((x0, y0), 0, (width, height))
    rgb = Image.new("RGB", region.size, "white")
    rgb.paste(region, mask=region.getchannel("A"))
    canvas = rgb.transform((CANVAS, CANVAS), Image.Transform.EXTENT, (left - x0, top - y0, left + side - x0, top + side - y0), resample=Image.Resampling.BICUBIC)
    array = np.asarray(canvas, dtype=np.uint8)
    return [array[dy:dy + 256, dx:dx + 256] for dx, dy in OFFSETS]


class SlideTooSlow(RuntimeError):
    pass


def classify(row, model, tta=False, deadline=None):
    with h5py.File(EMB / f"{row.patient}.h5", "r") as handle:
        coords = handle["coords"][:]
        tile_l0 = int(handle.attrs["tile_l0"])
        mpp_attr = float(handle.attrs["mpp"])
        if str(handle.attrs["file_id"]) != row.file_id:
            raise ValueError(f"file_id mismatch for {row.patient}")
    slide = openslide.OpenSlide(row.raw_path)
    mpp = slide_mpp(slide, mpp_attr)
    probabilities = np.empty((len(coords), 6), dtype=np.float32)
    for start in range(0, len(coords), TILES_PER_BATCH):
        if deadline is not None and time.time() > deadline:
            slide.close()
            raise SlideTooSlow("Slide exceeded the per-slide limit")
        part = coords[start:start + TILES_PER_BATCH]
        images = [context for x, y in part for context in tile_contexts(slide, int(x), int(y), tile_l0, mpp)]
        out = model.predict_tiles(np.stack(images), batch_size=64, tta=tta)
        values = out["tta_mean_probabilities"] if tta else out["probabilities"]
        probabilities[start:start + len(part)] = values.reshape(len(part), 4, 6).mean(1)
    slide.close()
    return coords, probabilities, mpp, tile_l0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--device", default="cpu", choices=["cpu", "mps"])
    parser.add_argument("--md5-first", type=int, default=197, help="Whole-file MD5 only for the first N slides in file order (amendment on drive load)")
    parser.add_argument("--local-only", action="store_true", help="Use only the local GDC working copies with receipts (amendment on the lost volume)")
    parser.add_argument("--tta-first", type=int, default=10, help="Test-time flips only for the first N slides in file order")
    parser.add_argument("--order-seed", type=int, default=0, help="Process remaining slides in this fixed random order (amendment on drive load)")
    parser.add_argument("--max-total", type=int, default=0, help="Stop when this many slides have checkpoints")
    parser.add_argument("--max-hours", type=float, default=0.0)
    parser.add_argument("--max-slide-seconds", type=float, default=0.0)
    args = parser.parse_args()
    if sha256(OUT / "SPEC_2026-11-05_S2F.md") != SPEC_SHA256:
        raise SystemExit("Specification changed; write an amendment instead.")
    torch.set_num_threads(4)
    TILES.mkdir(parents=True, exist_ok=True)
    plan = pd.read_csv(PLAN)
    plan = plan[plan.usable_raw.astype(str).str.lower() == "true"].reset_index(drop=True)
    if args.local_only:
        receipts = pd.DataFrame(json.loads(RECEIPTS.read_text())).set_index("file_id")
        plan = plan[plan.file_id.isin(receipts.index)].reset_index(drop=True)
        plan["raw_path"] = plan.file_id.map(receipts.local_path)
        if not plan.raw_path.map(lambda path: Path(path).is_relative_to(REPO)).all():
            raise SystemExit("A local working copy is outside the repository.")
    model = M.load_texture_model(CHECKPOINT, device=args.device)
    log_path = OUT / "slide_log.csv"
    fields = ["patient", "file_id", "md5_expected", "md5_actual", "md5_ok", "mpp", "tile_l0", "tiles", "seconds", "tta_label_agreement", "error"]
    new_log = not log_path.exists()
    with open(log_path, "a", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        if new_log:
            writer.writeheader()
        done = 0
        started_run = time.time()
        rows = list(enumerate(plan.itertuples(index=False)))
        if args.order_seed:
            first, rest = rows[:9], rows[9:]
            order = np.random.default_rng(args.order_seed).permutation(len(rest))
            rows = first + [rest[i] for i in order]
        for position, row in rows:
            target = TILES / f"{row.patient}.npz"
            if target.exists():
                continue
            if args.limit and done >= args.limit:
                break
            if args.max_total and len(list(TILES.glob("*.npz"))) >= args.max_total:
                print("stop: slide count limit", flush=True)
                break
            if args.max_hours and time.time() - started_run > args.max_hours * 3600:
                print("stop: time limit", flush=True)
                break
            if shutil.disk_usage(REPO).free < MIN_FREE:
                raise SystemExit("Less than 3 GB free; stopping.")
            started = time.time()
            record = dict(patient=row.patient, file_id=row.file_id, md5_expected=row.expected_md5, error="")
            try:
                if position < args.md5_first:
                    actual = md5_of(row.raw_path)
                    record.update(md5_actual=actual, md5_ok=actual == row.expected_md5)
                    if actual != row.expected_md5:
                        raise ValueError("MD5 mismatch; slide excluded")
                else:
                    record.update(md5_actual="not_checked", md5_ok="not_checked")
                deadline = started + args.max_slide_seconds if args.max_slide_seconds else None
                coords, probabilities, mpp, tile_l0 = classify(row, model, deadline=deadline)
                agreement = ""
                if position < args.tta_first:  # TTA sensitivity on the first slides in file order, as the spec and amendment state.
                    _, tta_probabilities, _, _ = classify(row, model, tta=True)
                    agreement = float((tta_probabilities.argmax(1) == probabilities.argmax(1)).mean())
                temporary = target.with_suffix(".tmp.npz")
                np.savez_compressed(temporary, coords=coords, probabilities=probabilities)
                temporary.rename(target)
                record.update(mpp=mpp, tile_l0=tile_l0, tiles=len(coords), tta_label_agreement=agreement)
                done += 1
            except SlideTooSlow as error:
                record["error"] = repr(error)[:300]
                record["seconds"] = round(time.time() - started, 1)
                writer.writerow(record)
                handle.flush()
                print("stop: slide too slow", row.patient, flush=True)
                break
            except Exception as error:  # A damaged slide is recorded and the run goes on.
                record["error"] = repr(error)[:300]
            record["seconds"] = round(time.time() - started, 1)
            writer.writerow(record)
            handle.flush()
            print(position, row.patient, record["seconds"], record["error"], flush=True)


if __name__ == "__main__":
    main()
