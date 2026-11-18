"""Stage 03: frozen Phikon-v2 embeddings for each slide. One bag per patient, no labels used.

Writes, for each slide:
  EMB_DIR/<patient>.h5          'emb' [n_tiles, D], 'coords' [n_tiles, 2] (level-0 x, y)
  EMB_DIR/embedding_log.tsv     per-slide tile counts, magnification, timing and QC flag
  TILES_DIR/<patient>_qc.png    thumbnail and sampled tiles

Safe to stop and rerun: finished patients are skipped and bags are written atomically.
With --follow it keeps picking up slides as the downloader finishes them.

    python hne_pipeline/03_extract_embeddings.py --limit 8       # smoke test
    python hne_pipeline/03_extract_embeddings.py --follow        # full run
"""
from __future__ import annotations
import argparse
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import config as C  # noqa: E402
import wsi_tiling as T  # noqa: E402
from contracts import file_sha256, fsync_file, validate_bag
from ledger import Ledger


def load_encoder(device):
    """Frozen encoder in fp16 on a GPU, fp32 on CPU."""
    import torch
    from transformers import AutoModel
    from transformers.utils.hub import cached_file
    if C.ENCODER != "phikon2" and not os.environ.get("CCRCC_ENCODER_REVISION"):
        raise ValueError("Set the appropriate pinned revision for this alternative encoder")
    dtype = torch.float32 if device == "cpu" else torch.float16
    model = AutoModel.from_pretrained(C.ENCODER_MODEL[C.ENCODER], revision=C.ENCODER_REVISION,
                                      use_safetensors=True).eval().to(device, dtype=dtype)
    for parameter in model.parameters():
        parameter.requires_grad_(False)
    mean = torch.tensor(C.IMAGE_MEAN, device=device, dtype=dtype).view(1, 3, 1, 1)
    std = torch.tensor(C.IMAGE_STD, device=device, dtype=dtype).view(1, 3, 1, 1)
    weights = cached_file(C.ENCODER_MODEL[C.ENCODER], "model.safetensors", revision=C.ENCODER_REVISION)
    metadata = dict(encoder_revision=C.ENCODER_REVISION, weights_sha256=file_sha256(weights),
                    environment_json=json.dumps(dict(torch=torch.__version__, numpy=np.__version__,
                        device=device, dtype=str(dtype), cuda=torch.version.cuda,
                        gpu=torch.cuda.get_device_name() if str(device).startswith("cuda") else None)))
    return model, mean, std, dtype, metadata


def read_tile(slide, xy, tile_l0):
    from PIL import Image
    tile = slide.read_region((int(xy[0]), int(xy[1])), 0, (tile_l0, tile_l0)).convert("RGB")
    if tile_l0 != C.TILE_PX:
        tile = tile.resize((C.TILE_PX, C.TILE_PX), Image.BICUBIC)
    return np.asarray(tile, dtype=np.uint8)


def embed_batch(batch, encoder, device):
    import torch
    model, mean, std, dtype = encoder[:4]
    x = torch.from_numpy(np.stack(batch)).permute(0, 3, 1, 2).to(device, dtype=dtype) / 255
    with torch.inference_mode():
        cls_token = model(pixel_values=(x - mean) / std).last_hidden_state[:, 0]
    if cls_token.shape != (len(batch), C.EMBED_DIM[C.ENCODER]) or not torch.isfinite(cls_token).all():
        raise ValueError("Encoder returned invalid shape or non-finite features")
    if next(model.parameters()).device != x.device or cls_token.device != x.device:
        raise ValueError("Encoder input, weights and output are not on the same device")
    return cls_token.float().cpu().numpy()


def embed_slide(path, name, encoder, device, batch_size, readers):
    """Returns (embeddings, coords, info, thumbnail)."""
    import openslide
    slide = openslide.OpenSlide(str(path))
    try:
        coords, info, thumb = T.sample_tiles(slide, name)
        embeddings, batch, accepted = [], [], []
        rejected = dict(low_tissue=0, ink=0, blur=0)
        flags = dict(low_tissue=0, blue_green_color=0, low_focus_metric=0)
        with ThreadPoolExecutor(readers) as pool:
            for xy, tile in zip(coords, pool.map(lambda xy: read_tile(slide, xy, info["tile_l0"]), coords)):
                reason, metrics = T.tile_qc(tile)
                flags["low_tissue"] += int(metrics["tissue_fraction"] < C.MIN_TISSUE_FRACTION)
                flags["blue_green_color"] += int(metrics["ink_fraction"] > C.MAX_INK_FRACTION)
                flags["low_focus_metric"] += int(metrics["focus_variance"] < C.MIN_FOCUS_VARIANCE)
                if C.APPLY_HEURISTIC_QC and reason != "accepted":
                    rejected[reason] += 1
                    continue
                accepted.append(xy)
                batch.append(tile)
                if len(batch) == batch_size:
                    embeddings.append(embed_batch(batch, encoder, device))
                    batch = []
        if batch:
            embeddings.append(embed_batch(batch, encoder, device))
    finally:
        slide.close()
    dim = C.EMBED_DIM[C.ENCODER]
    coords = np.asarray(accepted, dtype=np.int64).reshape(-1, 2)
    info["qc_counts_json"] = json.dumps(dict(candidates=len(coords) + sum(rejected.values()),
        accepted=len(coords), rejected=rejected, diagnostic_flags=flags,
        heuristic_filter_applied=C.APPLY_HEURISTIC_QC))
    info["qc_version"] = C.QC_VERSION
    return (np.concatenate(embeddings) if embeddings else np.empty((0, dim), np.float32),
            coords, info, thumb)


def write_bag(patient, row, embeddings, coords, info):
    import h5py
    C.EMB_DIR.mkdir(parents=True, exist_ok=True)
    final = C.EMB_DIR / f"{patient}.h5"
    if final.exists() or C.EMB_DIR.is_symlink():
        raise FileExistsError("Use a new embedding directory; imported bags and existing outputs are immutable")
    temporary = C.EMB_DIR / f"{patient}.{os.getpid()}.h5.tmp"
    try:
        with h5py.File(temporary, "x") as bag:
            bag.create_dataset("emb", data=embeddings.astype(np.float32))
            bag.create_dataset("coords", data=coords)
            bag.create_dataset("slide_ids", data=np.asarray([row.file_id], dtype=h5py.string_dtype()))
            bag.create_dataset("slide_offsets", data=np.asarray([0, len(embeddings)], np.int64))
            bag.attrs.update(encoder=C.ENCODER_MODEL[C.ENCODER], file_id=row.file_id,
                             file_name=row.file_name, **info)
        validate_bag(temporary, row, C.EMBED_DIM[C.ENCODER])
        fsync_file(temporary)
        os.replace(temporary, final)
    finally:
        temporary.unlink(missing_ok=True)


def append_log(line):
    C.EMB_DIR.mkdir(parents=True, exist_ok=True)
    path = C.EMB_DIR / "embedding_log.tsv"
    is_new = not path.exists()
    with open(path, "a", encoding="utf-8") as log:
        if is_new:
            log.write("seq\tpatient\tstatus\tn_tiles\tn_tissue\tmpp\tmpp_source\ttile_l0\t"
                      "emb_std\tseconds\n")
        log.write(line + "\n")


def process(row, encoder, device, args):
    """Embed one slide. Returns True if a bag was written."""
    path = C.SLIDES_DIR / row.file_id / row.file_name
    started = time.time()
    from download_gdc_slides import load_manifest, hash_existing
    expected = {r[0]: r for r in load_manifest(C.FROZEN_MANIFEST)}[row.file_id]
    if path.stat().st_size != expected[3] or hash_existing(path).hexdigest() != expected[2]:
        raise ValueError("Input slide size/MD5 does not match the frozen GDC manifest")
    ledger = getattr(args, "ledger", None)
    if ledger:
        ledger.set(row.file_id, "download_verified")
    embeddings, coords, info, thumb = embed_slide(
        path, row.file_name, encoder, device, args.batch, args.readers)
    if not np.isfinite(embeddings).all():
        raise ValueError("non-finite embeddings")
    if len(embeddings) < C.MIN_TILES_QC:
        raise ValueError(f"Only {len(embeddings)} tiles accepted; minimum is {C.MIN_TILES_QC}")
    info.update(encoder[4], manifest_sha256=file_sha256(C.MANIFEST_CSV), input_md5=expected[2],
                source_bytes=expected[3])
    if ledger:
        ledger.set(row.file_id, "embedded")
    T.save_qc(thumb, coords, info["tile_l0"], C.TILES_DIR / f"{row.patient}_qc.png")
    write_bag(row.patient, row, embeddings, coords, info)
    if ledger:
        ledger.set(row.file_id, "bag_committed", bag_sha256=file_sha256(C.EMB_DIR / f"{row.patient}.h5"))
    seconds = time.time() - started
    spread = float(embeddings.std(axis=0).mean())
    status = "LOW_TILES" if len(embeddings) < C.MIN_TILES_QC else "ok"
    append_log(f"{row.seq}\t{row.patient}\t{status}\t{len(embeddings)}\t{info['n_tissue']}\t"
               f"{info['mpp']:.4f}\t{info['mpp_source']}\t{info['tile_l0']}\t{spread:.4f}\t"
               f"{seconds:.1f}")
    print(f"[emb] {row.seq} {row.patient}: {len(embeddings)} tiles, {seconds:.0f} s, {status}",
          flush=True)
    return True


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, help="only the first N slides in manifest order")
    parser.add_argument("--follow", action="store_true",
                        help="keep waiting for slides that are still downloading")
    parser.add_argument("--batch", type=int, default=64)
    parser.add_argument("--readers", type=int, default=4, help="tile-reading threads")
    parser.add_argument("--require-cuda", action="store_true")
    parser.add_argument("--ledger", type=Path)
    args = parser.parse_args()

    manifest = pd.read_csv(C.MANIFEST_CSV)
    if manifest.patient.duplicated().any():
        raise ValueError("This run requires one frozen selected slide per patient")
    if args.limit:
        manifest = manifest.head(args.limit)
    device = C.best_device()
    if args.require_cuda and not str(device).startswith("cuda"):
        raise ValueError("CUDA required for this run, but unavailable")
    args.ledger = Ledger(args.ledger or C.DATA / "ledgers" / (file_sha256(C.MANIFEST_CSV)[:16] + ".sqlite"),
                         file_sha256(C.MANIFEST_CSV))
    args.ledger.register(manifest)
    pending = []
    for row in manifest.itertuples():
        path = C.EMB_DIR / f"{row.patient}.h5"
        if path.exists():
            validate_bag(path, row, C.EMBED_DIM[C.ENCODER])
            args.ledger.set(row.file_id, "bag_committed", detail="validated existing bag; original provenance retained",
                            bag_sha256=file_sha256(path))
        else:
            pending.append(row.patient)
    if not pending:
        print("[done] all expected bags validated; no encoder inference needed")
        return 0
    if C.EMB_DIR.is_symlink() or C.TILES_DIR.is_symlink():
        raise ValueError("New extraction needs new output directories, not an imported snapshot")
    print(f"[start] device {device}, encoder {C.ENCODER_MODEL[C.ENCODER]}, "
          f"slides in {C.SLIDES_DIR}, bags in {C.EMB_DIR}", flush=True)
    encoder = load_encoder(device)

    failed = set()
    started = time.time()
    written = 0
    while True:
        waiting = 0
        worked = False
        for row in manifest.itertuples():
            if row.patient in failed:
                continue
            bag_path = C.EMB_DIR / f"{row.patient}.h5"
            if bag_path.exists():
                validate_bag(bag_path, row, C.EMBED_DIM[C.ENCODER])
                args.ledger.set(row.file_id, "bag_committed", detail="validated existing bag; original provenance retained",
                                bag_sha256=file_sha256(bag_path))
                continue
            if not (C.SLIDES_DIR / row.file_id / row.file_name).exists():
                waiting += 1
                continue
            try:
                process(row, encoder, device, args)
                written += 1
                worked = True
            except Exception as exc:  # one damaged slide must not stop the run
                failed.add(row.patient)
                args.ledger.set(row.file_id, "failed", str(exc))
                append_log(f"{row.seq}\t{row.patient}\tFAILED: {exc}\t\t\t\t\t\t\t")
                print(f"[fail] {row.patient}: {exc}", flush=True)
            if written and written % 10 == 0:
                rate = written / (time.time() - started) * 3600
                print(f"[rate] {written} slides this run, {rate:.0f} slides per hour", flush=True)
        if not args.follow or (waiting == 0 and not worked):
            break
        if not worked:
            time.sleep(60)
    done = sum((C.EMB_DIR / f"{p}.h5").exists() for p in manifest["patient"])
    print(f"[done] {done} of {len(manifest)} bags exist; {len(failed)} failed: "
          f"{sorted(failed) or 'none'}", flush=True)
    return 0 if done == len(manifest) and not failed else 1


if __name__ == "__main__":
    raise SystemExit(main())
