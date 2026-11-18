"""Shared slide helpers: magnification, tissue mask, tile sampling and QC thumbnails."""
from __future__ import annotations
import zlib
import numpy as np
from PIL import Image

import config as C


def slide_mpp(slide):
    """Microns per pixel at level 0, falling back to the objective power. Returns (mpp, source)."""
    for key in ("openslide.mpp-x", "aperio.MPP"):
        try:
            value = float(slide.properties[key])
            if value > 0:
                return value, key
        except (KeyError, ValueError):
            pass
    try:
        return 10.0 / float(slide.properties["openslide.objective-power"]), "objective-power"
    except (KeyError, ValueError, ZeroDivisionError):
        raise ValueError("Slide has no measured MPP or objective power; do not silently assume magnification")


def tile_qc(tile):
    """Deterministic heuristics; these thresholds still require pathology review."""
    rgb = np.asarray(tile).astype(np.int16)
    saturation = rgb.max(2) - rgb.min(2)
    tissue = (saturation > 15) & (rgb.mean(2) < 235) & (rgb.max(2) > 60)
    ink = ((rgb[:, :, 2] > rgb[:, :, 0] + 30) & (rgb[:, :, 2] > rgb[:, :, 1] + 10)) | (
        (rgb[:, :, 1] > rgb[:, :, 0] + 20) & (rgb[:, :, 1] > rgb[:, :, 2] + 10))
    gray = rgb.mean(2)
    laplacian = (-4*gray[1:-1,1:-1] + gray[2:,1:-1] + gray[:-2,1:-1]
                 + gray[1:-1,2:] + gray[1:-1,:-2])
    metrics = dict(tissue_fraction=float(tissue.mean()), ink_fraction=float(ink.mean()),
                   focus_variance=float(laplacian.var()))
    reason = ("low_tissue" if metrics["tissue_fraction"] < C.MIN_TISSUE_FRACTION else
              "ink" if metrics["ink_fraction"] > C.MAX_INK_FRACTION else
              "blur" if metrics["focus_variance"] < C.MIN_FOCUS_VARIANCE else "accepted")
    return reason, metrics


def tissue_grid(slide, tile_l0):
    """One thumbnail pixel per tile. Returns (thumbnail, tissue mask)."""
    width, height = slide.dimensions
    cols, rows = width // tile_l0, height // tile_l0
    thumb = slide.get_thumbnail((cols, rows)).convert("RGB").resize((cols, rows), Image.BILINEAR)
    rgb = np.asarray(thumb, dtype=np.int16)
    saturation = np.asarray(thumb.convert("HSV"))[:, :, 1]
    stained = saturation > max(15, saturation.mean() * 0.5)
    # H&E keeps red above green. Blue and green pen ink and black marks do not.
    not_ink = rgb[:, :, 0] > rgb[:, :, 1] + 5
    not_black = rgb.max(axis=2) > 60
    return thumb, stained & not_ink & not_black


def sample_tiles(slide, slide_name):
    """Pick up to MAX_TILES tissue tiles, sorted by position so reads stay close together."""
    mpp, mpp_source = slide_mpp(slide)
    if not 0.1 <= mpp <= 1.0:
        raise ValueError(f"Implausible measured MPP {mpp}")
    tile_l0 = round(C.TILE_PX * C.TARGET_MPP / mpp)
    thumb, mask = tissue_grid(slide, tile_l0)
    rows, cols = np.where(mask)
    n_tissue = len(rows)
    if n_tissue > C.MAX_TILES:
        rng = np.random.default_rng(zlib.crc32(slide_name.encode()))
        keep = rng.choice(n_tissue, C.MAX_TILES, replace=False)
        rows, cols = rows[keep], cols[keep]
    order = np.lexsort((cols, rows))
    coords = np.stack([cols[order] * tile_l0, rows[order] * tile_l0], axis=1).astype(np.int64)
    info = dict(mpp=mpp, mpp_source=mpp_source, tile_l0=tile_l0, n_tissue=n_tissue)
    return coords, info, thumb


def save_qc(thumb, coords, tile_l0, path):
    """Thumbnail beside the same thumbnail with the sampled tiles marked in red."""
    marked = np.asarray(thumb).copy()
    if len(coords):
        marked[coords[:, 1] // tile_l0, coords[:, 0] // tile_l0] = (255, 0, 0)
    side_by_side = np.concatenate([np.asarray(thumb), marked], axis=1)
    path.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(side_by_side).save(path)
