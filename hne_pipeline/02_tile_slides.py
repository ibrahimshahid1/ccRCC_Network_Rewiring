"""Stage 02 — tile each SVS at ~20x, keep tissue tiles, save level-0 coords + a QC thumbnail.

Runs on your machine (needs system libopenslide). Saves coordinates only (not tile images);
stage 03 reads tiles on the fly from the SVS, so disk stays small.
  TILES_DIR/<patient>/<file_id>.npz  -> coords [N,2] (level-0 x,y), tile_size_l0, mpp
  TILES_DIR/<patient>/<file_id>_qc.png
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import config as C  # noqa: E402


def slide_mpp(sl):
    for k in ("openslide.mpp-x", "aperio.MPP"):
        if k in sl.properties:
            try:
                return float(sl.properties[k])
            except ValueError:
                pass
    return 0.5  # assume 20x if unspecified (log a warning upstream)


def tile_one(svs_path, out_dir):
    import openslide
    from PIL import Image
    sl = openslide.OpenSlide(str(svs_path))
    mpp = slide_mpp(sl)
    ds = max(1, round(C.TARGET_MPP / mpp))                 # downsample from level 0 to target mpp
    tile_l0 = C.TILE_PX * ds                                # tile size in level-0 px
    W, H = sl.dimensions
    # low-res tissue mask (saturation threshold in HSV)
    thumb = sl.get_thumbnail((W // tile_l0 or 1, H // tile_l0 or 1)).convert("RGB")
    hsv = np.asarray(thumb.convert("HSV"))
    sat = hsv[:, :, 1]
    tissue = sat > max(15, np.mean(sat) * 0.5)             # simple, robust
    coords = []
    th, tw = tissue.shape
    for gy in range(th):
        for gx in range(tw):
            if tissue[gy, gx]:
                coords.append((gx * tile_l0, gy * tile_l0))
    coords = np.array(coords, int)
    if len(coords) > C.MAX_TILES:
        coords = coords[np.random.default_rng(0).choice(len(coords), C.MAX_TILES, replace=False)]
    out_dir.mkdir(parents=True, exist_ok=True)
    np.savez(out_dir / f"{svs_path.stem}.npz", coords=coords, tile_size_l0=tile_l0, mpp=mpp,
             tile_px=C.TILE_PX)
    thumb.save(out_dir / f"{svs_path.stem}_qc.png")
    return len(coords)


def main():
    man = pd.read_csv(C.MANIFEST_CSV)
    for _, row in man.iterrows():
        svs = C.SLIDES_DIR / row["file_id"] / row["file_name"]
        if not svs.exists():
            svs = next(C.SLIDES_DIR.rglob(row["file_name"]), None)
        if not svs:
            print(f"[skip] missing {row['file_name']}"); continue
        n = tile_one(svs, C.TILES_DIR / row["patient"])
        print(f"[tile] {row['patient']} {row['file_name']}: {n} tiles")


if __name__ == "__main__":
    main()
