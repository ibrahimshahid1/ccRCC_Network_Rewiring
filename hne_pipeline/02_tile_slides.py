"""Stage 02 (optional QC): tissue mask and tile sampling without the GPU.

Stage 03 does its own tiling, so this only exists to inspect thumbnails quickly:
  TILES_DIR/<patient>_qc.png   thumbnail beside the same thumbnail with sampled tiles in red

    python hne_pipeline/02_tile_slides.py --limit 8
"""
from __future__ import annotations
import argparse
import sys
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import config as C  # noqa: E402
import wsi_tiling as T  # noqa: E402


def main():
    import openslide
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    manifest = pd.read_csv(C.MANIFEST_CSV)
    if args.limit:
        manifest = manifest.head(args.limit)
    for row in manifest.itertuples():
        path = C.SLIDES_DIR / row.file_id / row.file_name
        if not path.exists():
            print(f"[skip] not downloaded: {row.file_name}")
            continue
        slide = openslide.OpenSlide(str(path))
        coords, info, thumb = T.sample_tiles(slide, row.file_name)
        T.save_qc(thumb, coords, info["tile_l0"], C.TILES_DIR / f"{row.patient}_qc.png")
        flag = "  LOW" if len(coords) < C.MIN_TILES_QC else ""
        print(f"[tile] {row.patient}: {len(coords)} tiles of {info['n_tissue']} tissue, "
              f"mpp {info['mpp']:.3f} ({info['mpp_source']}), tile_l0 {info['tile_l0']}{flag}")
        slide.close()


if __name__ == "__main__":
    main()
