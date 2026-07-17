"""Cloud embedding driver — per slide: stream from GCS -> tile -> UNI embed -> h5 -> delete.

Keeps disk ~one-slide-sized (never stores the full 1 TB). Resumable: skips patients whose
bag already exists, so Spot-VM preemption is safe. Replaces stages 02+03 for the cloud path.

Run on a GPU VM (see cloud/README_gcp.md):  python hne_pipeline/cloud/embed_streaming.py
"""
from __future__ import annotations
import sys, subprocess, tempfile
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
sys.path.insert(0, str(PKG))
import config as C  # noqa: E402


def load_uni(device):
    import timm, torch  # noqa: F401
    m = timm.create_model("hf-hub:MahmoodLab/UNI", pretrained=True,
                          init_values=1e-5, dynamic_img_size=True).eval().to(device)
    mean, std = (0.485, 0.456, 0.406), (0.229, 0.224, 0.225)
    return m, mean, std


def fetch_slide(file_id, file_name, dst_dir):
    """Try GCS (in-cloud, free/fast); fall back to gdc-client. Returns local path or None."""
    dst = dst_dir / file_name
    uri = f"{C.GCS_TCGA_SVS_BUCKET}/{file_id}/{file_name}"
    if subprocess.run(["gcloud", "storage", "cp", uri, str(dst)]).returncode == 0 and dst.exists():
        return dst
    subprocess.run(["gdc-client", "download", file_id, "-d", str(dst_dir)])
    hit = list(dst_dir.rglob(file_name))
    return hit[0] if hit else None


def tissue_coords(sl, tile_l0):
    from PIL import Image  # noqa: F401
    W, H = sl.dimensions
    thumb = sl.get_thumbnail((max(1, W // tile_l0), max(1, H // tile_l0))).convert("RGB")
    sat = np.asarray(thumb.convert("HSV"))[:, :, 1]
    tissue = sat > max(15, sat.mean() * 0.5)
    ys, xs = np.where(tissue)
    coords = np.stack([xs * tile_l0, ys * tile_l0], 1)
    if len(coords) > C.MAX_TILES:
        coords = coords[np.random.default_rng(0).choice(len(coords), C.MAX_TILES, replace=False)]
    return coords


def embed_slide(svs, model, mean, std, device, batch=256):
    import openslide, torch
    import torchvision.transforms as T
    sl = openslide.OpenSlide(str(svs))
    mpp = float(sl.properties.get("openslide.mpp-x", 0.5))
    ds = max(1, round(C.TARGET_MPP / mpp)); tile_l0 = C.TILE_PX * ds
    tf = T.Compose([T.Resize(224), T.ToTensor(), T.Normalize(mean, std)])
    coords = tissue_coords(sl, tile_l0)
    embs, buf = [], []
    def flush():
        if buf:
            with torch.inference_mode():
                embs.append(model(torch.stack(buf).to(device)).float().cpu().numpy())
            buf.clear()
    for x0, y0 in coords:
        buf.append(tf(sl.read_region((int(x0), int(y0)), 0, (tile_l0, tile_l0)).convert("RGB")))
        if len(buf) >= batch:
            flush()
    flush()
    return np.concatenate(embs, 0).astype(np.float32) if embs else np.empty((0, C.EMBED_DIM["uni"]))


def main():
    import torch, h5py
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    model, mean, std = load_uni(dev)
    man = pd.read_csv(C.MANIFEST_CSV)
    C.EMB_DIR.mkdir(parents=True, exist_ok=True)
    for patient, grp in man.groupby("patient"):
        out_h5 = C.EMB_DIR / f"{patient}.h5"
        if out_h5.exists():
            print(f"[skip] {patient}"); continue
        bags = []
        with tempfile.TemporaryDirectory() as tmp:
            for _, r in grp.iterrows():
                svs = fetch_slide(r["file_id"], r["file_name"], Path(tmp))
                if not svs:
                    print(f"[warn] could not fetch {r['file_name']}"); continue
                e = embed_slide(svs, model, mean, std, dev)
                if len(e):
                    bags.append(e)
                svs.unlink(missing_ok=True)            # free disk immediately
        if bags:
            emb = np.concatenate(bags, 0)
            with h5py.File(out_h5, "w") as h:
                h.create_dataset("emb", data=emb)
            print(f"[emb] {patient}: {emb.shape[0]} tiles x {emb.shape[1]}")


if __name__ == "__main__":
    main()
