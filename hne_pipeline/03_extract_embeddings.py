"""Stage 03 — frozen foundation-model embeddings for each tile; one bag per patient.

Runs on your machine (GPU + HuggingFace access). Reads tiles on the fly from the SVS using
the coords from stage 02, embeds with UNI (or CONCH), and writes:
  EMB_DIR/<patient>.h5   dataset 'emb' [n_tiles_total, D]  (all of a patient's slides concatenated)

Gated models — request access + `huggingface-cli login`:
  UNI   : https://huggingface.co/MahmoodLab/UNI
  CONCH : https://huggingface.co/MahmoodLab/CONCH
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import config as C  # noqa: E402


def load_encoder(device):
    import torch
    if C.ENCODER == "uni":
        import timm
        from huggingface_hub import login  # noqa: F401 (ensure logged in beforehand)
        model = timm.create_model("hf-hub:MahmoodLab/UNI", pretrained=True,
                                   init_values=1e-5, dynamic_img_size=True)
        mean, std = (0.485, 0.456, 0.406), (0.229, 0.224, 0.225)
    elif C.ENCODER == "conch":
        from conch.open_clip_custom import create_model_from_pretrained
        model, _ = create_model_from_pretrained("conch_ViT-B-16", "hf_hub:MahmoodLab/CONCH")
        model = model.visual
        mean, std = (0.48145466, 0.4578275, 0.40821073), (0.26862954, 0.2613026, 0.2757771)
    else:
        raise ValueError(C.ENCODER)
    return model.eval().to(device), mean, std


def embed_patient(patient, files, model, mean, std, device, batch=256):
    import torch, openslide, h5py
    from PIL import Image
    import torchvision.transforms as T
    tf = T.Compose([T.Resize(224), T.ToTensor(), T.Normalize(mean, std)])
    bags = []
    for f in files:
        npz = np.load(C.TILES_DIR / patient / f"{Path(f).stem}.npz")
        coords, ts = npz["coords"], int(npz["tile_size_l0"])
        sl = openslide.OpenSlide(str(next(C.SLIDES_DIR.rglob(f))))
        embs = []
        buf = []
        def flush():
            if not buf:
                return
            x = torch.stack(buf).to(device)
            with torch.inference_mode():
                embs.append(model(x).float().cpu().numpy())
            buf.clear()
        for (x0, y0) in coords:
            tile = sl.read_region((int(x0), int(y0)), 0, (ts, ts)).convert("RGB")
            buf.append(tf(tile))
            if len(buf) >= batch:
                flush()
        flush()
        if embs:
            bags.append(np.concatenate(embs, 0))
    if not bags:
        return
    emb = np.concatenate(bags, 0).astype(np.float32)
    C.EMB_DIR.mkdir(parents=True, exist_ok=True)
    with h5py.File(C.EMB_DIR / f"{patient}.h5", "w") as h:
        h.create_dataset("emb", data=emb)
    print(f"[emb] {patient}: {emb.shape[0]} tiles x {emb.shape[1]}")


def main():
    import torch
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    model, mean, std = load_encoder(dev)
    man = pd.read_csv(C.MANIFEST_CSV)
    for patient, grp in man.groupby("patient"):
        if (C.EMB_DIR / f"{patient}.h5").exists():
            continue
        embed_patient(patient, list(grp["file_name"]), model, mean, std, dev)


if __name__ == "__main__":
    main()
