# Running the H&E pipeline on Google Cloud

**Why cloud, and why GCP specifically:** the ~30,000 TCGA slide images (SVS) are already in an
open-access **Google Cloud Storage** bucket — `gs://gdc-tcga-phs000178-open/` (also mirrored,
DICOM-ized, in the NCI Imaging Data Commons on GCP). So on GCP you never pull a terabyte over
the internet: you spin a GPU VM **in the same US region as the bucket**, stream each slide
in-cloud, embed it, and keep only the embeddings. Embeddings are ~1000 floats/tile — a few GB
total vs ~1 TB of slides — so egress and local storage are trivial.

## The cost-smart architecture
```
[local]      01_gdc_manifest.py            # metadata only -> slide list joined to labels
[GPU VM]     cloud/embed_streaming.py      # per slide: stream from GCS -> tile -> embed -> h5 -> DELETE svs
[GPU VM]     (copy data/embeddings/*.h5 to your own GCS bucket, ~few GB)
[anywhere]   train_mil.py + evaluate.py    # tiny head + stats; CPU is fine
```
Only stage `embed_streaming` needs the GPU. Everything else is light.

## One-time GCP setup
1. **GPU quota** (new projects have 0): Console → IAM & Admin → Quotas → filter "GPUs (all regions)"
   → request ≥ 1. Approval is usually fast.
2. **Create a GPU VM** (NVIDIA L4 is the sweet spot; use a Deep-Learning image with CUDA+PyTorch):
```
gcloud compute instances create hne-embed \
  --zone=us-central1-a \
  --machine-type=g2-standard-8 \
  --accelerator=type=nvidia-l4,count=1 \
  --maintenance-policy=TERMINATE \
  --provisioning-model=SPOT \
  --image-family=common-cu123-debian-11 \
  --image-project=deeplearning-platform-release \
  --boot-disk-size=250GB \
  --scopes=storage-rw
```
   `--provisioning-model=SPOT` ~cuts cost ~3–4x; the per-slide skip logic makes the job
   resumable if a Spot VM is preempted. (Pick a *current* `common-cuXXX` image family.)
3. **On the VM:**
```
sudo apt-get update && sudo apt-get install -y openslide-tools
pip install -r hne_pipeline/requirements.txt
huggingface-cli login          # UNI/CONCH are gated — accept the model terms first
```

## Run
```
python hne_pipeline/01_gdc_manifest.py            # writes gdc_slide_manifest.csv
python hne_pipeline/cloud/embed_streaming.py      # GPU: per-slide stream+tile+embed (resumable)
gcloud storage cp -r data/embeddings gs://YOUR_BUCKET/hne/   # keep the few-GB embeddings
python hne_pipeline/train_mil.py                  # OOF predictions
python hne_pipeline/evaluate.py                   # H1 / H2 / H3 (+ H2b if ORTHOGONALIZE_TO_GRADE)
```

## Rough cost (fits comfortably in credits)
- Embedding ~500 diagnostic slides on one L4 ≈ tens of GPU-hours ≈ **$15–45 on-demand, less on Spot**.
- Storage: 1 TB of slides is never resident (streamed per slide); embeddings are a few GB → cents.
- Egress: ~zero if results stay in GCS; embeddings are tiny anyway.
- MIL train + eval: minutes, CPU-fine → run locally, no cloud needed.

## Notes
- The public bucket is open-access (TCGA slide images are open, not controlled) — no dbGaP
  approval needed for the *images*. Verify the exact object path via the ISB-CGC docs / the
  `idc-index` package if a `gs://` copy 404s; `embed_streaming.py` falls back to `gdc-client`.
- Keep `train_mil.py` / `evaluate.py` off the expensive GPU VM — download the embeddings and run
  them on your laptop or a cheap CPU instance.
