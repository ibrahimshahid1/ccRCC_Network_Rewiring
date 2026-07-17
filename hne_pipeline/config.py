"""Shared configuration for the ccRCC H&E morphology study pipeline.

Study: predict the frozen RNA PT-differentiation continuum (and myeloid/EMT/FAO) from
TCGA-KIRC diagnostic H&E via frozen pathology-foundation-model embeddings + attention-MIL,
then test (H1) recovery, (H2) prognostic value beyond ISUP grade, (H3) coupling reproduction.
See results/hne_pt_morphology/STUDY_PLAN.md.
"""
from __future__ import annotations
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
STUDY = REPO / "results" / "hne_pt_morphology"
LABELS_CSV = STUDY / "pt_morphology_labels.csv"          # frozen RNA labels (done)
MANIFEST_CSV = STUDY / "gdc_slide_manifest.csv"          # written by 01
GDC_DOWNLOAD_MANIFEST = STUDY / "gdc_download_manifest.txt"
GCS_TCGA_SVS_BUCKET = "gs://gdc-tcga-phs000178-open"     # open-access TCGA slide images (GCP-native)

# Large data — user provides paths on their own machine (NOT in the repo / not in git).
DATA = REPO / "data"
SLIDES_DIR = DATA / "wsi"                                 # *.svs downloaded from GDC
TILES_DIR = DATA / "tiles"                                # per-slide tile coords/thumbnails
EMB_DIR = DATA / "embeddings"                             # per-slide tile-embedding bags (.h5)
RUNS_DIR = STUDY / "model_runs"                           # OOF preds, attention, reports

# ---- Labels (frozen; must match pt_morphology_labels.csv) ----
LABELS = ["pt_identity_no_fbp1", "myeloid_inflammation", "emt",
          "fatty_acid_oxidation", "hif_target", "vegf_ligand_hypoxia"]
PRIMARY_LABEL = "pt_identity_no_fbp1"
CLINICAL = ["age", "sex_male", "grade_high", "stage_high"]   # H2 baseline covariates
SURV = ["os_time", "os_event"]

# ---- Tiling ----
TILE_PX = 256
TARGET_MPP = 0.5           # ~20x objective
MIN_TISSUE_FRAC = 0.35     # fraction of tile that must be tissue
MAX_TILES = 4000           # cap tiles per slide (RAM/compute)

# ---- Foundation encoder ----
ENCODER = "uni"            # "uni" (timm ViT-L, 1024-d) | "conch" (512-d)
EMBED_DIM = {"uni": 1024, "conch": 512}

# ---- Attention-MIL head (small, the only trained part) ----
HIDDEN = 256
ATTN_DIM = 128
DROPOUT = 0.25
LR = 1e-4
WEIGHT_DECAY = 1e-5
EPOCHS = 50
MAX_TILES_TRAIN = 2000     # random subsample of a bag per training step
ORTHOGONALIZE_TO_GRADE = False  # optional advanced objective (H2 residual head)

# ---- Cross-validation (STRICT patient-level; no patient in train & test) ----
N_FOLDS = 5
N_REPEATS = 5
SEED = 0

# ---- Survival / H2 ----
SURV_COVARIATES = ["age", "sex_male", "grade_high", "stage_high"]
BOOTSTRAP = 500
