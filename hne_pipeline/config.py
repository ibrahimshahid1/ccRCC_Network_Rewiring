"""Shared configuration for the ccRCC H&E morphology study pipeline.

Study: predict the frozen RNA PT-differentiation continuum (and myeloid/EMT/FAO) from
TCGA-KIRC diagnostic H&E via frozen pathology-foundation-model embeddings + attention-MIL,
then test (H1) recovery, (H2) prognostic value beyond Fuhrman grade, (H3) coupling reproduction.
See results/hne_pt_morphology/STUDY_PLAN.md.
"""
from __future__ import annotations
import os
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
STUDY = REPO / "results" / "hne_pt_morphology"
LABELS_CSV = STUDY / "pt_morphology_labels.csv"          # frozen RNA labels (done)
MANIFEST_CSV = Path(os.environ.get("CCRCC_MANIFEST_CSV", STUDY / "gdc_slide_manifest.csv"))
COVARIATES_CSV = Path(os.environ.get("CCRCC_COVARIATES_CSV", STUDY / "analysis_covariates.csv"))
AMENDMENT_MD = STUDY / "PREREGISTRATION_AMENDMENT.md"    # student-written, required by evaluate.py
PATHOLOGY_META = REPO / "data" / "pathology" / "gdc_tcga_kirc"
FROZEN_MANIFEST = Path(os.environ.get("CCRCC_GDC_MANIFEST", PATHOLOGY_META / "manifest_tcga_kirc_dx_all_rna_overlap.tsv"))
SMOKE_MANIFEST = PATHOLOGY_META / "manifest_tcga_kirc_dx_smoke8.tsv"

# Large data lives outside git. Point these at the slide drive with environment variables.
DATA = Path(os.environ.get("CCRCC_DATA_DIR", REPO / "data"))
SLIDES_DIR = Path(os.environ.get("CCRCC_SLIDES_DIR", DATA / "wsi"))  # <file_id>/<file_name>.svs
TILES_DIR = Path(os.environ.get("CCRCC_TILES_DIR", DATA / "tiles"))
EMB_DIR = Path(os.environ.get("CCRCC_EMB_DIR", DATA / "embeddings"))
RUNS_DIR = Path(os.environ.get("CCRCC_RUNS_DIR", STUDY / "model_runs"))  # OOF preds, reports

# ---- Labels (frozen; must match pt_morphology_labels.csv) ----
LABELS = ["pt_identity_no_fbp1", "myeloid_inflammation", "emt",
          "fatty_acid_oxidation", "hif_target", "vegf_ligand_hypoxia"]
PRIMARY_LABEL = "pt_identity_no_fbp1"
CLINICAL = ["age", "sex_male", "grade_high", "stage_high"]   # H2 baseline covariates
SURV = ["os_time", "os_event"]

# ---- Tiling ----
TILE_PX = 224              # encoder input size, so tiles are exactly TARGET_MPP after downsampling
TARGET_MPP = 0.5           # ~20x objective
MAX_TILES = 1000           # cap tiles per slide (RAM/compute)
MIN_TILES_QC = 300         # slides below this are flagged in the embedding log

# ---- Foundation encoder used by the imported XPS run ----
ENCODER = "phikon2"        # "phikon2" (ViT-L, 1024-d) | "phikon" (ViT-B, 768-d, fallback)
ENCODER_MODEL = {"phikon2": "owkin/phikon-v2", "phikon": "owkin/phikon"}
ENCODER_REVISION = os.environ.get("CCRCC_ENCODER_REVISION", "2ae989a9c40cffaa27f0a6cb29cc94d1d6f9a5fd")
QC_VERSION = "tile_qc_v3_diagnostic_only_2026-11-05"
APPLY_HEURISTIC_QC = os.environ.get("CCRCC_APPLY_HEURISTIC_QC", "0") == "1"
MIN_TISSUE_FRACTION = 0.5
MIN_FOCUS_VARIANCE = 20.0
MAX_INK_FRACTION = 0.02
EMBED_DIM = {"phikon2": 1024, "phikon": 768}
IMAGE_MEAN = (0.485, 0.456, 0.406)   # from the model's preprocessor_config.json
IMAGE_STD = (0.229, 0.224, 0.225)

# ---- Attention-MIL head (small, the only trained part) ----
HIDDEN = 256
TRAIN_BATCH = 8            # fixed patient minibatch; padded bags mask missing tiles
ATTN_DIM = 128
DROPOUT = 0.25
LR = 1e-4
WEIGHT_DECAY = 1e-5
EPOCHS = 30                # upper bound; early stopping usually ends sooner
PATIENCE = 5               # epochs without inner-validation improvement before stopping
VAL_FRAC = 0.15            # inner-validation share of each training fold
BAG_TILES = 500            # fresh random tile sample per bag, same size in training and testing
TEST_DRAWS = 4             # test predictions are averaged over this many tile samples

# ---- Cross-validation (STRICT patient-level; no patient in train & test) ----
N_FOLDS = 5
N_REPEATS = 5
SEED = 0

# ---- Survival / H2 ----
SURV_COVARIATES = ["age", "sex_male", "grade_high", "stage_high"]
BOOTSTRAP = 500


def best_device():
    """CCRCC_DEVICE if set, else CUDA, then Apple GPU, then Intel GPU, then CPU."""
    import torch
    if os.environ.get("CCRCC_DEVICE"):
        return os.environ["CCRCC_DEVICE"]
    if torch.cuda.is_available():
        return "cuda"
    if torch.backends.mps.is_available():
        return "mps"
    if hasattr(torch, "xpu") and torch.xpu.is_available():
        return "xpu"
    return "cpu"
