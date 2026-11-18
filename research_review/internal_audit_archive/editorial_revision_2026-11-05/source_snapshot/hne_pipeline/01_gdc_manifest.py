"""Stage 01: freeze the slide cohort and the analysis covariates.

Already run; both outputs are small tracked CSVs, so this does not need rerunning on the
machine that holds the slides. It needs ccrcc_data/ and internet access for the purity table.

Writes:
  gdc_slide_manifest.csv   seq, patient, file_id, file_name, in download_gdc_slides.py order
  analysis_covariates.csv  patient, grade4, stage4, tss, tss_group, purity_absolute, purity_call

The cohort is the frozen 510-slide manifest: one primary-tumour DX slide per RNA-overlap
patient. Order: smoke slides smallest first, then the rest shuffled with random.Random(0)
after sorting by file id, so any finished prefix past the smoke slides is a random subsample.

Purity is the published TCGA PanCanAtlas ABSOLUTE table (GDC file id below), primary tumour.
"""
from __future__ import annotations
import random
import sys
import urllib.request
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import config as C  # noqa: E402

ABSOLUTE_URL = "https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5"
CLINICAL = C.REPO / "ccrcc_data" / "tcga_kirc" / "KIRC_clinicalMatrix"
MIN_SITE_PATIENTS = 30   # smaller tissue source sites are pooled as "other" for stratification


def ordered_manifest():
    frozen = pd.read_csv(C.FROZEN_MANIFEST, sep="\t")
    smoke_ids = set(pd.read_csv(C.SMOKE_MANIFEST, sep="\t")["id"])
    smoke = frozen[frozen["id"].isin(smoke_ids)].sort_values("size")
    rest = frozen[~frozen["id"].isin(smoke_ids)].sort_values("id")
    ids = rest["id"].tolist()
    random.Random(0).shuffle(ids)
    rest = rest.set_index("id").loc[ids].reset_index()
    out = pd.concat([smoke, rest], ignore_index=True)
    manifest = pd.DataFrame({"seq": range(1, len(out) + 1), "patient": out["file_name"].str[:12],
                             "file_id": out["id"], "file_name": out["file_name"],
                             "expected_md5": out["md5sum"], "expected_bytes": out["size"],
                             "state": out["state"], "sample_type": "Primary Tumor",
                             "access": "open", "tss": out["file_name"].str[5:7],
                             "expected_slide_count": 1})
    return manifest


def load_absolute():
    sys.path.insert(0, str(C.REPO / "ccrcc_analysis"))
    from purity import build_table
    return build_table(C.STUDY / "inputs_v2")


def build_covariates(patients):
    clinical = pd.read_csv(CLINICAL, sep="\t", index_col=0, low_memory=False)
    clinical = clinical[clinical.index.str.endswith("-01")]
    clinical.index = clinical.index.str[:12]
    clinical = clinical[~clinical.index.duplicated()]
    cov = pd.DataFrame(index=pd.Index(patients, name="patient"))
    cov["grade4"] = clinical["neoplasm_histologic_grade"].reindex(cov.index).where(
        lambda s: s.isin(["G1", "G2", "G3", "G4"]))
    cov["stage4"] = clinical["pathologic_stage"].reindex(cov.index).where(
        lambda s: s.isin(["Stage I", "Stage II", "Stage III", "Stage IV"]))
    cov["tss"] = cov.index.str[5:7]
    counts = cov["tss"].map(cov["tss"].value_counts())
    cov["tss_group"] = cov["tss"].where(counts >= MIN_SITE_PATIENTS, "other")
    return cov.join(load_absolute())


def main():
    (C.STUDY / "inputs_v2").mkdir(parents=True, exist_ok=True)
    manifest = ordered_manifest()
    labels = pd.read_csv(C.LABELS_CSV, index_col=0)
    missing = set(manifest["patient"]) - set(labels.index)
    if missing or manifest["patient"].duplicated().any():
        raise SystemExit(f"manifest problem: {len(missing)} unlabelled patients or duplicates")
    if C.MANIFEST_CSV.exists():
        old = pd.read_csv(C.MANIFEST_CSV)
        if old[["patient", "file_id"]].to_dict("records") != manifest[["patient", "file_id"]].to_dict("records"):
            raise SystemExit("Frozen cohort differs; create a new version instead of replacing it")
        print("[frozen] existing manifest preserved; enriched metadata written separately")
    else:
        manifest.to_csv(C.MANIFEST_CSV, index=False)
    manifest.to_csv(C.STUDY / "inputs_v2/selected_slide_metadata.csv", index=False)
    client = manifest.rename(columns={"file_id": "id", "file_name": "filename",
                                       "expected_md5": "md5", "expected_bytes": "size"})
    client[["id", "filename", "md5", "size", "state"]].to_csv(
        C.STUDY / "inputs_v2/gdc_client_manifest.tsv", sep="\t", index=False)
    covariates = build_covariates(manifest["patient"])
    covariates.to_csv(C.STUDY / "inputs_v2/analysis_covariates.csv")
    print(f"[manifest] {len(manifest)} slides, {manifest['patient'].nunique()} patients")
    print(f"[covariates] grade4 {covariates['grade4'].notna().sum()}, "
          f"stage4 {covariates['stage4'].notna().sum()}, "
          f"purity {covariates['purity_absolute'].notna().sum()} of {len(covariates)}")
    print("[sites]", covariates["tss_group"].value_counts().to_dict())


if __name__ == "__main__":
    main()
