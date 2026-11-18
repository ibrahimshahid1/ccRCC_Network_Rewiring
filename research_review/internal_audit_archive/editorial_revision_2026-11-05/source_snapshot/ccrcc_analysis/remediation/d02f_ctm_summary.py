"""D02(f): summarize the exploratory CTM texture run. Fixed-model texture assignments on 7 slides, not histology.
    .venv/bin/python ccrcc_analysis/remediation/d02f_ctm_summary.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, REPO, XPS, outdir, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

OUT = outdir("d02f_ctm_audit")


def main():
    s = pd.read_csv(OUT / "run" / "slide_summary.csv")
    p = s[s.scale == "primary_0p25_um_per_pixel"].set_index("patient")
    columns = {f"raw_softmax_{c}_conditional_on_model_nonempty_area": c for c in ("cancer", "normal", "stroma", "other", "blood")}
    table = p[list(columns)].rename(columns=columns)
    native = s[s.scale == "native_input_grid"].set_index("patient")
    table["normal_native_grid"] = native["raw_softmax_normal_conditional_on_model_nonempty_area"]
    tumor = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", index_col=0)
    slide = pd.read_csv(OUT_ROOT / "d02b_slide_records" / "patient_slide_table.csv", index_col=0)
    image = pd.read_csv(XPS / "oof_abmil.csv", index_col=0)
    table = table.join(tumor[["pt", "I_log", "f_cons"]]).join(slide[["top_percent_normal_cells", "bottom_percent_normal_cells"]]).join(image[["img_pt_identity_no_fbp1"]])
    table.to_csv(OUT / "ctm_seven_slides.csv")
    write_readme(OUT, ".venv/bin/python -m hne_pipeline.automated_renal_audit --checkpoint data/external/renal_texture_models/resnet18_tissue_classification.pth --output results/remediation_2026-11-05/d02f_ctm_audit/run --device cpu --batch-size 32", "none",
                 [REPO / "data/external/renal_texture_models/resnet18_tissue_classification.pth", OUT / "run" / "slide_summary.csv"],
                 purpose="First application of the CTM texture model to real slides in this repository. Exploratory, 7 of the 25 packet slides have local pixels. Reviewer annotations were not touched.",
                 notes="Model trained on TCGA-KIRC (released source covers 499 of 510 project patients), so this is not independent. 'Normal' means normal renal texture and does not isolate proximal tubule.")
    pd.set_option("display.width", 200)
    print(table.round(3).to_string())
    print(table.drop(columns=[]).corr(method="spearman").round(2).loc[["normal"], ["pt", "I_log", "img_pt_identity_no_fbp1"]].to_string())
    return table


if __name__ == "__main__":
    main()
