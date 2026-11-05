"""Build TCGA-KIRC pathology slide manifests for image-model experiments.

The first deep-learning target is intentionally cross-modal:

    H&E whole-slide image -> frozen RNA-defined PT/myeloid continuum

The model never sees RNA during training inputs. RNA only defines labels and
stratified subsets. We start with one primary-tumor diagnostic DX slide per
RNA-profiled patient, because full TCGA-KIRC slide download is hundreds of GiB.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ART = HERE / "artifacts"
PATHO = ROOT / "data" / "pathology" / "gdc_tcga_kirc"
META_JSON = PATHO / "tcga_kirc_slide_metadata.json"

sys.path.insert(0, str(HERE))
import modules as mod  # noqa: E402


def zscore(s: pd.Series) -> pd.Series:
    return (s - s.mean()) / (s.std() + 1e-9)


def slide_class(file_name: str) -> str:
    match = re.search(r"-(DX|TS|BS)\d*\.", file_name)
    return match.group(1) if match else "OTHER"


def parse_gdc_metadata() -> pd.DataFrame:
    if not META_JSON.exists():
        raise SystemExit(
            f"missing {META_JSON}. Query GDC first, then rerun this script."
        )
    payload = json.loads(META_JSON.read_text())
    rows = []
    for hit in payload["data"]["hits"]:
        cases = hit.get("cases") or []
        case = cases[0] if cases else {}
        samples = case.get("samples") or []
        sample = samples[0] if samples else {}
        file_name = hit["file_name"]
        rows.append({
            "file_id": hit.get("file_id") or hit.get("id"),
            "file_name": file_name,
            "md5sum": hit.get("md5sum", ""),
            "state": hit.get("state", ""),
            "case_id": case.get("submitter_id"),
            "sample_id": sample.get("submitter_id"),
            "sample_type": sample.get("sample_type"),
            "slide_class": slide_class(file_name),
            "access": hit.get("access"),
            "file_size": int(hit.get("file_size") or 0),
        })
    df = pd.DataFrame(rows)
    df["file_size_gib"] = df["file_size"] / 1024 ** 3
    return df


def build_label_table() -> pd.DataFrame:
    expr = mod.build_tcga_cache()
    scores = pd.DataFrame({
        "pt_no_fbp1": mod.module_score(expr, [g for g in mod.PT_IDENTITY if g != "FBP1"]),
        "myeloid_inflammation": mod.module_score(expr, mod.MYELOID_INFLAMMATION),
        "emt": mod.module_score(expr, mod.EMT),
        "fatty_acid_oxidation": mod.module_score(expr, mod.FATTY_ACID_OXIDATION),
        "vegf_ligand_hypoxia": mod.module_score(expr, mod.VEGF_LIGAND_HYPOXIA),
        "t_effector": mod.module_score(expr, mod.T_EFFECTOR),
        "endothelial_angio": mod.module_score(expr, mod.ENDOTHELIAL_ANGIO),
    }, index=expr.index)
    for col in list(scores.columns):
        scores[f"{col}_z"] = zscore(scores[col])

    surv_path = ART / "survival_full_table.csv"
    if surv_path.exists():
        clinical = pd.read_csv(surv_path, index_col=0)
        keep = ["os_time", "os_event", "age", "sex_male", "grade_high",
                "stage_high", "immune_stromal_infiltration_score", "pt_coord"]
        scores = scores.join(clinical[[c for c in keep if c in clinical.columns]])
    scores.index.name = "case_id"
    return scores.reset_index()


def choose_one_dx_per_case(slides: pd.DataFrame) -> pd.DataFrame:
    dx = slides[
        (slides["sample_type"].isin(["Primary Tumor", "Additional - New Primary"]))
        & (slides["slide_class"] == "DX")
        & (slides["access"] == "open")
    ].copy()
    # If a case has multiple DX slides, keep the largest diagnostic image.
    return (
        dx.sort_values(["case_id", "file_size"], ascending=[True, False])
          .drop_duplicates("case_id")
          .reset_index(drop=True)
    )


def add_quadrants(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["pt_group"] = np.where(out["pt_no_fbp1_z"] >= 0, "PT_high", "PT_low")
    out["myeloid_group"] = np.where(
        out["myeloid_inflammation_z"] >= 0, "MYE_high", "MYE_low"
    )
    out["pt_myeloid_quadrant"] = out["pt_group"] + "__" + out["myeloid_group"]
    out["quadrant_margin"] = out["pt_no_fbp1_z"].abs() + out["myeloid_inflammation_z"].abs()
    return out


def stratified_subset(df: pd.DataFrame, per_quadrant: int) -> pd.DataFrame:
    chosen = []
    for _, group in df.groupby("pt_myeloid_quadrant"):
        # Pick clear state examples, but avoid the largest slides for pilots.
        rank = group.assign(
            size_rank=group["file_size_gib"].rank(method="first", ascending=True),
            margin_rank=group["quadrant_margin"].rank(method="first", ascending=False),
        )
        rank["pilot_rank"] = rank["margin_rank"] + 0.35 * rank["size_rank"]
        chosen.append(rank.sort_values("pilot_rank").head(per_quadrant))
    return pd.concat(chosen).sort_values(["pt_myeloid_quadrant", "pilot_rank"])


def write_gdc_manifest(df: pd.DataFrame, path: Path) -> None:
    manifest = df[["file_id", "file_name", "md5sum", "file_size", "state"]].rename(
        columns={"file_id": "id", "file_size": "size"}
    )
    manifest.to_csv(path, sep="\t", index=False)


def main() -> None:
    PATHO.mkdir(parents=True, exist_ok=True)
    slides = parse_gdc_metadata()
    labels = build_label_table()
    one_dx = choose_one_dx_per_case(slides)
    eligible = add_quadrants(one_dx.merge(labels, on="case_id", how="inner"))

    all_csv = PATHO / "tcga_kirc_wsi_dx_labels.csv"
    eligible.to_csv(all_csv, index=False)

    all_manifest = PATHO / "manifest_tcga_kirc_dx_all_rna_overlap.tsv"
    write_gdc_manifest(eligible, all_manifest)

    pilot48 = stratified_subset(eligible, per_quadrant=12)
    pilot48.to_csv(PATHO / "tcga_kirc_wsi_dx_pilot48_labels.csv", index=False)
    write_gdc_manifest(pilot48, PATHO / "manifest_tcga_kirc_dx_pilot48.tsv")

    smoke8 = stratified_subset(eligible, per_quadrant=2)
    smoke8.to_csv(PATHO / "tcga_kirc_wsi_dx_smoke8_labels.csv", index=False)
    write_gdc_manifest(smoke8, PATHO / "manifest_tcga_kirc_dx_smoke8.tsv")

    summary = [
        "# TCGA-KIRC Pathology Dataset",
        "",
        "Source: open-access GDC TCGA-KIRC Slide Image files.",
        "",
        f"- all slide files in metadata: {len(slides):,}",
        f"- cases with one primary-tumor diagnostic DX slide: {len(one_dx):,}",
        f"- RNA-overlap DX cases: {len(eligible):,}",
        f"- all RNA-overlap DX size: {eligible['file_size_gib'].sum():.1f} GiB",
        f"- pilot48 size: {pilot48['file_size_gib'].sum():.1f} GiB",
        f"- smoke8 size: {smoke8['file_size_gib'].sum():.1f} GiB",
        "",
        "Frozen labels are RNA-derived module scores. Image models should use only",
        "the SVS slides as inputs and predict these labels under patient-level CV.",
        "",
        "Files:",
        f"- `{all_csv.name}`: complete eligible slide-label table.",
        f"- `{all_manifest.name}`: GDC manifest for all eligible DX slides.",
        "- `manifest_tcga_kirc_dx_pilot48.tsv`: stratified pilot manifest.",
        "- `manifest_tcga_kirc_dx_smoke8.tsv`: tiny reader/model smoke test.",
        "",
        "Download examples:",
        "",
        "```bash",
        "gdc-client download -m data/pathology/gdc_tcga_kirc/manifest_tcga_kirc_dx_smoke8.tsv -d data/pathology/gdc_tcga_kirc/slides_smoke8",
        "gdc-client download -m data/pathology/gdc_tcga_kirc/manifest_tcga_kirc_dx_pilot48.tsv -d data/pathology/gdc_tcga_kirc/slides_pilot48",
        "```",
    ]
    (PATHO / "README.md").write_text("\n".join(summary) + "\n")

    print("\n".join(summary))


if __name__ == "__main__":
    main()
