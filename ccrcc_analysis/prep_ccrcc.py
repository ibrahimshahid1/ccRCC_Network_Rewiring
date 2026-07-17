from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TCGA = ROOT / "ccrcc_data" / "tcga_kirc"
ART = Path(__file__).resolve().parent / "artifacts"

PANEL_SIZE = 1200          # genes kept for the co-expression panel
MIN_MEAN_LOG2TPM = 1.0     # drop genes below this mean expression


def _barcode15(s: str) -> str:
    """First 15 chars of a TCGA barcode: patient + sample-type (no vial letter)."""
    return "-".join(s.split("-")[:4])[:15]


def load_expression() -> pd.DataFrame:
    """genes x samples log2(tpm); returned as samples x genes, version-stripped."""
    t = time.time()
    df = pd.read_csv(TCGA / "TCGA-KIRC.star_tpm.tsv.gz", sep="\t",
                     index_col=0)
    df.index = [g.split(".")[0] for g in df.index]          # strip ENSG version
    df = df[~df.index.duplicated(keep="first")]
    X = df.T.astype(np.float32)                              # samples x genes
    print(f"[prep] expression {X.shape[0]} samples x {X.shape[1]} genes "
          f"[{time.time()-t:.0f}s]")
    return X


def load_metadata(barcodes: list[str]) -> pd.DataFrame:
    """Per-sample table: sample_type (tumor/normal), AJCC stage, grade."""
    meta = pd.DataFrame({"barcode": barcodes})
    meta["bc15"] = meta["barcode"].map(_barcode15)
    # sample type from the barcode (01/05 = tumour, 11 = normal-adjacent)
    code = meta["barcode"].str.extract(r"-(\d\d)[A-Z]*$")[0]
    meta["sample_type"] = np.where(code == "11", "normal", "tumor")

    # AJCC stage from the GDC clinical file
    clin = pd.read_csv(TCGA / "TCGA-KIRC.clinical.tsv.gz", sep="\t", dtype=str)
    clin["bc15"] = clin["sample"].map(_barcode15)
    stage_map = (clin.dropna(subset=["ajcc_pathologic_stage.diagnoses"])
                 .drop_duplicates("bc15")
                 .set_index("bc15")["ajcc_pathologic_stage.diagnoses"])
    meta["stage"] = meta["bc15"].map(stage_map)

    # histologic grade from the optional legacy Xena clinical matrix
    meta["grade"] = np.nan
    for name in ("KIRC_clinicalMatrix", "KIRC_clinicalMatrix.gz"):
        p = TCGA / name
        if p.exists():
            leg = pd.read_csv(p, sep="\t", dtype=str)
            gcol = next((c for c in leg.columns
                         if "neoplasm_histologic_grade" in c.lower()
                         or c.lower() == "grade"), None)
            idcol = leg.columns[0]
            if gcol:
                leg["bc15"] = leg[idcol].astype(str).map(_barcode15)
                gmap = leg.drop_duplicates("bc15").set_index("bc15")[gcol]
                meta["grade"] = meta["bc15"].map(gmap)
                print(f"[prep] grade loaded from {name} ({gcol})")
            break
    if meta["grade"].isna().all():
        print("[prep] NOTE no grade file found -- grade analyses will be skipped "
              "until KIRC_clinicalMatrix is downloaded.")
    return meta


def load_symbol_map() -> dict:
    """Ensembl gene ID (version-stripped) -> HGNC symbol, from the probemap."""
    p = TCGA / "gencode.v36.annotation.gtf.gene.probemap"
    if not p.exists():
        print("[prep] NOTE no probemap -- results will use Ensembl IDs only.")
        return {}
    pm = pd.read_csv(p, sep="\t", dtype=str)
    pm["ens"] = pm["id"].str.split(".").str[0]
    return dict(zip(pm["ens"], pm["gene"]))


def dedup_tumor_keep(meta: pd.DataFrame) -> np.ndarray:
    """Boolean keep-mask over meta rows: all normals + one tumor row per patient.

    Concern 2 fix. Among a patient's tumor samples, keep the primary-tumor sample
    with the earliest sample-type/vial code (e.g. '01A' before '01B'; primary '01'
    before additional-primary '05'). Rows are otherwise treated as independent
    patients downstream, so collapsing duplicates restores one experimental unit
    per patient.
    """
    m = meta.copy()
    m["patient"] = m["barcode"].map(lambda b: "-".join(str(b).split("-")[:3]))
    # the field after the patient barcode, e.g. '01A' / '01B' / '05A'
    m["svkey"] = m["barcode"].map(
        lambda b: str(b).split("-")[3] if len(str(b).split("-")) > 3 else "")
    keep = np.ones(len(m), dtype=bool)
    tum = m["sample_type"] == "tumor"
    dropped = []
    for _, grp in m[tum].groupby("patient"):
        if len(grp) > 1:
            keeper = grp.sort_values("svkey").index[0]
            for i in grp.index:
                if i != keeper:
                    keep[i] = False
                    dropped.append(m.at[i, "barcode"])
    if dropped:
        print(f"[prep] de-dup: dropped {len(dropped)} duplicate tumor rows "
              f"({', '.join(dropped)})")
    return keep


def build_panel(X: pd.DataFrame) -> list[str]:
    """Most-variable expressed genes."""
    mean = X.mean(axis=0)
    expressed = X.loc[:, mean >= MIN_MEAN_LOG2TPM]
    var = expressed.var(axis=0)
    panel = var.sort_values(ascending=False).index[:PANEL_SIZE].tolist()
    print(f"[prep] panel: {len(panel)} of {X.shape[1]} genes "
          f"(expressed {expressed.shape[1]}, top {PANEL_SIZE} by variance)")
    return panel


def main() -> None:
    ART.mkdir(parents=True, exist_ok=True)
    X = load_expression()
    meta = load_metadata(list(X.index))

    # Concern 2: collapse duplicate tumor samples to one row per patient.
    keep = dedup_tumor_keep(meta)
    X = X.iloc[keep]
    meta = meta.iloc[keep].reset_index(drop=True)
    print(f"[prep] after de-dup: {X.shape[0]} samples "
          f"({int((meta['sample_type'] == 'tumor').sum())} tumor, "
          f"{int((meta['sample_type'] == 'normal').sum())} normal)")

    panel = build_panel(X)

    symap = load_symbol_map()
    symbols = np.array([symap.get(g, g) for g in panel])

    Xp = X[panel].to_numpy(dtype=np.float32)
    np.savez_compressed(ART / "panel.npz",
                        X=Xp,
                        gene_ids=np.array(panel),
                        symbols=symbols,
                        barcodes=np.array(X.index))
    meta.to_csv(ART / "samples.csv", index=False)

    print(f"[prep] wrote {ART/'panel.npz'}  X={Xp.shape}")
    print(f"[prep] wrote {ART/'samples.csv'}")
    print("[prep] sample_type:\n" + meta["sample_type"].value_counts().to_string())
    print("[prep] stage:\n" + meta["stage"].value_counts(dropna=False).to_string())


if __name__ == "__main__":
    main()
