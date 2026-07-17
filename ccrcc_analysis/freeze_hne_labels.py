"""Freeze the RNA-defined labels for the H&E morphology study, BEFORE any image is touched.

Rationale: the whole point of the multimodal added-value test is that the labels are fixed
in advance from the expression data, so the imaging model cannot be tuned to them post hoc.
This writes a versioned per-patient label table (TCGA-KIRC) keyed by patient barcode, which
joins directly to GDC diagnostic-slide case submitter IDs.

Labels (continuous, per-sample mean of across-sample z-scores; modules.module_score):
  pt_identity_no_fbp1   PT differentiation axis (11-gene PT set minus FBP1)
  myeloid_inflammation  myeloid-inflammatory pole
  emt                   EMT / mesenchymal
  fatty_acid_oxidation  FAO / oxidative
  hif_target, vegf_ligand_hypoxia   (secondary, for coupling checks)
Clinical/outcome (baseline to beat): grade_high, stage_high, age, sex_male, os_time, os_event.

Outputs (results/hne_pt_morphology/): pt_morphology_labels.csv, label_definitions.json, README.md
"""
from __future__ import annotations
import sys, json, datetime
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
OUT = HERE.parent / "results" / "hne_pt_morphology"
sys.path.insert(0, str(HERE))
import modules as mod  # noqa: E402

LABELS = {
    "pt_identity_no_fbp1": [g for g in mod.PT_IDENTITY if g != "FBP1"],
    "myeloid_inflammation": mod.MYELOID_INFLAMMATION,
    "emt": mod.EMT,
    "fatty_acid_oxidation": mod.FATTY_ACID_OXIDATION,
    "hif_target": mod.HIF_TARGET,
    "vegf_ligand_hypoxia": mod.VEGF_LIGAND_HYPOXIA,
}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    expr = mod.build_tcga_cache()                       # per-patient log2-TPM, gene universe
    sc = pd.DataFrame({name: mod.module_score(expr, genes) for name, genes in LABELS.items()},
                      index=expr.index)
    sc.index.name = "patient"

    surv = pd.read_csv(ART / "survival_table.csv", index_col=0)
    keep = [c for c in ["os_time", "os_event", "age", "sex_male", "grade_high", "stage_high"]
            if c in surv.columns]
    df = sc.join(surv[keep], how="left")

    # gene presence in the cache (honesty: which signature genes were actually measured)
    present = {name: {"n_requested": len(genes),
                      "n_present": int(sum(g in expr.columns for g in genes)),
                      "missing": [g for g in genes if g not in expr.columns]}
               for name, genes in LABELS.items()}

    df.to_csv(OUT / "pt_morphology_labels.csv")
    defs = {
        "created_utc": datetime.datetime.utcnow().isoformat() + "Z",
        "cohort": "TCGA-KIRC (per-patient primary tumor)",
        "n_patients": int(df.shape[0]),
        "scoring": "per-sample mean of across-sample z-scored log2-TPM (modules.module_score)",
        "note_fbp1": "FBP1 excluded from the PT axis (robustness control); has no bearing on the image side.",
        "join_key": "patient barcode (TCGA-XX-XXXX) == GDC case submitter_id for diagnostic slides",
        "frozen_before_imaging": True,
        "label_genes": LABELS,
        "gene_presence": present,
        "clinical_columns": keep,
        "source": ["artifacts/tcga_module_expr.csv", "artifacts/survival_table.csv"],
    }
    (OUT / "label_definitions.json").write_text(json.dumps(defs, indent=2))

    readme = f"""# Frozen RNA labels for the ccRCC H&E morphology study

Created {defs['created_utc']} from {', '.join(defs['source'])}.
{defs['n_patients']} TCGA-KIRC patients. Scoring: {defs['scoring']}.

These labels are FROZEN before any whole-slide image is processed. The imaging model
(foundation-model tile embeddings -> attention-MIL) is trained to predict these continuous
scores under strict patient-level CV. The study's real tests are NOT prediction accuracy:
  (ii) does the image-derived PT axis add prognostic value ORTHOGONAL to ISUP grade + stage?
  (iii) does image-space reproduce the PT<->myeloid / PT<->FAO coupling seen in RNA, and are
        the image-vs-RNA disagreement cases biologically coherent?

Columns: {', '.join(list(LABELS) + keep)}.
Join to GDC diagnostic slides on the patient barcode (== case submitter_id).
"""
    (OUT / "README.md").write_text(readme)

    # quick sanity: the RNA coupling the image must later reproduce
    corr = sc.corr()
    print(f"[labels] {df.shape[0]} patients, {len(LABELS)} continuous labels + {len(keep)} clinical")
    print("[gene presence]", {k: f"{v['n_present']}/{v['n_requested']}" for k, v in present.items()})
    print("[RNA coupling to reproduce in image-space]")
    print(f"  PT vs myeloid = {corr.loc['pt_identity_no_fbp1','myeloid_inflammation']:+.2f}  "
          f"PT vs EMT = {corr.loc['pt_identity_no_fbp1','emt']:+.2f}  "
          f"PT vs FAO = {corr.loc['pt_identity_no_fbp1','fatty_acid_oxidation']:+.2f}")
    print(f"[out] {OUT}")


if __name__ == "__main__":
    main()
