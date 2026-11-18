"""Freeze inputs and an honestly dated analysis specification before new model fits."""
from __future__ import annotations
import argparse
import datetime as dt
import json
from pathlib import Path
import sys
import pandas as pd
import config as C
from audit_embeddings import audit
from contracts import atomic_text, file_sha256, verify_labels
from cv import patient_cv_splits, assignment_table


def prepare(output, emb_dir=C.EMB_DIR):
    output = Path(output)
    verify_labels(C.LABELS_CSV)
    spec_path = output / "analysis_spec.json"
    if spec_path.exists():
        spec = json.loads(spec_path.read_text())
        if (spec["cv_sha256"] != file_sha256(output / "cv_assignments.csv")
                or spec["covariates_sha256"] != file_sha256(output / "analysis_covariates.csv")):
            raise ValueError("Existing run inputs changed")
        print(f"[frozen] verified existing run {output}; no inputs replaced")
        return
    if list(output.glob("oof_*.csv")):
        raise ValueError("Cannot create a before-fitting specification after predictions exist")
    sys.path.insert(0, str(C.REPO / "ccrcc_analysis"))
    from purity import build_table
    output.mkdir(parents=True, exist_ok=True)
    summary = audit(emb_dir, output / "input_audit")
    purity = build_table(C.STUDY / "inputs_v2")
    manifest = pd.read_csv(C.MANIFEST_CSV)
    original = pd.read_csv(C.STUDY / "analysis_covariates.csv", index_col=0)
    covariates = original.drop(columns=[c for c in original if c.startswith("purity_")]).join(
        purity, validate="one_to_one").loc[manifest.patient]
    covariates.to_csv(output / "analysis_covariates.csv")
    groups = covariates.tss.to_numpy(str)
    splits = patient_cv_splits(manifest.patient.to_numpy(), C.N_FOLDS, C.N_REPEATS, C.SEED, groups)
    assignments = assignment_table(manifest.patient.to_numpy(), groups, splits, C.N_FOLDS)
    assignments.to_csv(output / "cv_assignments.csv", index=False)
    assignments.groupby(["repeat","fold"]).agg(n_patients=("patient","size"),
        n_sites=("tss","nunique")).to_csv(output / "fold_balance.csv")
    spec = dict(created_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
        status="retrospective continuation; not a signed or registered amendment",
        this_run_predictions_existed_before_spec=False,
        prior_results_exposure="not established; this is not a prospective registration",
        primary_label=C.PRIMARY_LABEL, label_sha256=verify_labels(C.LABELS_CSV),
        manifest_sha256=file_sha256(C.MANIFEST_CSV),
        slide_policy="existing frozen one-selected-DX-slide-per-patient cohort",
        encoder=summary["encoders"], bag_provenance=summary["limitations"],
        cv=f"whole original TSS sites; {C.N_FOLDS} folds x {C.N_REPEATS} repeats; seed {C.SEED}; site-disjoint inner validation",
        h1_gate="lower 95% whole-site bootstrap CI for primary OOF Spearman exceeds zero",
        bootstrap=1000, primary_model="ABMIL: PT plus ABSOLUTE auxiliary head",
        training=dict(hidden=C.HIDDEN,attention=C.ATTN_DIM,dropout=C.DROPOUT,lr=C.LR,
            weight_decay=C.WEIGHT_DECAY,epochs=C.EPOCHS,patience=C.PATIENCE,
            batch=C.TRAIN_BATCH,bag_tiles=C.BAG_TILES,test_draws=C.TEST_DRAWS,val_fraction=C.VAL_FRAC),
        comparator="mean embedding Ridge; training-fold scaler; inner group CV alpha selection",
        h2="requires H1 and validated exact-slide purity; otherwise available-purity models are exploratory",
        h3="secondary six-head coupling after H1; does not establish cell-localized biology",
        covariates_sha256=file_sha256(output / "analysis_covariates.csv"),
        cv_sha256=file_sha256(output / "cv_assignments.csv"))
    atomic_text(spec_path, json.dumps(spec,indent=2) + "\n")
    print(f"[specification] {spec_path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--emb-dir", type=Path, default=C.EMB_DIR)
    args = parser.parse_args()
    prepare(args.run_dir, args.emb_dir)


if __name__ == "__main__":
    main()
