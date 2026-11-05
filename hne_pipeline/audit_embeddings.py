"""Validate every imported bag and produce an inspectable inventory and mean-feature cache."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

import config as C
from contracts import atomic_text, file_sha256, validate_bag, verify_labels


def audit(emb_dir, output, manifest_path=C.MANIFEST_CSV, labels_path=C.LABELS_CSV):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(manifest_path)
    labels = pd.read_csv(labels_path, index_col=0)
    label_hash = verify_labels(labels_path)
    if manifest.patient.duplicated().any() or manifest.file_id.duplicated().any():
        raise ValueError("This run's frozen policy requires exactly one selected slide per patient")
    if not labels.index.is_unique or not set(manifest.patient) <= set(labels.index):
        raise ValueError("Label join is not one-to-one")
    expected = set(manifest.patient)
    found = {p.stem for p in Path(emb_dir).glob("*.h5")}
    if found != expected:
        raise ValueError(f"Bag cohort mismatch: missing={sorted(expected-found)}, extra={sorted(found-expected)}")
    rows, means = [], []
    for row in manifest.itertuples():
        path = Path(emb_dir) / f"{row.patient}.h5"
        emb, coords, attrs, missing = validate_bag(path, row, C.EMBED_DIM[C.ENCODER])
        if attrs.get("encoder") != C.ENCODER_MODEL[C.ENCODER]:
            raise ValueError(f"Unexpected or mixed encoder in {path}")
        means.append(emb.mean(0))
        rows.append(dict(patient=row.patient, file_id=row.file_id, file_name=row.file_name,
                         n_tiles=len(emb), dim=emb.shape[1], sha256=file_sha256(path),
                         encoder=attrs.get("encoder"), mpp=attrs["mpp"],
                         tile_l0=attrs["tile_l0"], effective_mpp=attrs["mpp"]*attrs["tile_l0"]/224,
                         coordinate_sha256=__import__('hashlib').sha256(coords.tobytes()).hexdigest(),
                         mean_feature_std=float(emb.std(0).mean()),
                         missing_provenance=";".join(missing)))
    inventory = pd.DataFrame(rows)
    X = np.stack(means)
    if len(np.unique(X, axis=0)) != len(X):
        raise ValueError("Duplicate mean feature vectors across patients")
    inventory.to_csv(output / "bag_inventory.csv", index=False)
    np.savez_compressed(output / "mean_embeddings.npz", patients=manifest.patient.to_numpy(str), X=X)
    log = pd.read_csv(Path(emb_dir) / "embedding_log.tsv", sep="\t")
    if log.patient.duplicated().any() or set(log.patient) != expected:
        raise ValueError("Extraction log does not have exactly one row per expected patient")
    aligned = log.set_index("patient").loc[inventory.patient]
    if not np.array_equal(aligned.n_tiles.to_numpy(), inventory.n_tiles.to_numpy()):
        raise ValueError("Logged tile counts disagree with bags")
    summary = dict(n_patients=len(rows), n_tiles=int(inventory.n_tiles.sum()),
                   dimensions=sorted(inventory.dim.unique().tolist()),
                   tile_count_min=int(inventory.n_tiles.min()),
                   tile_count_max=int(inventory.n_tiles.max()),
                   encoders=sorted(inventory.encoder.unique().tolist()),
                   status_counts=log.status.value_counts().to_dict(),
                   mpp_sources=log.mpp_source.value_counts().to_dict(),
                   patients_missing_provenance=int(inventory.missing_provenance.ne("").sum()),
                   embedding_seconds_sum=float(log.seconds.sum()),
                   effective_mpp_min=float(inventory.effective_mpp.min()),
                   effective_mpp_max=float(inventory.effective_mpp.max()),
                   manifest_sha256=file_sha256(manifest_path), labels_sha256=label_hash,
                   mean_embeddings_sha256=file_sha256(output / "mean_embeddings.npz"),
                   bag_inventory_sha256=file_sha256(output / "bag_inventory.csv"),
                   bags_dir=str(Path(emb_dir).resolve()),
                   limitations=["Legacy extraction has no encoder commit, weights hash, or runtime record.",
                                "Thumbnail masks do not establish tile-level blur/pen QC or tumor-only sampling.",
                                "One selected DX slide per patient; this is not an all-eligible-slide run.",
                                "TCGA may overlap Phikon-v2 self-supervised pretraining; this is internal downstream CV."])
    atomic_text(output / "embedding_audit.json", json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emb-dir", type=Path, default=C.EMB_DIR)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    audit(args.emb_dir, args.output)


if __name__ == "__main__":
    main()
