"""Verify the immutable v1 RNA labels and their original gene definitions.

This entry point is read-only. Restore missing v1 files from version control.
New residualized endpoints require a separate versioned file, parent hash,
source provenance, formula and an honestly dated analysis specification.
"""
from __future__ import annotations
import sys, json, hashlib
from pathlib import Path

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
    frozen = OUT / "pt_morphology_labels.csv"
    if not frozen.exists():
        raise FileNotFoundError("Restore the original v1 labels from version control; new endpoints require a new versioned file")
    expected = "c4d705b7295fa1704f6fcdea12a7b2ee3debc0d5fe433dff200c034dd3f4bc15"
    actual = hashlib.sha256(frozen.read_bytes()).hexdigest()
    if actual != expected:
        raise ValueError(f"Frozen v1 labels changed: {actual}")
    definitions = json.loads((OUT / "label_definitions.json").read_text())
    if definitions["label_genes"] != LABELS:
        raise ValueError("Current signatures differ from the frozen v1 definitions")
    print(f"[frozen] v1 unchanged, SHA-256 {actual}; new targets need a separate versioned file")


if __name__ == "__main__":
    main()
