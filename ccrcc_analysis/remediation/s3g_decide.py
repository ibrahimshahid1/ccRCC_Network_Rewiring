"""S3: apply the written rule to the saved outputs and write verdict.json. Nothing here computes a statistic.
    .venv/bin/python -I ccrcc_analysis/remediation/s3g_decide.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s3_common as C  # noqa: E402
import pandas as pd  # noqa: E402

from common import write_readme  # noqa: E402


def main():
    C.check_frozen()
    gate = json.loads((C.OUT / "a_axes" / "gate_decision.json").read_text())
    immune = json.loads((C.OUT / "c_immune" / "immune_decision.json").read_text())
    morphology = json.loads((C.OUT / "d_morphology" / "morphology_decision.json").read_text())
    reads = pd.read_csv(C.OUT / "g_survival" / "survival_reads.csv").set_index("score")
    coherent_immune = pd.read_csv(C.OUT / "c_immune" / "immune_coherent_reference.csv")
    primary = coherent_immune[(coherent_immune.score == C.PRIMARY) & (coherent_immune.outcome == "myeloid_inflammation")]
    immune_beyond_coherent = bool(primary.beyond_RPC.all() and (primary.partial_r > primary.RPC_q975).all())
    survival_adds = bool(reads.loc[C.PRIMARY, "adds_discrimination"])
    survival_replicated = bool(reads.loc[C.PRIMARY, "direction_replicated"])
    verdict = C.verdict(gate["gate_passes"], immune["limb"], morphology["label"])
    role = C.manuscript_role(gate["gate_passes"], immune["limb"], morphology["label"], immune_beyond_coherent, morphology["beyond_coherent_T2"], survival_adds, survival_replicated)
    flag_path = C.OUT / "f_flag_labels" / "flag_decision.json"
    flag = json.loads(flag_path.read_text()) if flag_path.exists() else None
    out = dict(primary_score=C.PRIMARY, gate_passes=gate["gate_passes"], immune_limb=immune["limb"], immune_labels=immune["labels"], morphology_limb=morphology["label"], verdict=verdict, oxygen_question="NOT_CURRENTLY_TESTABLE, fixed in the specification", manuscript_role=role,
               immune_beyond_RPC_myeloid=immune_beyond_coherent, morphology_beyond_RPC=morphology["beyond_coherent_T2"], survival_adds_discrimination=survival_adds, survival_direction_replicated=survival_replicated, secondary_immune_labels=immune["secondary_labels"], secondary_morphology_labels=morphology["labels_all_scores"], flagged_excluded=flag)
    (C.OUT / "verdict.json").write_text(json.dumps(out, indent=1))
    write_readme(C.OUT, "see the README in each subdirectory; .venv/bin/python -I ccrcc_analysis/remediation/s3g_decide.py", C.SEED, [C.SPEC, C.GENE_SETS, C.OUT / "AMENDMENT_2026-11-05_S3_post_hoc.md"],
                 purpose="Hypoxia stage (Section IV.C, Section VI). Subdirectories: a_axes (Parts A, B), c_immune (Part C), d_morphology (Part D), e_pseudohypoxia (Parts E, F), f_flag_labels, g_survival (Part G), h_tile_clusters, p_post_hoc (amendment). verdict.json applies the written rule.")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
