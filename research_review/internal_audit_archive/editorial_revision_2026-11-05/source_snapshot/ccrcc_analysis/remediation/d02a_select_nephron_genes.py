"""D02(a): select and freeze non-PT nephron genes from GSE159115 only.

Reads only the single-cell pseudobulk table. TCGA and CPTAC are touched only to confirm that a symbol
exists, from the gene-annotation probemap and the CPTAC column header (no expression value is read).
    .venv/bin/python ccrcc_analysis/remediation/d02a_select_nephron_genes.py
"""
from __future__ import annotations

import json
import sys
from datetime import date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CPTAC, OUT_ROOT, TCGA, outdir, sha256, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import modules as mod  # noqa: E402

OUT = outdir("d02a_nephron_index")
TABLE = OUT_ROOT / "d02_scrna_tables" / "pseudobulk_cp10k.npz"
META = OUT_ROOT / "d02_scrna_tables" / "pseudobulk_meta.csv"

SEGMENTS = {"TAL": ["TAL"], "DCT_CNT": ["DCT", "CNT"], "PC": ["PC"], "IC": ["IC-A"], "thin_limb": ["tAL", "DL"]}
MIN_TYPE_CELLS = 10           # a donor contributes to a cell type only with at least this many cells
MIN_DONORS = 3                # donors required for a segment profile
MIN_TARGET_CP10K = 3.0        # abundance floor, to limit floor effects in bulk
MIN_TARGET_DETECT = 0.30      # detected in this share of target cells in the median donor
MAX_RATIO_MALIGNANT = 0.02    # every malignant patient, mean relative to target mean
MAX_DETECT_MALIGNANT = 0.05   # every malignant patient
MAX_RATIO_TUMOR_OTHER = 0.02  # any non-malignant type in tumor samples, relative to target
MAX_RATIO_PT = 0.10           # benign PT cells, relative to target (normal samples carry ambient RNA)
MAX_RATIO_NORMAL_OTHER = 0.15 # non-nephron cell types in normal samples, relative to target
TOP_PER_SEGMENT = 8
NON_NEPHRON_NORMAL = ["AEA-DVR", "AVR", "GC", "Mesangial", "Peri", "vSMC", "Macro", "Mono", "NKcell",
                      "Tcell", "Bcell"]
PT_TYPES = ["PT-A", "PT-B", "PT-C"]


def group_means(means, meta, mask, cells=MIN_TYPE_CELLS):
    rows = meta.index[mask & (meta.cells >= cells)]
    return means[rows]


def main():
    data = np.load(TABLE, allow_pickle=True)
    means, detect = data["mean_cp10k"], data["detect_frac"]
    genes = np.array([str(g) for g in data["genes"]])
    meta = pd.read_csv(META).set_index("group").loc[[str(g) for g in data["groups"]]].reset_index()

    probemap = set(pd.read_csv(TCGA / "gencode.v36.annotation.gtf.gene.probemap", sep="\t", usecols=["gene"])["gene"])
    cptac_columns = set(pd.read_csv(CPTAC / "transcriptomics.csv", nrows=0).columns)
    universe = set(mod.GENE_UNIVERSE)
    tumor_mask = (meta.dataset == "ccRCC") & (meta.anno == "Tumor")
    tumor_other_mask = (meta.dataset == "ccRCC") & (meta.anno != "Tumor")
    pt_mask = (meta.dataset == "normal") & meta.anno.isin(PT_TYPES)
    normal_other_mask = (meta.dataset == "normal") & meta.anno.isin(NON_NEPHRON_NORMAL)

    rows = []
    for segment, types in SEGMENTS.items():
        mask = (meta.dataset == "normal") & meta.anno.isin(types) & (meta.cells >= MIN_TYPE_CELLS)
        donor_values, donor_detect = [], []
        for donor, part in meta[mask].groupby("patient"):
            weights = part.cells.to_numpy(float)
            donor_values.append(np.average(means[part.index], axis=0, weights=weights))
            donor_detect.append(np.average(detect[part.index], axis=0, weights=weights))
        if len(donor_values) < MIN_DONORS:
            raise SystemExit(f"Segment {segment} has only {len(donor_values)} donors")
        donor_values, donor_detect = np.array(donor_values), np.array(donor_detect)
        target = np.median(donor_values, axis=0)
        target_low = np.sort(donor_values, axis=0)[1]         # second lowest donor
        malignant = group_means(means, meta, tumor_mask).max(axis=0)
        malignant_detect = group_means(detect, meta, tumor_mask).max(axis=0)
        tumor_other = group_means(means, meta, tumor_other_mask, cells=20).max(axis=0)
        benign_pt = group_means(means, meta, pt_mask, cells=20).max(axis=0)
        normal_other = group_means(means, meta, normal_other_mask, cells=20).max(axis=0)
        keep = ((target >= MIN_TARGET_CP10K) & (target_low >= MIN_TARGET_CP10K / 3)
                & (np.median(donor_detect, axis=0) >= MIN_TARGET_DETECT)
                & (malignant <= MAX_RATIO_MALIGNANT * target)
                & (malignant_detect <= MAX_DETECT_MALIGNANT)
                & (tumor_other <= MAX_RATIO_TUMOR_OTHER * target)
                & (benign_pt <= MAX_RATIO_PT * target)
                & (normal_other <= MAX_RATIO_NORMAL_OTHER * target))
        for g in np.flatnonzero(keep):
            symbol = genes[g]
            rows.append(dict(segment=segment, gene=symbol, target_cp10k=float(target[g]),
                             target_low_donor_cp10k=float(target_low[g]),
                             target_detect=float(np.median(donor_detect[:, g])), donors=len(donor_values),
                             max_malignant_cp10k=float(malignant[g]), max_malignant_detect=float(malignant_detect[g]),
                             max_tumor_other_cp10k=float(tumor_other[g]), max_benign_pt_cp10k=float(benign_pt[g]),
                             max_normal_other_cp10k=float(normal_other[g]),
                             in_tcga_annotation=symbol in probemap, in_cptac_columns=symbol in cptac_columns,
                             in_repo_module=symbol in universe))
    candidates = pd.DataFrame(rows)
    candidates["specificity"] = candidates.target_cp10k / (
        candidates[["max_malignant_cp10k", "max_tumor_other_cp10k"]].max(axis=1) + 0.05)
    candidates.sort_values(["segment", "target_cp10k"], ascending=[True, False]).to_csv(OUT / "candidate_genes.csv", index=False)

    usable = candidates[candidates.in_tcga_annotation & candidates.in_cptac_columns & ~candidates.in_repo_module].copy()
    # A gene passing in more than one segment is assigned to its most abundant segment.
    usable = usable.sort_values("target_cp10k", ascending=False).drop_duplicates("gene")
    frozen = {}
    for segment, part in usable.groupby("segment"):
        frozen[segment] = part.sort_values("target_cp10k", ascending=False).gene.head(TOP_PER_SEGMENT).tolist()
    record = dict(created=date.today().isoformat(), source="GSE159115 annotated cells only",
                  thresholds=dict(MIN_TYPE_CELLS=MIN_TYPE_CELLS, MIN_DONORS=MIN_DONORS, MIN_TARGET_CP10K=MIN_TARGET_CP10K,
                                  MIN_TARGET_DETECT=MIN_TARGET_DETECT, MAX_RATIO_MALIGNANT=MAX_RATIO_MALIGNANT,
                                  MAX_DETECT_MALIGNANT=MAX_DETECT_MALIGNANT, MAX_RATIO_TUMOR_OTHER=MAX_RATIO_TUMOR_OTHER,
                                  MAX_RATIO_PT=MAX_RATIO_PT, MAX_RATIO_NORMAL_OTHER=MAX_RATIO_NORMAL_OTHER,
                                  TOP_PER_SEGMENT=TOP_PER_SEGMENT),
                  segments=SEGMENTS, podocyte_note="Podo has 6 annotated cells across 2 donors; no donor-level profile can be built, "
                  "so no podocyte genes were selected.", genes=frozen)
    path = OUT / "frozen_nephron_genes.json"
    path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    digest = sha256(path)
    (OUT / "frozen_nephron_genes.sha256").write_text(f"{digest}  frozen_nephron_genes.json\n")
    write_readme(OUT, ".venv/bin/python ccrcc_analysis/remediation/d02a_select_nephron_genes.py", "none (deterministic)",
                 [TABLE, META], purpose="Frozen non-PT nephron gene list; selection sees GSE159115 only.",
                 notes=f"Frozen list SHA-256: {digest}. Later steps verify this hash before using the list.")
    print(json.dumps(frozen, indent=1))
    print(digest)
    show = usable.sort_values(["segment", "target_cp10k"], ascending=[True, False]).groupby("segment").head(TOP_PER_SEGMENT)
    print(show[["segment", "gene", "target_cp10k", "target_low_donor_cp10k", "target_detect", "max_malignant_cp10k",
                "max_malignant_detect", "max_tumor_other_cp10k", "max_benign_pt_cp10k", "max_normal_other_cp10k"]].round(3).to_string())
    print(len(candidates), candidates.groupby("segment").size().to_dict())


if __name__ == "__main__":
    main()
