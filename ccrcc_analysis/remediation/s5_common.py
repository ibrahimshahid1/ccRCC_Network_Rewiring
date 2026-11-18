"""S5: helpers for the population controls. Spec: results/remediation_2026-11-06/s5_population_controls/SPEC_2026-11-06_S5.md.

Everything a stage 5 reading depends on is here so that it can be tested on planted data: the clear-cell selection, the two named
standardizations, the robustness rule, the specificity rule, the S5-A rule, the comparator filter and the admixture rule elements.
"""
from __future__ import annotations

import json
import os
import resource
import shutil
import sys
from datetime import date
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, REPO, sha256  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import modules as mod  # noqa: E402

SEED = 20261105
ROOT = REPO / "results" / "remediation_2026-11-06"
OUT = ROOT / "s5_population_controls"
SPEC = OUT / "SPEC_2026-11-06_S5.md"
SPEC_SHA256 = "36da64004e1409d9f34ce9ef6a92217d0ace08c67c2dad8c98711d9e25402c6f"
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
FAO = list(mod.FATTY_ACID_OXIDATION)
MYELOID = list(mod.MYELOID_INFLAMMATION)
COV4 = ["age", "sex_male", "grade_high", "stage_high"]
COV5 = COV4 + ["purity_absolute"]
CLEAR_CELL_LABEL = "Clear cell renal cell carcinoma"
DISTAL_TYPES = ("DCT", "CNT", "TAL", "PC", "IC-A", "IC-B", "IC-PC")
STRICT_TYPES = ("DCT", "CNT")
REBUILT = "gene z-scores rebuilt in the subset"
ALL_TUMOR = "all-tumor gene z-scores"
VERDICT_NOTE = "Post hoc. This never replaces the verdict of record, mixture. No label is derived from these elements."
MIN_FREE_BYTES = 3 * 1024 ** 3


def subdir(name):
    path = OUT / name
    path.mkdir(parents=True, exist_ok=True)
    return path


def check_spec():
    if sha256(SPEC) != SPEC_SHA256:
        raise SystemExit("Specification changed; write a dated amendment instead.")


def check_disk():
    free = shutil.disk_usage(REPO).free
    if free < MIN_FREE_BYTES:
        raise SystemExit(f"Disk free {free / 1024 ** 3:.2f} GB is below the 3 GB limit; stopping.")
    return free


def max_rss_gb():
    """Peak resident set of this process. macOS reports bytes."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 3


def git_commit():
    """Commit of the working tree, read from .git so that no git command runs."""
    head = (REPO / ".git" / "HEAD").read_text().strip()
    if not head.startswith("ref:"):
        return head
    ref = head.split(" ", 1)[1]
    loose = REPO / ".git" / ref
    if loose.exists():
        return loose.read_text().strip()
    packed = REPO / ".git" / "packed-refs"
    for line in packed.read_text().splitlines():
        if line.endswith(ref):
            return line.split(" ", 1)[0]
    return "unavailable"


# Population ------------------------------------------------------------------------------------------------------------
def clear_cell_patients(histologic_type):
    """Patients labeled clear-cell by the source study. Exact match: the other label contains the same words."""
    series = pd.Series(histologic_type).astype(str)
    return series.index[series == CLEAR_CELL_LABEL]


def without(patients, drop):
    """Patients in the given order, without those in `drop`."""
    drop = set(drop)
    return pd.Index([p for p in patients if p not in drop])


NOT_LISTED = "not in Table S1"
LISTED_PATHOLOGY = "ccRCC"


def published_status(patients, pathology):
    """Published pathology for each patient, or the not-listed marker. `pathology` is indexed by patient barcode."""
    return pd.Series([pathology.loc[p] if p in pathology.index else NOT_LISTED for p in patients], index=patients, dtype=str)


def listed_cases(status):
    """Patients the published list keeps as ccRCC. Other kidney types and absent cases are not listed cases."""
    return status.index[status == LISTED_PATHOLOGY]


# The two named standardizations ----------------------------------------------------------------------------------------
def score_rebuilt(expr, genes, patients):
    """Gene z-scores rebuilt in the subset: gene means and SDs are estimated on `patients` only."""
    return mod.module_score(expr.loc[patients], genes)


def score_all_tumor(expr, genes, patients):
    """All-tumor gene z-scores: gene means and SDs are estimated on every tumor in `expr`, then restricted to `patients`."""
    return mod.module_score(expr, genes).loc[patients]


SCORERS = {REBUILT: score_rebuilt, ALL_TUMOR: score_all_tumor}


# Reading rules ---------------------------------------------------------------------------------------------------------
def excludes_null(lo, hi, null):
    return not (lo <= null <= hi)


def robustness_read(estimate, lo, hi, ref_lo, ref_hi, null):
    """Stage 2 rule: robust if the estimate is inside the reference interval and its status against the null is unchanged."""
    inside = bool(ref_lo <= estimate <= ref_hi)
    changed = bool(excludes_null(lo, hi, null) != excludes_null(ref_lo, ref_hi, null))
    return dict(inside_reference_interval=inside, null_status_changed=changed, read="robust" if inside and not changed else "sensitive")


def specificity_label(pt_lo, pt_hi, comparator_lo, comparator_hi):
    """S2A rule, unchanged."""
    favored = (pt_hi < 1 or pt_lo > 1) and (comparator_lo <= 1 <= comparator_hi)
    return "specific to PT over the distal set" if favored else "not separable from the distal set in this cohort"


def above_random(r_tcga, q975_tcga, r_cptac, q975_cptac):
    """S5-A, FAO."""
    return "above random" if (r_tcga > q975_tcga and r_cptac > q975_cptac) else "not beyond random"


def below_random(r_tcga, q025_tcga, r_cptac, q025_cptac):
    """S5-A, myeloid inflammation."""
    return "below random" if (r_tcga < q025_tcga and r_cptac < q025_cptac) else "not beyond random"


# Comparator filter -----------------------------------------------------------------------------------------------------
def load_pseudobulk(root=None):
    root = Path(root) if root is not None else OUT_ROOT / "d02_scrna_tables"
    data = np.load(root / "pseudobulk_cp10k.npz", allow_pickle=True)
    meta = pd.read_csv(root / "pseudobulk_meta.csv")
    return pd.DataFrame(data["mean_cp10k"], index=data["groups"], columns=data["genes"]), meta


def donor_type_means(matrix, meta, dataset="normal", min_cells=20):
    """Cell type by gene: mean over the donors of that type with at least `min_cells` cells."""
    kept = meta[(meta.dataset == dataset) & (meta.cells >= min_cells)]
    return matrix.loc[kept.group].groupby(kept.anno.values).mean()


def highest_type(table, genes):
    """Highest cell type per gene. A gene absent from the table or with a maximum of 0 has no highest type (empty string)."""
    out = {}
    for gene in genes:
        if gene not in table.columns:
            out[gene] = ""
            continue
        values = table[gene]
        out[gene] = str(values.idxmax()) if float(values.max()) > 0 else ""
    return pd.Series(out, dtype=str)


def distal_filter(genes, table, pt_panel, keep_types=DISTAL_TYPES):
    """Keep a gene if its highest normal cell type is in `keep_types` and it is not in the PT panel. Order of `genes` is kept."""
    top = highest_type(table, genes)
    panel = set(pt_panel)
    return [g for g in genes if top[g] in set(keep_types) and g not in panel]


COMPOSITION_GROUPS = {"DCT": "DCT or CNT", "CNT": "DCT or CNT", "PT-A": "PT state", "PT-B": "PT state", "PT-C": "PT state", "tAL": "thin limb or TAL", "DL": "thin limb or TAL", "TAL": "thin limb or TAL", "PC": "principal or intercalated", "IC-A": "principal or intercalated", "IC-PC": "principal or intercalated"}


def composition_counts(genes, table):
    """The printed composition of the comparator, from the same table."""
    present = [g for g in genes if g in table.columns]
    top = table[present].idxmax()
    groups = top.map(lambda a: COMPOSITION_GROUPS.get(a, "elsewhere"))
    counts = groups.value_counts().to_dict()
    expressed = table[present].max() >= 1
    return dict(total=len(genes), absent=len(genes) - len(present), reach_1cp10k=int(expressed.sum()), reach_1cp10k_pt=int((groups[expressed] == "PT state").sum()), **{k: int(v) for k, v in counts.items()})


# Admixture rule elements -----------------------------------------------------------------------------------------------
R2 = "OOB spline R2 PT on I_log"
ATT = "Log-HR attenuation by I_log (fraction)"
E3_NAME = "Attributable PT share, mean of genes, median anchor, median tumor"
COS = "Fingerprint cosine PC1 with uniform direction"
SHARE = "Fingerprint PC1 variance share"
A3_MEDIAN = "Attributable PT share, mean of genes, cortex_rich anchor, median tumor"
A3_P90 = "Attributable PT share, mean of genes, cortex_rich anchor, p90 tumor"
A4_SD = "SD ratio PT, low half over all"
A4_HR = "HR PT adjusted, lowest-index half"
A5_SPREAD = "Bound: fold spread of tumor-over-normal ratio among PT genes"
SUBSET_CORTEX = "Share of tumors with attributable PT above 0.5, cortex_rich anchor"
SUBSET_MEDIAN = "Share of tumors with attributable PT above 0.5, median anchor"
ELEMENT_ORDER = ["G1", "G2", "G3", "E1", "E2", "E3", "E4", "A1", "A2", "A3", "A4", "A5", "Subset"]
TCGA_ONLY = {"E2", "A2"}
EITHER = {"Subset"}
THRESHOLDS = {"G1": "AUC at least 0.98, pooled ratio at least 20", "G2": "detection limit at most 0.05", "G3": "sub-index mean Spearman at least 0.2", "E1": "spline R2 at least 0.30", "E2": "log-HR attenuation at least 0.50", "E3": "median attributable share at least 0.50",
              "E4": "cosine at least 0.95 and PC1 share at least 0.5", "A1": "spline R2 at most 0.10, upper bound at most 0.20", "A2": "log-HR attenuation at most 0.20", "A3": "cortex-rich median at most 0.20, p90 at most 0.50", "A4": "low-index SD ratio at least 0.8, HR below 1", "A5": "fold spread at least 3", "Subset": "cortex-rich share above 0.5 at least 0.10"}


def elements_for_cohort(results, gate):
    """One cohort's rule elements from a table with `analysis`, `estimate`, `ci_hi`, and a row of gate values. Thresholds as in d02_verdict."""
    table = results.drop_duplicates("analysis").set_index("analysis")

    def get(name, column="estimate"):
        return float(table.loc[name, column]) if name in table.index else float("nan")
    rows = {}
    rows["G1"] = (f"AUC {gate['auc']:.3f}; ratio {gate['pooled_normal_over_tumor']:.0f}", gate["auc"] >= 0.98 and gate["pooled_normal_over_tumor"] >= 20)
    rows["G2"] = (f"{gate['f_det']:.3f}", np.isfinite(gate["f_det"]) and gate["f_det"] <= 0.05)
    rows["G3"] = (f"{gate['subindex_mean_spearman']:.3f}", gate["subindex_mean_spearman"] >= 0.2)
    r2, r2_hi = get(R2), get(R2, "ci_hi")
    rows["E1"] = (f"{r2:.3f}", r2 >= 0.30)
    attenuation = get(ATT)
    rows["E2"] = (f"{attenuation:.3f}", attenuation >= 0.5)
    rows["E3"] = (f"{get(E3_NAME):.3f}", get(E3_NAME) >= 0.5)
    rows["E4"] = (f"cosine {get(COS):.3f}; share {get(SHARE):.3f}", get(COS) >= 0.95 and get(SHARE) >= 0.5)
    rows["A1"] = (f"{r2:.3f} (upper {r2_hi:.3f})", r2 <= 0.10 and r2_hi <= 0.20)
    rows["A2"] = (f"{attenuation:.3f}", attenuation <= 0.2)
    rows["A3"] = (f"{get(A3_MEDIAN):.3f}, {get(A3_P90):.3f}", get(A3_MEDIAN) <= 0.2 and get(A3_P90) <= 0.5)
    rows["A4"] = (f"{get(A4_SD):.3f}, HR {get(A4_HR):.3f}", get(A4_SD) >= 0.8 and get(A4_HR) < 1)
    rows["A5"] = (f"{get(A5_SPREAD):.1f}", get(A5_SPREAD) >= 3)
    rows["Subset"] = (f"cortex-rich {get(SUBSET_CORTEX):.3f}; median anchor {get(SUBSET_MEDIAN):.3f}", get(SUBSET_CORTEX) >= 0.10)
    return pd.DataFrame([dict(element=k, threshold=THRESHOLDS[k], value=rows[k][0], met=bool(rows[k][1])) for k in ELEMENT_ORDER])


def combine_elements(tcga, cptac):
    """Two-cohort reading of the elements, as in the decision table: E2 and A2 use TCGA only; the subset rule fires in either cohort."""
    t, c = tcga.set_index("element"), cptac.set_index("element")
    rows = []
    for element in ELEMENT_ORDER:
        if element in TCGA_ONLY:
            met = bool(t.loc[element, "met"])
        elif element in EITHER:
            met = bool(t.loc[element, "met"] or c.loc[element, "met"])
        else:
            met = bool(t.loc[element, "met"] and c.loc[element, "met"])
        rows.append(dict(element=element, threshold=THRESHOLDS[element], tcga=t.loc[element, "value"], cptac="" if element in TCGA_ONLY else c.loc[element, "value"], met=met))
    return pd.DataFrame(rows)


# Tables and provenance -------------------------------------------------------------------------------------------------
def write_json(path, payload):
    Path(path).write_text(json.dumps(payload, indent=1, default=str))


def readme_lines(title, command, inputs, code, purpose="", notes=""):
    lines = [f"# {title}", "", f"Date: {date.today().isoformat()}", f"Commit read from .git: {git_commit()} plus uncommitted working tree", f"Command: `{command}`", f"Seed: {SEED}", f"Python: {sys.version.split()[0]}", f"Specification SHA-256: {SPEC_SHA256}"]
    if purpose:
        lines += ["", f"Purpose: {purpose}"]
    lines += ["", "## Input SHA-256", ""]
    for item in inputs:
        item = Path(item)
        shown = item.relative_to(REPO) if REPO in item.parents else item
        lines.append(f"- `{shown}`: {sha256(item) if item.is_file() else 'directory or unavailable'}")
    lines += ["", "## Code SHA-256", ""]
    for item in code:
        item = Path(item)
        shown = item.relative_to(REPO) if REPO in item.parents else item
        lines.append(f"- `{shown}`: {sha256(item)}")
    if notes:
        lines += ["", "## Notes", "", notes]
    return lines
