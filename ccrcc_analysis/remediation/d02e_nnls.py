"""D02(e): NNLS deconvolution with held-out-donor validation, reference excludes PT score genes.
    .venv/bin/python ccrcc_analysis/remediation/d02e_nnls.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, outdir, upsert_claims, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from scipy.optimize import nnls  # noqa: E402

import modules as mod  # noqa: E402
import nephron_index as NI  # noqa: E402

OUT = outdir("d02e_nnls")
SCRIPT = Path(__file__)
TABLE = OUT_ROOT / "d02_scrna_tables" / "pseudobulk_cp10k.npz"
META = OUT_ROOT / "d02_scrna_tables" / "pseudobulk_meta.csv"
COMPARTMENTS = {
    "malignant": [("ccRCC", "Tumor")],
    "benign_pt": [("normal", a) for a in ("PT-A", "PT-B", "PT-C")],
    "nonpt_nephron": [("normal", a) for a in ("TAL", "DCT", "CNT", "PC", "IC-A", "IC-B", "IC-PC", "tAL", "DL", "Podo")],
    "myeloid": [("ccRCC", a) for a in ("Macro", "Macro_MKI67", "Mast")] + [("normal", a) for a in ("Macro", "Mono")],
    "lymphoid": [("ccRCC", a) for a in ("Tcell", "Tcell_CD8", "Bcell", "Plasma")] + [("normal", a) for a in ("Tcell", "NKcell", "Bcell")],
    "endothelial": [("ccRCC", a) for a in ("Endo_ACKR1", "Endo_PLVAP")] + [("normal", a) for a in ("AVR", "AEA-DVR", "GC")],
    "stromal": [("ccRCC", a) for a in ("Peri", "vSMC")] + [("normal", a) for a in ("Peri", "vSMC", "Mesangial")],
}
NAMES = list(COMPARTMENTS)
EXCLUDE = set(mod.PT_IDENTITY)
MARKERS = 30
TRUTHS = [0.0, 0.01, 0.02, 0.05, 0.10, 0.20, 0.30]


def load():
    data = np.load(TABLE, allow_pickle=True)
    genes = np.array([str(g) for g in data["genes"]])
    means = data["mean_cp10k"]
    meta = pd.read_csv(META).set_index("group").loc[[str(g) for g in data["groups"]]].reset_index()
    keep = ~pd.Series(genes).duplicated().to_numpy()
    return genes[keep], means[:, keep], meta


def compartment_profiles(means, meta, excluded=(), min_cells=10):
    """Donor-balanced profiles. `excluded` lists (dataset, patient) pairs held out of the reference."""
    profiles = {}
    excluded = set(excluded)
    for name, members in COMPARTMENTS.items():
        donors = []
        for (dataset, patient), part in meta.groupby(["dataset", "patient"]):
            if (dataset, patient) in excluded:
                continue
            rows = part[np.array([(dataset, a) in members for a in part.anno]) & (part.cells >= min_cells).to_numpy()]
            if len(rows):
                donors.append(np.average(means[rows.index], axis=0, weights=rows.cells.to_numpy(float)))
        profiles[name] = np.mean(donors, axis=0)
    return np.column_stack([profiles[name] for name in NAMES])


def choose_markers(reference, genes, available):
    usable = np.isin(genes, list(available)) & ~np.isin(genes, list(EXCLUDE))
    chosen = []
    for k in range(reference.shape[1]):
        others = np.delete(reference, k, axis=1).max(axis=1)
        ratio = (reference[:, k] + 0.05) / (others + 0.05)
        candidates = np.flatnonzero(usable & (reference[:, k] >= 1.0) & (ratio >= 3.0))
        chosen.extend(candidates[np.argsort(-ratio[candidates])][:MARKERS].tolist())
    return np.array(sorted(set(chosen)))


def solve(signature, profile):
    scale = signature.mean(axis=1, keepdims=True) + 1e-3
    weights, _ = nnls(signature / scale, profile / scale.ravel())
    total = weights.sum()
    return weights / total if total > 0 else weights


def pseudobulk(means, meta, dataset, patient, types=None, predicate=None):
    part = meta[(meta.dataset == dataset) & (meta.patient == patient)]
    if types is not None:
        part = part[part.anno.isin(types)]
    if len(part) == 0:
        return None, None
    return np.average(means[part.index], axis=0, weights=part.cells.to_numpy(float)), part


def validate(genes, means, meta, available):
    rows = []
    tumors = sorted(meta[meta.dataset == "ccRCC"].patient.unique())
    normals = sorted(meta[meta.dataset == "normal"].patient.unique())
    nephron_types = [a for _, a in COMPARTMENTS["benign_pt"] + COMPARTMENTS["nonpt_nephron"]]
    for tumor in tumors:
        for normal in normals:
            excluded = {("ccRCC", tumor), ("normal", tumor), ("ccRCC", normal), ("normal", normal)}
            remaining_normal_pt = meta[(meta.dataset == "normal") & (~meta.patient.isin([tumor, normal])) & (meta.anno == "PT-A") & (meta.cells >= 100)]
            if len(remaining_normal_pt) == 0:
                continue
            reference = compartment_profiles(means, meta, excluded)
            markers = choose_markers(reference, genes, available)
            tumor_bulk, tumor_part = pseudobulk(means, meta, "ccRCC", tumor)
            benign_bulk, benign_part = pseudobulk(means, meta, "normal", normal, types=nephron_types)
            if tumor_bulk is None or benign_bulk is None:
                continue
            pt_share = benign_part[benign_part.anno.isin(["PT-A", "PT-B", "PT-C"])].cells.sum() / benign_part.cells.sum()
            malignant_share = tumor_part[tumor_part.anno == "Tumor"].cells.sum() / tumor_part.cells.sum()
            for truth in TRUTHS:
                mixed = truth * benign_bulk + (1 - truth) * tumor_bulk
                weights = solve(reference[markers], mixed[markers])
                rows.append(dict(tumor=tumor, normal=normal, truth_benign=truth, truth_benign_pt=truth * pt_share,
                                 truth_malignant=(1 - truth) * malignant_share, markers=len(markers),
                                 **{f"est_{n}": float(w) for n, w in zip(NAMES, weights)}))
    return pd.DataFrame(rows)


def apply_bulk(reference, markers, genes, tpm):
    marker_genes = genes[markers]
    rows = {}
    bulk = tpm[marker_genes].to_numpy(float)
    for sample, values in zip(tpm.index, bulk):
        rows[sample] = solve(reference[markers], values)
    return pd.DataFrame.from_dict(rows, orient="index", columns=NAMES)


def main():
    genes, means, meta = load()
    tcga, cptac = NI.load_cohort("TCGA"), NI.load_cohort("CPTAC")
    available = set(tcga["tumor_tpm"].columns) & set(cptac["tumor_tpm"].columns)
    validation = validate(genes, means, meta, available)
    validation.to_csv(OUT / "heldout_donor_validation.csv", index=False)
    v = validation.assign(benign_est=validation.est_benign_pt + validation.est_nonpt_nephron)
    metrics = dict(pairs=int(v.groupby(["tumor", "normal"]).ngroups),
                   benign_pt_mae=float((v.est_benign_pt - v.truth_benign_pt).abs().mean()),
                   benign_pt_spearman=float(stats.spearmanr(v.est_benign_pt, v.truth_benign_pt).statistic),
                   benign_total_mae=float((v.benign_est - v.truth_benign).abs().mean()),
                   benign_total_spearman=float(stats.spearmanr(v.benign_est, v.truth_benign).statistic),
                   malignant_mae=float((v.est_malignant - v.truth_malignant).abs().mean()),
                   benign_est_at_zero_mean=float(v[v.truth_benign == 0].benign_est.mean()),
                   benign_pt_est_at_zero_mean=float(v[v.truth_benign == 0].est_benign_pt.mean()))
    metrics["validation_gate_pass"] = bool(metrics["benign_pt_mae"] <= 0.05 and metrics["benign_pt_spearman"] >= 0.8)
    per_truth = v.groupby("truth_benign").agg(est_benign_pt=("est_benign_pt", "mean"), truth_benign_pt=("truth_benign_pt", "mean"),
                                              est_benign_total=("benign_est", "mean"), est_malignant=("est_malignant", "mean"),
                                              truth_malignant=("truth_malignant", "mean"))
    per_truth.to_csv(OUT / "heldout_by_truth.csv")

    reference = compartment_profiles(means, meta)
    markers = choose_markers(reference, genes, available)
    pd.DataFrame(reference[markers], index=genes[markers], columns=NAMES).to_csv(OUT / "signature_matrix.csv")
    bulk_rows, estimates = [], {}
    for cohort in (tcga, cptac):
        name = cohort["name"]
        normal_est = apply_bulk(reference, markers, genes, cohort["normal_tpm"])
        tumor_est = apply_bulk(reference, markers, genes, cohort["tumor_tpm"])
        normal_est.to_csv(OUT / f"nnls_normals_{name}.csv")
        tumor_est.to_csv(OUT / f"nnls_tumors_{name}.csv")
        estimates[name] = tumor_est
        bulk_rows.append(dict(cohort=name, normals=len(normal_est),
                              normal_benign_nephron_mean=float((normal_est.benign_pt + normal_est.nonpt_nephron).mean()),
                              normal_malignant_mean=float(normal_est.malignant.mean()),
                              normal_benign_pt_mean=float(normal_est.benign_pt.mean()),
                              tumor_malignant_mean=float(tumor_est.malignant.mean()), tumor_benign_pt_mean=float(tumor_est.benign_pt.mean()),
                              tumor_benign_pt_p90=float(tumor_est.benign_pt.quantile(.9)),
                              tumor_nonpt_nephron_mean=float(tumor_est.nonpt_nephron.mean()),
                              tumor_nonpt_nephron_p90=float(tumor_est.nonpt_nephron.quantile(.9))))
    bulk = pd.DataFrame(bulk_rows)
    bulk["bulk_gate_pass"] = (bulk.normal_benign_nephron_mean >= 0.5) & (bulk.normal_malignant_mean <= 0.2)
    bulk.to_csv(OUT / "bulk_gate.csv", index=False)

    # Descriptive relations, used only if the gates pass.
    relation_rows = []
    for name, est in estimates.items():
        t = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / f"tumor_table_{name}.csv", index_col=0)
        j = t.drop(columns=["myeloid"]).join(est, how="inner")
        for x, y in (("benign_pt", "pt"), ("benign_pt", "f_cons"), ("nonpt_nephron", "f_cons"), ("nonpt_nephron", "I_log"), ("nonpt_nephron", "pt"), ("malignant", "pt")):
            if y not in j:
                continue
            relation_rows.append(dict(cohort=name, x=x, y=y, n=len(j), spearman=float(stats.spearmanr(j[x], j[y]).statistic)))
    relations = pd.DataFrame(relation_rows)
    relations.to_csv(OUT / "nnls_relations.csv", index=False)
    metrics["all_gates_pass"] = bool(metrics["validation_gate_pass"] and bulk.bulk_gate_pass.all())
    (OUT / "nnls_gates.json").write_text(json.dumps(metrics, indent=1))
    write_readme(OUT, ".venv/bin/python ccrcc_analysis/remediation/d02e_nnls.py", "none (deterministic)", [TABLE, META],
                 purpose="NNLS with marker genes from GSE159115, excluding the 11 PT genes. Held-out-donor pseudobulk validation and bulk gates.",
                 notes="Platform note: the reference is 10x 3-prime CP10K; TCGA and CPTAC are length-normalized short-read TPM. No per-gene platform correction was fit.")
    pd.set_option("display.width", 200)
    print(json.dumps(metrics, indent=1))
    print(per_truth.round(3).to_string())
    print(bulk.round(3).T.to_string())
    print(relations.round(3).to_string())


if __name__ == "__main__":
    main()
