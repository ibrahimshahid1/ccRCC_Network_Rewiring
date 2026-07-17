"""Tumor-to-myeloid ligand-receptor analysis for the PT-low state.

This is a focused, auditable intercellular-signaling analysis rather than a
black-box CellPhoneDB-style scan.  It asks one narrow question:

    Do PT-low malignant epithelial states show higher tumor-ligand /
    macrophage-receptor interaction potential in the same ccRCC patients?

The analysis uses the raw GSE159115 ccRCC annotations and 10x H5 matrices,
aggregates malignant-cell ligand expression and macrophage receptor expression
per patient, and tests associations with a malignant PT_identity_no_FBP1 score
using the patient as the unit (n=7).

Interpretation guardrail: a positive result is an intercellular-signaling
hypothesis, not proof that tumor cells recruit or polarize myeloid cells.
"""
from __future__ import annotations

import gzip
import re
import sys
from itertools import permutations
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SCRNA = ROOT / "ccrcc_data" / "scrna" / "GSE159115"
ART = HERE / "artifacts"
sys.path.insert(0, str(HERE))
import modules as mod  # noqa: E402

MIN_TUMOR_CELLS = 100
MIN_MACRO_CELLS = 30

# Focused tumor-ligand -> macrophage-receptor candidate panel. This is not an
# exhaustive LR database; it is a fixed panel of canonical myeloid-relevant
# cytokine/chemokine/checkpoint/ECM interactions that are easy to audit.
LR_PAIRS = [
    ("CCL2", "CCR2", "monocyte_chemotaxis"),
    ("CCL3", "CCR1", "myeloid_chemotaxis"),
    ("CCL3", "CCR5", "myeloid_chemotaxis"),
    ("CCL4", "CCR5", "myeloid_chemotaxis"),
    ("CCL5", "CCR5", "myeloid_tcell_chemotaxis"),
    ("CXCL1", "CXCR2", "neutrophil_myeloid_chemotaxis"),
    ("CXCL2", "CXCR2", "neutrophil_myeloid_chemotaxis"),
    ("CXCL3", "CXCR2", "neutrophil_myeloid_chemotaxis"),
    ("CXCL5", "CXCR2", "neutrophil_myeloid_chemotaxis"),
    ("CXCL8", "CXCR1", "neutrophil_myeloid_chemotaxis"),
    ("CXCL8", "CXCR2", "neutrophil_myeloid_chemotaxis"),
    ("CXCL9", "CXCR3", "ifn_chemotaxis"),
    ("CXCL10", "CXCR3", "ifn_chemotaxis"),
    ("CXCL11", "CXCR3", "ifn_chemotaxis"),
    ("CSF1", "CSF1R", "macrophage_survival"),
    ("IL34", "CSF1R", "macrophage_survival"),
    ("SPP1", "CD44", "osteopontin_matrix"),
    ("SPP1", "ITGAV", "osteopontin_matrix"),
    ("SPP1", "ITGB1", "osteopontin_matrix"),
    ("MIF", "CD74", "mif_inflammation"),
    ("MIF", "CXCR4", "mif_inflammation"),
    ("TGFB1", "TGFBR1", "tgfb_immunosuppression"),
    ("TGFB1", "TGFBR2", "tgfb_immunosuppression"),
    ("IL6", "IL6R", "il6_inflammation"),
    ("IL6", "IL6ST", "il6_inflammation"),
    ("IL1B", "IL1R1", "il1_inflammation"),
    ("TNF", "TNFRSF1A", "tnf_inflammation"),
    ("TNF", "TNFRSF1B", "tnf_inflammation"),
    ("VEGFA", "FLT1", "vegf_myeloid_endothelial"),
    ("VEGFA", "KDR", "vegf_myeloid_endothelial"),
    ("ANGPT2", "TEK", "angiopoietin"),
    ("CD47", "SIRPA", "phagocytosis_checkpoint"),
    ("CD274", "PDCD1", "checkpoint"),
    ("LGALS9", "HAVCR2", "checkpoint"),
    ("LGALS9", "CD44", "galectin_matrix"),
    ("NECTIN2", "TIGIT", "checkpoint"),
    ("PVR", "TIGIT", "checkpoint"),
    ("ICAM1", "ITGAL", "adhesion"),
    ("ICAM1", "ITGAM", "adhesion"),
    ("VCAM1", "ITGA4", "adhesion"),
    ("SEMA4D", "PLXNB1", "semaphorin"),
    ("SEMA4D", "CD72", "semaphorin"),
    ("C3", "C3AR1", "complement"),
    ("CALR", "LRP1", "phagocytosis"),
]


def read_10x_h5(path: Path):
    """Read a CellRanger v2 matrix as cells x genes."""
    with h5py.File(path, "r") as f:
        g = f[list(f.keys())[0]]
        mat = sp.csc_matrix(
            (g["data"][:], g["indices"][:], g["indptr"][:]),
            shape=tuple(g["shape"][:]),
        )
        barcodes = [b.decode() for b in g["barcodes"][:]]
        symbols = np.array([s.decode() for s in g["gene_names"][:]])
    return mat.T.tocsr(), barcodes, symbols


def sample_id(h5name: str) -> str:
    return h5name.split("_filtered")[0].split("_", 1)[1]


def zscore(v: pd.Series | np.ndarray) -> np.ndarray:
    x = np.asarray(v, float)
    return (x - np.nanmean(x)) / (np.nanstd(x) + 1e-9)


def bh(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, float)
    n = p.size
    order = np.argsort(p)
    q = np.minimum.accumulate((p[order] * n / (np.arange(n) + 1))[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out


def exact_perm_corr(x: np.ndarray, y: np.ndarray, alternative: str = "less"):
    """Exact permutation p-value for Pearson r by permuting x."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    if np.nanstd(x) < 1e-12 or np.nanstd(y) < 1e-12:
        return np.nan, np.nan
    obs = float(np.corrcoef(x, y)[0, 1])
    vals = []
    for perm in permutations(range(len(x))):
        vals.append(float(np.corrcoef(x[list(perm)], y)[0, 1]))
    vals = np.asarray(vals)
    if alternative == "less":
        p = (1 + np.sum(vals <= obs + 1e-12)) / (len(vals) + 1)
    elif alternative == "greater":
        p = (1 + np.sum(vals >= obs - 1e-12)) / (len(vals) + 1)
    else:
        p = (1 + np.sum(np.abs(vals) >= abs(obs) - 1e-12)) / (len(vals) + 1)
    return obs, float(p)


def partial_corr(x: np.ndarray, y: np.ndarray, covar: np.ndarray) -> float:
    """Descriptive partial Pearson r. No p-value; n=7 is too small."""
    X = np.column_stack([np.ones(len(covar)), np.asarray(covar, float)])
    rx = x - X @ np.linalg.lstsq(X, x, rcond=None)[0]
    ry = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    if np.nanstd(rx) < 1e-12 or np.nanstd(ry) < 1e-12:
        return np.nan
    return float(np.corrcoef(rx, ry)[0, 1])


def load_ccrcc_cells(wanted_genes: list[str]):
    """Load ccRCC tumor/macrophage cells for the wanted genes."""
    with gzip.open(SCRNA / "GSE159115_ccRCC_anno.csv.gz", "rt") as fh:
        anno = pd.read_csv(fh)
    anno = anno[anno["anno"].isin(["Tumor", "Macro", "Macro_MKI67"])].copy()

    want_meta = {}
    for _, r in anno.iterrows():
        cell_type = "tumor" if r["anno"] == "Tumor" else "macro"
        want_meta[r["cell"]] = {
            "cell_type": cell_type,
            "patient": r["patient"],
            "anno": r["anno"],
        }

    rows = []
    meta = []
    gene_order = None
    wanted_upper = {g.upper(): g for g in wanted_genes}
    selected_symbols = None

    for h5 in sorted((SCRNA / "h5").glob("*.h5")):
        sid = sample_id(h5.name)
        X, barcodes, symbols = read_10x_h5(h5)
        if gene_order is None:
            # Keep first occurrence for duplicated symbols, preserving requested names.
            gene_idx = {}
            for i, sym in enumerate(symbols):
                key = str(sym).upper()
                if key in wanted_upper and wanted_upper[key] not in gene_idx:
                    gene_idx[wanted_upper[key]] = i
            selected_symbols = [g for g in wanted_genes if g in gene_idx]
            selected_indices = [gene_idx[g] for g in selected_symbols]
            gene_order = selected_symbols

        keep_idx = []
        keep_meta = []
        for i, bc in enumerate(barcodes):
            cid = f"{sid}_{bc}"
            if cid in want_meta:
                keep_idx.append(i)
                keep_meta.append(want_meta[cid])
        if not keep_idx:
            continue

        lib = np.asarray(X[keep_idx].sum(axis=1)).ravel()
        lib[lib == 0] = 1.0
        sub = X[keep_idx][:, selected_indices].astype(np.float64)
        sub = sub.multiply(1e4 / lib[:, None]).tocsr()
        sub.data = np.log1p(sub.data)
        rows.append(sub)
        meta.extend(keep_meta)

    expr = sp.vstack(rows).toarray()
    meta = pd.DataFrame(meta)
    return pd.DataFrame(expr, columns=gene_order), meta, anno


def main() -> None:
    ART.mkdir(exist_ok=True)
    pt_genes = [g for g in mod.PT_IDENTITY if g != "FBP1"]
    ligands = sorted({l for l, _, _ in LR_PAIRS})
    receptors = sorted({r for _, r, _ in LR_PAIRS})
    wanted = sorted(set(pt_genes) | set(ligands) | set(receptors))

    expr, meta, anno_all = load_ccrcc_cells(wanted)
    measured = set(expr.columns)
    measured_pairs = [(l, r, fam) for l, r, fam in LR_PAIRS
                      if l in measured and r in measured]

    tumor_mask = meta["cell_type"].eq("tumor").to_numpy()
    macro_mask = meta["cell_type"].eq("macro").to_numpy()
    patients = sorted(set(meta.loc[tumor_mask, "patient"]) & set(meta.loc[macro_mask, "patient"]))

    # Require enough cells in both sender and receiver compartments.
    keep_patients = []
    for p in patients:
        nt = int(((meta["patient"] == p) & meta["cell_type"].eq("tumor")).sum())
        nm = int(((meta["patient"] == p) & meta["cell_type"].eq("macro")).sum())
        if nt >= MIN_TUMOR_CELLS and nm >= MIN_MACRO_CELLS:
            keep_patients.append(p)
    patients = keep_patients

    present_pt = [g for g in pt_genes if g in measured]
    if len(present_pt) < 3:
        raise RuntimeError("Too few PT genes measured for PT-state scoring")

    # Cell-level z-scored PT expression, then patient malignant pseudobulk.
    pt_cell = expr.loc[tumor_mask, present_pt].copy()
    pt_cell_z = (pt_cell - pt_cell.mean(axis=0)) / (pt_cell.std(axis=0) + 1e-9)
    tumor_meta = meta.loc[tumor_mask].reset_index(drop=True)
    pt_per_tumor_cell = pt_cell_z.mean(axis=1).to_numpy()

    patient_rows = []
    for p in patients:
        t_idx = np.where(tumor_mask & meta["patient"].eq(p).to_numpy())[0]
        m_idx = np.where(macro_mask & meta["patient"].eq(p).to_numpy())[0]
        total_patient_cells = int((anno_all["patient"] == p).sum())
        macro_patient_cells = int(anno_all[(anno_all["patient"] == p)
                                           & anno_all["anno"].isin(["Macro", "Macro_MKI67"])].shape[0])
        t_local = tumor_meta["patient"].eq(p).to_numpy()
        row = {
            "patient": p,
            "n_tumor": len(t_idx),
            "n_macro": len(m_idx),
            "macro_fraction_all_ccrcc_cells": macro_patient_cells / max(total_patient_cells, 1),
            "pt_identity_no_fbp1": float(pt_per_tumor_cell[t_local].mean()),
        }
        for g in sorted(set(ligands) & measured):
            vals = expr.iloc[t_idx][g]
            row[f"tumor_ligand_{g}"] = float(vals.mean())
            row[f"tumor_ligand_{g}_detect"] = float((vals > 0).mean())
        for g in sorted(set(receptors) & measured):
            vals = expr.iloc[m_idx][g]
            row[f"macro_receptor_{g}"] = float(vals.mean())
            row[f"macro_receptor_{g}_detect"] = float((vals > 0).mean())
        patient_rows.append(row)
    patient_df = pd.DataFrame(patient_rows).set_index("patient")

    pt = zscore(patient_df["pt_identity_no_fbp1"])
    macro_frac = zscore(patient_df["macro_fraction_all_ccrcc_cells"])

    pair_rows = []
    for ligand, receptor, family in measured_pairs:
        lig = zscore(patient_df[f"tumor_ligand_{ligand}"])
        rec = zscore(patient_df[f"macro_receptor_{receptor}"])
        # Positive values mean both sender ligand and receiver receptor are high
        # relative to the patient cohort. Negative PT correlation means PT-low.
        potential = (lig + rec) / 2.0
        r_pt, p_low = exact_perm_corr(pt, potential, alternative="less")
        r_pt_two, p_two = exact_perm_corr(pt, potential, alternative="two-sided")
        r_partial = partial_corr(pt, potential, macro_frac)
        lig_r, lig_p_low = exact_perm_corr(pt, lig, alternative="less")
        rec_r, rec_p_low = exact_perm_corr(pt, rec, alternative="less")
        pair_rows.append({
            "ligand": ligand,
            "receptor": receptor,
            "family": family,
            "n_patients": len(patients),
            "pt_corr_interaction": r_pt,
            "pt_low_perm_p": p_low,
            "pt_two_sided_perm_p": p_two,
            "pt_corr_interaction_adjust_macro_fraction_descriptive": r_partial,
            "pt_corr_tumor_ligand": lig_r,
            "pt_low_ligand_perm_p": lig_p_low,
            "pt_corr_macro_receptor": rec_r,
            "pt_low_receptor_perm_p": rec_p_low,
            "mean_tumor_ligand": patient_df[f"tumor_ligand_{ligand}"].mean(),
            "mean_macro_receptor": patient_df[f"macro_receptor_{receptor}"].mean(),
            "mean_tumor_ligand_detect": patient_df[f"tumor_ligand_{ligand}_detect"].mean(),
            "mean_macro_receptor_detect": patient_df[f"macro_receptor_{receptor}_detect"].mean(),
        })

    pairs = pd.DataFrame(pair_rows)
    pairs["expression_supported"] = (
        (pairs["mean_tumor_ligand_detect"] >= 0.05)
        & (pairs["mean_macro_receptor_detect"] >= 0.05)
    )
    pairs["pt_low_q"] = bh(pairs["pt_low_perm_p"].to_numpy())
    pairs["pt_low_ligand_q"] = bh(pairs["pt_low_ligand_perm_p"].to_numpy())
    pairs["pt_low_receptor_q"] = bh(pairs["pt_low_receptor_perm_p"].to_numpy())
    pairs = pairs.sort_values(["pt_low_perm_p", "pt_corr_interaction"])

    # A lightweight random-pair control: compare expression-supported curated
    # pairs with all expression-supported ligand x receptor combinations from
    # the same measured gene pool.
    all_rows = []
    for ligand in sorted(set(ligands) & measured):
        lig = zscore(patient_df[f"tumor_ligand_{ligand}"])
        lig_det = patient_df[f"tumor_ligand_{ligand}_detect"].mean()
        for receptor in sorted(set(receptors) & measured):
            rec = zscore(patient_df[f"macro_receptor_{receptor}"])
            rec_det = patient_df[f"macro_receptor_{receptor}_detect"].mean()
            potential = (lig + rec) / 2.0
            r = float(np.corrcoef(pt, potential)[0, 1])
            all_rows.append({
                "ligand": ligand,
                "receptor": receptor,
                "pt_corr": r,
                "expression_supported": (lig_det >= 0.05) and (rec_det >= 0.05),
            })
    all_combo = pd.DataFrame(all_rows)
    supported_pairs = pairs[pairs["expression_supported"]].copy()
    supported_combo = all_combo[all_combo["expression_supported"]].copy()
    obs_mean = float((-supported_pairs["pt_corr_interaction"]).mean())
    obs_best = float((-supported_pairs["pt_corr_interaction"]).max())
    rng = np.random.default_rng(0)
    random_means = []
    random_bests = []
    combo_strength = (-supported_combo["pt_corr"]).to_numpy()
    for _ in range(10000):
        idx = rng.choice(len(combo_strength), size=len(supported_pairs), replace=False)
        vals = combo_strength[idx]
        random_means.append(float(vals.mean()))
        random_bests.append(float(vals.max()))
    random_means = np.asarray(random_means)
    random_bests = np.asarray(random_bests)
    random_mean_p = (1 + np.sum(random_means >= obs_mean - 1e-12)) / (len(random_means) + 1)
    random_best_p = (1 + np.sum(random_bests >= obs_best - 1e-12)) / (len(random_bests) + 1)

    # Family-level summaries.
    fam = supported_pairs.groupby("family").agg(
        n_pairs=("pt_corr_interaction", "size"),
        mean_pt_low_strength=("pt_corr_interaction", lambda x: float((-x).mean())),
        best_pair_p=("pt_low_perm_p", "min"),
    ).sort_values(["best_pair_p", "mean_pt_low_strength"], ascending=[True, False])

    report = [
        "# Tumor-to-myeloid ligand-receptor analysis (GSE159115 ccRCC)",
        "",
        "Question: does the PT-low malignant state show higher tumor-ligand / "
        "macrophage-receptor interaction potential in the same patients?",
        "",
        "Design guardrails:",
        f"- Sender = malignant Tumor cells; receiver = Macro + Macro_MKI67 cells.",
        f"- Unit = patient; included patients require >= {MIN_TUMOR_CELLS} tumor and "
        f">= {MIN_MACRO_CELLS} macrophage cells.",
        "- PT state = malignant-cell PT_identity_no_FBP1 score.",
        "- Interaction potential = mean of z-scored tumor ligand and z-scored macrophage receptor.",
        "- Negative PT correlation means the interaction is higher at the PT-low pole.",
        "- Exact p-values permute the patient PT scores across the seven patient-level interaction scores.",
        "",
        f"Included patients: {', '.join(patients)} (n={len(patients)}).",
        f"Measured LR pairs: {len(pairs)}/{len(LR_PAIRS)} fixed candidate pairs; "
        f"{len(supported_pairs)} have >=5% detection on both sides.",
        f"PT vs macrophage fraction among annotated ccRCC cells: "
        f"r={np.corrcoef(pt, macro_frac)[0,1]:+.3f}.",
        "",
        "## A. Patient-level state summary",
        "| patient | n tumor | n macrophage | macro fraction | PT score |",
        "|---|--:|--:|--:|--:|",
    ]
    for p, row in patient_df.iterrows():
        report.append(f"| {p} | {int(row['n_tumor'])} | {int(row['n_macro'])} "
                      f"| {row['macro_fraction_all_ccrcc_cells']:.3f} "
                      f"| {row['pt_identity_no_fbp1']:+.3f} |")

    report += [
        "",
        "## B. Top expression-supported PT-low ligand-receptor candidates",
        "| ligand | receptor | family | r(PT, LR) | p_low | q_low | r adj macro-frac | "
        "ligand detect | receptor detect |",
        "|---|---|---|--:|--:|--:|--:|--:|--:|",
    ]
    for _, x in supported_pairs.head(15).iterrows():
        report.append(
            f"| {x['ligand']} | {x['receptor']} | {x['family']} "
            f"| {x['pt_corr_interaction']:+.3f} | {x['pt_low_perm_p']:.3f} "
            f"| {x['pt_low_q']:.3f} "
            f"| {x['pt_corr_interaction_adjust_macro_fraction_descriptive']:+.3f} "
            f"| {x['mean_tumor_ligand_detect']:.2f} "
            f"| {x['mean_macro_receptor_detect']:.2f} |"
        )

    report += [
        "",
        "Low-detection pairs are excluded from the main table even if their correlation "
        "is large; this mainly removes receptor-near-absent chemokine pairs such as "
        "CXCR2/CXCR1 in macrophages.",
        "",
        "## C. Family-level signal",
        "| family | pairs | mean PT-low strength (-r) | best p_low |",
        "|---|--:|--:|--:|",
    ]
    for family, x in fam.iterrows():
        report.append(f"| {family} | {int(x['n_pairs'])} "
                      f"| {x['mean_pt_low_strength']:+.3f} | {x['best_pair_p']:.3f} |")

    report += [
        "",
        "## D. Random-pair control",
        f"- Expression-supported curated-pair mean PT-low strength (-r): {obs_mean:+.3f}.",
        f"- Expression-supported curated-pair best PT-low strength (-r): {obs_best:+.3f}.",
        f"- Random expression-supported ligand/receptor combinations from the same "
        f"measured gene pool, same number of pairs: mean-strength empirical p={random_mean_p:.3f}; "
        f"best-pair empirical p={random_best_p:.3f}.",
        "",
        "## Interpretation",
    ]
    sig = supported_pairs[supported_pairs["pt_low_q"] <= 0.10]
    if len(sig):
        report.append(
            f"- {len(sig)} candidate pairs pass BH q<=0.10 for higher interaction "
            "potential at the PT-low pole."
        )
    else:
        report.append(
            "- No individual pair passes BH q<=0.10. Treat top pairs and families as "
            "hypothesis-generating."
        )
    report.append(
        "- Because receptor expression is computed within macrophages, the LR score is "
        "not merely a bulk myeloid-fraction score; however, n=7 makes macro-fraction "
        "adjustment descriptive only."
    )
    report.append(
        "- A positive result here supports a tumor-myeloid signaling hypothesis for the "
        "replicated PT-low/myeloid bulk pole. It does not prove recruitment, direction, "
        "or treatment response."
    )

    pairs.to_csv(ART / "ligand_receptor_pt_myeloid_pairs.csv", index=False)
    patient_df.to_csv(ART / "ligand_receptor_pt_myeloid_patient_scores.csv")
    (ART / "ligand_receptor_pt_myeloid_report.md").write_text("\n".join(report) + "\n")
    print("\n".join(report))
    print(f"\n[wrote] {ART/'ligand_receptor_pt_myeloid_report.md'}")
    print(f"[wrote] {ART/'ligand_receptor_pt_myeloid_pairs.csv'}")
    print(f"[wrote] {ART/'ligand_receptor_pt_myeloid_patient_scores.csv'}")


if __name__ == "__main__":
    main()
