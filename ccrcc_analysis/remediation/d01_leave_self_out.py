"""D01: patient-level per-gene rewiring under honest reference constructions.

Writes both the reproduced original estimator and the corrected ones, so the record has both.
    .venv/bin/python ccrcc_analysis/remediation/d01_leave_self_out.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, outdir, upsert_claims, write_readme  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import methodology as M  # noqa: E402
import scrna_panel_split as SPLIT  # noqa: E402
import sc_raw  # noqa: E402
import sc_reference as SR  # noqa: E402

SEED = 20261105
PANEL = 800
TOPK = 120
OUT = outdir("d01_scrna_reference")
SCRIPT = Path(__file__)
OUTPUT_TABLE = OUT / "d01_estimator_comparison.csv"


def load():
    npz = np.load(ART / "scrna_panel.npz", allow_pickle=True)
    genes = np.array([str(g) for g in npz["genes"][:PANEL]])
    Xm = npz["X_malignant"][:, :PANEL].astype(np.float64)
    Xn = npz["X_normal_pt"][:, :PANEL].astype(np.float64)
    Tm, Tn = npz["tech_malignant"], npz["tech_normal"]
    pm = np.array([str(p) for p in npz["patient_malignant"]])
    pn = np.array([str(p) for p in npz["patient_normal"]])
    X = np.vstack([Xn, Xm])
    T = np.vstack([Tn, Tm])
    Tt = np.column_stack([np.log1p(T[:, 0]), np.log1p(T[:, 1]), T[:, 2], T[:, 3]])
    Tt = (Tt - Tt.mean(0)) / (Tt.std(0) + 1e-9)
    T1 = np.column_stack([np.ones(len(Tt)), Tt])
    Xr = X - T1 @ np.linalg.lstsq(T1, X, rcond=None)[0]
    return genes, Xr[len(Xn):], Xr[:len(Xn)], pm, pn, Xr


def summarize(name, R_m, R_n, malig, norm, extra=None):
    p = SR.gene_tests(R_m, R_n)
    q = SR.bh(p)
    row = dict(estimator=name, genes=R_m.shape[1], rewired_q10=int((q <= 0.10).sum()),
               at_exact_floor=int((p <= 1 / 120 + 1e-12).sum()),
               distinct_p=int(len(np.unique(np.round(p, 10)))),
               mean_rewiring_malignant=float(R_m.mean()), mean_rewiring_normal=float(R_n.mean()),
               min_gene_p=float(p.min()), min_q=float(q.min()))
    # A unit-level shift in R moves every gene together, so remove it and retest gene-specific excess.
    adj_m = R_m / R_m.mean(axis=1, keepdims=True)
    adj_n = R_n / R_n.mean(axis=1, keepdims=True)
    q_adj = SR.bh(SR.gene_tests(adj_m, adj_n))
    row.update(rewired_q10_after_unit_shift_removed=int((q_adj <= 0.10).sum()),
               r_gene_mean_rewiring_malignant_vs_normal=float(np.corrcoef(R_m.mean(0), R_n.mean(0))[0, 1]),
               units_malignant_above_all_normal=int((R_m.mean(1) > R_n.mean(1).max()).sum()))
    row.update(extra or {})
    return row, p, q


def unit_table(name, R_m, R_n, malig, norm):
    rows = [dict(estimator=name, unit=u, group="malignant", mean_rewiring=float(R_m[i].mean()))
            for i, u in enumerate(malig)]
    rows += [dict(estimator=name, unit=u, group="normal", mean_rewiring=float(R_n[i].mean()))
             for i, u in enumerate(norm)]
    return rows


def planted_rewiring_power(Xm, pm, Xn, pn, skeleton, fractions, reps=20, rng=None):
    """Positive control: destroy all correlations of planted genes in malignant units only
    (shuffle within unit), then rerun the matched estimator and count planted genes recovered.
    This is the largest within-gene effect that keeps gene means and variances unchanged."""
    rows = []
    for fraction in fractions:
        k = int(round(fraction * Xm.shape[1]))
        for rep in range(reps):
            planted = rng.choice(Xm.shape[1], k, replace=False)
            Xs = Xm.copy()
            for p in np.unique(pm):
                idx = np.flatnonzero(pm == p)
                for gene in planted:
                    Xs[idx, gene] = Xs[rng.permutation(idx), gene]
            R_m, R_n, _, _ = SR.matched_rewiring(Xs, pm, Xn, pn, skeleton, rng)
            q = SR.bh(SR.gene_tests(R_m, R_n))
            called = q <= 0.10
            mask = np.zeros(Xm.shape[1], bool)
            mask[planted] = True
            rows.append(dict(planted_fraction=fraction, planted=k, rep=rep,
                             recovered=int((called & mask).sum()),
                             false_calls=int((called & ~mask).sum())))
    return pd.DataFrame(rows)


def depth_matched(genes, skeleton, rng, depth=750, reps=30):
    """V4: every cell thinned to `depth` UMI from raw counts, then the V3 design.
    Depth differs strongly between units (median 1405 to 13433 UMI), and residualizing on log UMI
    is linear only, so this removes depth as an explanation for the V3 gap."""
    annotation = sc_raw.load_annotations()
    keep = ((annotation.dataset == "ccRCC") & (annotation.anno == "Tumor")) | \
           ((annotation.dataset == "normal") & (annotation.anno == "PT-A"))
    counts, aligned, symbols = sc_raw.load_counts(annotation[keep].reset_index(drop=True))
    first = {}
    for i, symbol in enumerate(symbols):
        first.setdefault(symbol, i)
    columns = [first[g] for g in genes]
    ribo = sc_raw.ribosomal_mask(symbols)
    group = aligned.dataset.to_numpy()
    patient = aligned.patient.to_numpy().astype(str)
    stack_m, stack_n, counts_rep = [], [], []
    for _ in range(reps):
        thinned = sc_raw.thin_counts(counts, depth, rng)
        norm = sc_raw.cp10k(thinned)
        norm.data = np.log1p(norm.data)
        X = norm[:, columns].toarray()
        tech = np.column_stack([np.log1p(np.asarray((thinned > 0).sum(axis=1)).ravel()),
                                aligned.pct_MT.to_numpy(float),
                                np.asarray(norm[:, ribo].mean(axis=1)).ravel()])
        tech = (tech - tech.mean(0)) / (tech.std(0) + 1e-9)
        T1 = np.column_stack([np.ones(len(tech)), tech])
        Xr = X - T1 @ np.linalg.lstsq(T1, X, rcond=None)[0]
        is_m = group == "ccRCC"
        R_m, R_n, malig, norm_units = SR.matched_rewiring(Xr[is_m], patient[is_m], Xr[~is_m], patient[~is_m],
                                                          skeleton, rng)
        counts_rep.append(int((SR.bh(SR.gene_tests(R_m, R_n)) <= 0.10).sum()))
        stack_m.append(R_m)
        stack_n.append(R_n)
    return np.mean(stack_m, 0), np.mean(stack_n, 0), malig, norm_units, counts_rep


def main():
    genes, Xm, Xn, pm, pn, Xr = load()
    skeleton = M.build_skeleton(M.corr_matrix(Xr), TOPK)
    rng = np.random.default_rng(SEED)
    rows, units = [], []

    # V0: original estimator, reproducing the artifact.
    R_m0, R_n0, malig, norm = SR.rewiring_matrix(Xm, pm, Xn, pn, skeleton,
                                                 malignant_mode="self_inclusive",
                                                 normal_mode="self_inclusive")
    row0, p0, q0 = summarize("V0 self-inclusive reference (original code)", R_m0, R_n0, malig, norm)
    rows.append(row0)
    units += unit_table("V0", R_m0, R_n0, malig, norm)
    artifact = pd.read_csv(ART / "scrna_patient_level_genes.csv")
    reproduced = int(artifact.patient_level_rewired.sum())
    merged = artifact.set_index("gene").loc[genes]
    assert np.allclose(merged.patient_level_p.to_numpy(), p0), "V0 does not reproduce saved per-gene p"

    # V1: audit agent's variant: only normal donors leave themselves out.
    R_m1, R_n1, _, _ = SR.rewiring_matrix(Xm, pm, Xn, pn, skeleton, malignant_mode="self_inclusive",
                                          normal_mode="leave_self_out")
    row1, _, _ = summarize("V1 normal donors leave self out; malignant units use full pool", R_m1, R_n1, malig, norm)
    rows.append(row1)
    units += unit_table("V1", R_m1, R_n1, malig, norm)

    # V2: every unit excludes its own donor, including SS_2017 and SS_2022 malignant units.
    R_m2, R_n2, _, _ = SR.rewiring_matrix(Xm, pm, Xn, pn, skeleton)
    row2, p2, q2 = summarize("V2 every unit excludes own donor; unequal reference size", R_m2, R_n2, malig, norm)
    rows.append(row2)
    units += unit_table("V2", R_m2, R_n2, malig, norm)

    # V3: matched reference size and unit size, 50 resamples.
    reps = 50
    stack_m, stack_n, counts, floors = [], [], [], []
    for _ in range(reps):
        R_m, R_n, _, _ = SR.matched_rewiring(Xm, pm, Xn, pn, skeleton, rng)
        p = SR.gene_tests(R_m, R_n)
        counts.append(int((SR.bh(p) <= 0.10).sum()))
        floors.append(int((p <= 1 / 120 + 1e-12).sum()))
        stack_m.append(R_m)
        stack_n.append(R_n)
    R_m3, R_n3 = np.mean(stack_m, 0), np.mean(stack_n, 0)
    row3, p3, q3 = summarize(
        "V3 own donor excluded; reference 2 donors at 500 cells each; unit 190 cells; mean of 50 resamples",
        R_m3, R_n3, malig, norm,
        extra=dict(per_resample_rewired_median=float(np.median(counts)),
                   per_resample_rewired_max=int(np.max(counts)),
                   per_resample_floor_median=float(np.median(floors))))
    rows.append(row3)
    units += unit_table("V3", R_m3, R_n3, malig, norm)

    # V4: depth-matched by binomial thinning, then the V3 design.
    R_m4, R_n4, malig4, norm4, counts4 = depth_matched(genes, skeleton, rng)
    row4, p4, q4 = summarize(
        "V4 V3 design after thinning every cell to 750 UMI; mean of 30 resamples", R_m4, R_n4, malig4, norm4,
        extra=dict(per_resample_rewired_median=float(np.median(counts4)),
                   per_resample_rewired_max=int(np.max(counts4))))
    rows.append(row4)
    units += unit_table("V4", R_m4, R_n4, malig4, norm4)

    # Calibration of the count itself, using every possible assignment of 7 versus 3.
    partition_rows = []
    for name, (a, b) in {"V0": (R_m0, R_n0), "V2": (R_m2, R_n2), "V3": (R_m3, R_n3), "V4": (R_m4, R_n4)}.items():
        partition = SR.partition_null_counts(a, b)
        observed = int((SR.bh(SR.gene_tests(a, b)) <= 0.10).sum())
        partition_rows.append(dict(estimator=name, observed=observed,
                                   partitions=len(partition),
                                   partitions_with_at_least_observed=int((partition >= observed).sum()),
                                   median_count=float(np.median(partition)), max_count=int(partition.max())))
    pd.DataFrame(partition_rows).to_csv(OUT / "d01_partition_count_null.csv", index=False)

    # Positive control for V3.
    power = planted_rewiring_power(Xm, pm, Xn, pn, skeleton, [0.01, 0.05, 0.10, 0.25, 0.50], reps=10, rng=rng)
    power.to_csv(OUT / "d01_planted_power.csv", index=False)
    power_summary = power.groupby(["planted_fraction", "planted"]).agg(
        recovered_mean=("recovered", "mean"), false_calls_mean=("false_calls", "mean"),
        reps_any_recovered=("recovered", lambda s: int((s > 0).sum()))).reset_index()
    power_summary.to_csv(OUT / "d01_planted_power_summary.csv", index=False)

    # scrna_panel_split inherits the bug: reproduce, then correct.
    npz = np.load(ART / "scrna_panel.npz", allow_pickle=True)
    genes_all = np.array([str(g) for g in npz["genes"]])
    Xma, Xna = npz["X_malignant"].astype(np.float64), npz["X_normal_pt"].astype(np.float64)
    Xa, Ta = np.vstack([Xna, Xma]), np.vstack([npz["tech_normal"], npz["tech_malignant"]])
    Tt = np.column_stack([np.log1p(Ta[:, 0]), np.log1p(Ta[:, 1]), Ta[:, 2], Ta[:, 3]])
    Tt = (Tt - Tt.mean(0)) / (Tt.std(0) + 1e-9)
    Xra = SPLIT.residualize(Xa, Tt)
    Xn_r, Xm_r = Xra[:len(Xna)], Xra[len(Xna):]
    split_rng = np.random.default_rng(0)
    An, Am = SPLIT.half_mask(pn, split_rng), SPLIT.half_mask(pm, split_rng)
    sel_idx = np.argsort(-np.vstack([Xn_r[An], Xm_r[Am]]).var(0))[:800]
    naive_idx = np.argsort(-Xra.var(0))[:800]
    def corrected_fraction(Xn_s, Xm_s, pn_s, pm_s, idx):
        Xn_i, Xm_i = Xn_s[:, idx], Xm_s[:, idx]
        skel = M.build_skeleton(M.corr_matrix(np.vstack([Xn_i, Xm_i])), 120)
        a, b, _, _ = SR.rewiring_matrix(Xm_i, pm_s, Xn_i, pn_s, skel)
        return float((SR.bh(SR.gene_tests(a, b)) <= 0.10).mean())
    orig_naive = SPLIT.patient_rewired_fraction(Xn_r, Xm_r, pn, pm, naive_idx, reference_mode="self_inclusive")[0]
    orig_split = SPLIT.patient_rewired_fraction(Xn_r[~An], Xm_r[~Am], pn[~An], pm[~Am], sel_idx, reference_mode="self_inclusive")[0]
    lso_naive = corrected_fraction(Xn_r, Xm_r, pn, pm, naive_idx)
    lso_split = corrected_fraction(Xn_r[~An], Xm_r[~Am], pn[~An], pm[~Am], sel_idx)
    pd.DataFrame([dict(design="naive", original_fraction=orig_naive, leave_self_out_fraction=lso_naive),
                  dict(design="selection/inference split", original_fraction=orig_split,
                       leave_self_out_fraction=lso_split)]).to_csv(OUT / "d01_panel_split.csv", index=False)

    table = pd.DataFrame(rows)
    table.to_csv(OUTPUT_TABLE, index=False)
    pd.DataFrame(units).to_csv(OUT / "d01_unit_rewiring.csv", index=False)
    pd.DataFrame(dict(gene=genes, p_v0=p0, q_v0=q0, p_v2=p2, q_v2=q2, p_v3=p3, q_v3=q3, p_v4=p4, q_v4=q4,
                      mean_malig_v0=R_m0.mean(0), mean_norm_v0=R_n0.mean(0),
                      mean_malig_v3=R_m3.mean(0), mean_norm_v3=R_n3.mean(0))).to_csv(
        OUT / "d01_gene_level.csv", index=False)
    summary = dict(artifact_rewired=reproduced, table=rows, partition=partition_rows,
                   split=dict(orig_naive=orig_naive, orig_split=orig_split, lso_naive=lso_naive, lso_split=lso_split),
                   power=power_summary.to_dict("records"),
                   bh_floor_note="At 7 versus 3 the smallest exact p is 1/120; BH at 0.10 over 800 genes needs "
                                 "at least 67 genes at that floor before any gene is called.")
    (OUT / "d01_summary.json").write_text(json.dumps(summary, indent=2))
    write_readme(OUT, ".venv/bin/python ccrcc_analysis/remediation/d01_leave_self_out.py", SEED,
                 [ART / "scrna_panel.npz", ART / "scrna_patient_level_genes.csv"],
                 purpose="D01 before and after for the patient-level per-gene rewiring count.")

    unit = "patient/donor (7 malignant, 3 normal)"
    claims = [
        dict(claim_id="D01.v0.rewired_genes", description="Patient-level rewired genes, original self-inclusive reference",
             value=float(row0["rewired_q10"]), n=10, unit_of_analysis=unit, method="exact one-sided MWU, BH q<=0.10 over 800 genes",
             status="invalid", output_path=OUTPUT_TABLE, script=SCRIPT),
        dict(claim_id="D01.v1.rewired_genes", description="Rewired genes, normal donors leave self out, malignant units keep the full pool",
             value=float(row1["rewired_q10"]), n=10, unit_of_analysis=unit, method="exact one-sided MWU, BH q<=0.10 over 800 genes",
             status="descriptive", output_path=OUTPUT_TABLE, script=SCRIPT),
        dict(claim_id="D01.v2.rewired_genes", description="Rewired genes, every unit excludes its own donor",
             value=float(row2["rewired_q10"]), n=10, unit_of_analysis=unit, method="exact one-sided MWU, BH q<=0.10 over 800 genes",
             status="descriptive", output_path=OUTPUT_TABLE, script=SCRIPT),
        dict(claim_id="D01.v3.rewired_genes", description="Rewired genes, own donor excluded and matched reference and unit sizes, mean of 50 resamples",
             value=float(row3["rewired_q10"]), n=10, unit_of_analysis=unit, method="exact one-sided MWU, BH q<=0.10 over 800 genes",
             status="descriptive", output_path=OUTPUT_TABLE, script=SCRIPT),
        dict(claim_id="D01.v4.rewired_genes", description="Rewired genes, V3 design after thinning every cell to 750 UMI, mean of 30 resamples",
             value=float(row4["rewired_q10"]), n=10, unit_of_analysis=unit, method="exact one-sided MWU, BH q<=0.10 over 800 genes",
             status="descriptive", output_path=OUTPUT_TABLE, script=SCRIPT),
        dict(claim_id="D01.v0.rewired_after_unit_shift", description="V0 count after dividing each unit's R by its own mean over genes",
             value=float(row0["rewired_q10_after_unit_shift_removed"]), n=10, unit_of_analysis=unit, method="exact MWU on unit-normalized R, BH q<=0.10",
             status="descriptive", output_path=OUTPUT_TABLE, script=SCRIPT),
        dict(claim_id="D01.v3.rewired_after_unit_shift", description="V3 count after dividing each unit's R by its own mean over genes",
             value=float(row3["rewired_q10_after_unit_shift_removed"]), n=10, unit_of_analysis=unit, method="exact MWU on unit-normalized R, BH q<=0.10",
             status="descriptive", output_path=OUTPUT_TABLE, script=SCRIPT),
        dict(claim_id="D01.v4.rewired_after_unit_shift", description="V4 count after dividing each unit's R by its own mean over genes",
             value=float(row4["rewired_q10_after_unit_shift_removed"]), n=10, unit_of_analysis=unit, method="exact MWU on unit-normalized R, BH q<=0.10",
             status="descriptive", output_path=OUTPUT_TABLE, script=SCRIPT),
        dict(claim_id="D01.v4.mean_rewiring_malignant", description="Mean rewiring, malignant units, V4", value=row4["mean_rewiring_malignant"], n=7,
             unit_of_analysis=unit, method="sum |delta Fisher z| over skeleton", status="descriptive", output_path=OUTPUT_TABLE, script=SCRIPT),
        dict(claim_id="D01.v4.mean_rewiring_normal", description="Mean rewiring, normal units, V4", value=row4["mean_rewiring_normal"], n=3,
             unit_of_analysis=unit, method="sum |delta Fisher z| over skeleton", status="descriptive", output_path=OUTPUT_TABLE, script=SCRIPT),
        dict(claim_id="D01.v0.mean_rewiring_malignant", description="Mean rewiring, malignant units, V0", value=row0["mean_rewiring_malignant"], n=7,
             unit_of_analysis=unit, method="sum |delta Fisher z| over skeleton", status="invalid", output_path=OUTPUT_TABLE, script=SCRIPT),
        dict(claim_id="D01.v0.mean_rewiring_normal", description="Mean rewiring, normal units, V0", value=row0["mean_rewiring_normal"], n=3,
             unit_of_analysis=unit, method="sum |delta Fisher z| over skeleton", status="invalid", output_path=OUTPUT_TABLE, script=SCRIPT),
        dict(claim_id="D01.v3.mean_rewiring_malignant", description="Mean rewiring, malignant units, V3", value=row3["mean_rewiring_malignant"], n=7,
             unit_of_analysis=unit, method="sum |delta Fisher z| over skeleton", status="descriptive", output_path=OUTPUT_TABLE, script=SCRIPT),
        dict(claim_id="D01.v3.mean_rewiring_normal", description="Mean rewiring, normal units, V3", value=row3["mean_rewiring_normal"], n=3,
             unit_of_analysis=unit, method="sum |delta Fisher z| over skeleton", status="descriptive", output_path=OUTPUT_TABLE, script=SCRIPT),
        dict(claim_id="D01.split.naive.original", description="Panel-split rewired fraction, naive, original reference", value=orig_naive, n=10,
             unit_of_analysis=unit, method="scrna_panel_split.py", status="invalid", output_path=OUT / "d01_panel_split.csv", script=SCRIPT),
        dict(claim_id="D01.split.split.original", description="Panel-split rewired fraction, split, original reference", value=orig_split, n=10,
             unit_of_analysis=unit, method="scrna_panel_split.py", status="invalid", output_path=OUT / "d01_panel_split.csv", script=SCRIPT),
        dict(claim_id="D01.split.naive.lso", description="Panel-split rewired fraction, naive, leave-self-out", value=lso_naive, n=10,
             unit_of_analysis=unit, method="own donor excluded", status="descriptive", output_path=OUT / "d01_panel_split.csv", script=SCRIPT),
        dict(claim_id="D01.split.split.lso", description="Panel-split rewired fraction, split, leave-self-out", value=lso_split, n=10,
             unit_of_analysis=unit, method="own donor excluded", status="descriptive", output_path=OUT / "d01_panel_split.csv", script=SCRIPT),
    ]
    upsert_claims(claims)
    print(table.T.to_string())
    print(pd.DataFrame(partition_rows).to_string())
    print(power_summary.to_string())
    print(json.dumps(summary["split"], indent=1))
    print(pd.DataFrame(units).pivot(index=["group", "unit"], columns="estimator", values="mean_rewiring").round(2).to_string())


if __name__ == "__main__":
    main()
