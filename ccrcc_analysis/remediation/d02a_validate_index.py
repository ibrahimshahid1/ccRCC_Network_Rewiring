"""D02(a) step 1: index validity gates and estimator choice. PT, FAO, myeloid, survival and images are not read here.
    .venv/bin/python ccrcc_analysis/remediation/d02a_validate_index.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, outdir, upsert_claims, write_readme, ART, TCGA, CPTAC  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402

import nephron_index as NI  # noqa: E402

SEED = 20261105
OUT = outdir("d02a_nephron_index")
FRACTIONS = [0, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20, 0.30]
DRAWS = 1000


def validate(name, rng):
    cohort = NI.load_cohort(name)
    segments = NI.frozen_genes()
    genes = NI.all_frozen_genes()
    tt, nt, tl, nl = (cohort[k][genes] for k in ("tumor_tpm", "normal_tpm", "tumor_log", "normal_log"))
    I_t, I_n = NI.z_index(tl, genes), NI.z_index(nl, genes, reference=tl)
    auc = roc_auc_score(np.r_[np.zeros(len(I_t)), np.ones(len(I_n))], np.r_[I_t, I_n])
    normal, background = NI.anchors(tt, nt, genes)
    per_gene = pd.DataFrame(dict(cohort=name, gene=genes, normal_median_tpm=normal.values,
                                 tumor_median_tpm=tt.median(0).values, tumor_p95_tpm=tt.quantile(0.95).values,
                                 tumor_p05_tpm=tt.quantile(0.05).values))
    per_gene["normal_over_tumor_median"] = per_gene.normal_median_tpm / per_gene.tumor_median_tpm.clip(lower=0.01)
    pooled_ratio = float(nt.sum(1).median() / max(tt.sum(1).median(), 1e-6))

    # Sub-indices: do they share one source within tumors?
    sub = pd.DataFrame({segment: NI.z_index(tl, [g for g in members]) for segment, members in segments.items()})
    sub_corr = sub.corr(method="spearman")
    iu = np.triu_indices(len(sub_corr), 1)
    sub_mean = float(sub_corr.to_numpy()[iu].mean())
    sub_normal = pd.DataFrame({segment: NI.z_index(nl, list(members), reference=tl) for segment, members in segments.items()})

    # In-silico mixtures.
    low = I_t[I_t <= I_t.quantile(0.25)].index
    threshold = float(I_t.loc[low].quantile(0.95))
    Tlow, N = tt.loc[low].to_numpy(), nt.to_numpy()
    mean, sd = tl.mean(0).to_numpy(), tl.std(0).to_numpy() + 1e-9
    rows = []
    for fraction in FRACTIONS:
        i = rng.integers(0, len(Tlow), DRAWS)
        j = rng.integers(0, len(N), DRAWS)
        mixed = NI.mix(Tlow[i], N[j], fraction)
        index = ((np.log2(mixed + 1) - mean) / sd).mean(1)
        frame = pd.DataFrame(mixed, columns=genes)
        med = NI.f_hat_median(frame, normal, background).to_numpy()
        pool = NI.f_hat_pooled(frame, normal, background).to_numpy()
        rows.append(dict(cohort=name, true_f=fraction, detect_share=float((index > threshold).mean()),
                         index_mean=float(index.mean()), f_median_mean=float(med.mean()), f_median_rmse=float(np.sqrt(((med-fraction)**2).mean())),
                         f_pooled_mean=float(pool.mean()), f_pooled_rmse=float(np.sqrt(((pool-fraction)**2).mean())),
                         f_median_q10=float(np.quantile(med, .1)), f_median_q90=float(np.quantile(med, .9)),
                         f_pooled_q10=float(np.quantile(pool, .1)), f_pooled_q90=float(np.quantile(pool, .9))))
    mixtures = pd.DataFrame(rows)
    detected = mixtures[mixtures.detect_share >= 0.90].true_f
    f_det = float(detected.min()) if len(detected) else float("nan")
    gate = dict(cohort=name, tumors=len(I_t), normals=len(I_n), auc=float(auc), pooled_normal_over_tumor=pooled_ratio,
                G1_pass=bool(auc >= 0.98 and pooled_ratio >= 20), f_det=f_det,
                G2_pass=bool(np.isfinite(f_det) and f_det <= 0.05), subindex_mean_spearman=sub_mean, G3_pass=bool(sub_mean >= 0.2),
                index_median_tumor=float(I_t.median()), index_median_normal=float(I_n.median()),
                index_sd_tumor=float(I_t.std()), rmse_median_positive_f=float(mixtures[mixtures.true_f > 0].f_median_rmse.mean()),
                rmse_pooled_positive_f=float(mixtures[mixtures.true_f > 0].f_pooled_rmse.mean()))
    return gate, per_gene, mixtures, sub_corr.assign(cohort=name), pd.concat([I_t.rename("I_log")], axis=1), I_n.rename("I_log")


def main():
    rng = np.random.default_rng(SEED)
    gates, genes_table, mixtures, corr = [], [], [], []
    for name in ("TCGA", "CPTAC"):
        gate, per_gene, mix, sub_corr, I_t, I_n = validate(name, rng)
        gates.append(gate); genes_table.append(per_gene); mixtures.append(mix); corr.append(sub_corr)
    gates = pd.DataFrame(gates)
    gates.to_csv(OUT / "index_gates.csv", index=False)
    pd.concat(genes_table).to_csv(OUT / "index_per_gene_bulk.csv", index=False)
    pd.concat(mixtures).to_csv(OUT / "insilico_mixtures.csv", index=False)
    pd.concat(corr).to_csv(OUT / "subindex_spearman.csv")
    primary = "pooled" if gates.rmse_pooled_positive_f.mean() <= gates.rmse_median_positive_f.mean() else "median"
    (OUT / "estimator_choice.json").write_text(json.dumps(
        dict(primary=primary, rule="lower mean RMSE over positive known f in both cohorts, chosen before PT, outcomes or images were read",
             rmse=gates[["cohort", "rmse_median_positive_f", "rmse_pooled_positive_f"]].to_dict("records")), indent=2))
    print(gates.T.to_string())
    print(pd.concat(genes_table).round(2).to_string())
    print(pd.concat(mixtures).round(4).to_string())
    print(primary)


if __name__ == "__main__":
    main()
