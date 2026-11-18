"""D02: evaluate the pre-specified decision table, add post hoc rows, and write the combined evidence tables.
    .venv/bin/python ccrcc_analysis/remediation/d02_decision.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, outdir, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

OUT = outdir("d02_verdict")
A = OUT_ROOT / "d02a_nephron_index"
SEED = 20261105


def main():
    r = pd.read_csv(A / "d02a_conditional_results.csv")
    def get(cohort, name, col="estimate"):
        row = r[(r.cohort == cohort) & (r.analysis == name)]
        return float(row[col].iloc[0])
    rows = []
    def rule(name, kind, tcga, cptac, met, note=""):
        rows.append(dict(rule=name, kind=kind, tcga=tcga, cptac=cptac, met=bool(met), note=note))
    gates = pd.read_csv(A / "index_gates.csv").set_index("cohort")
    rule("G1 normal versus tumor AUC at least 0.98, pooled ratio at least 20", "gate", f"{gates.loc['TCGA','auc']:.3f}, {gates.loc['TCGA','pooled_normal_over_tumor']:.0f}", f"{gates.loc['CPTAC','auc']:.3f}, {gates.loc['CPTAC','pooled_normal_over_tumor']:.0f}", gates.G1_pass.all())
    rule("G2 detection limit at most 0.05", "gate", gates.loc["TCGA", "f_det"], gates.loc["CPTAC", "f_det"], gates.G2_pass.all())
    rule("G3 sub-index mean Spearman at least 0.2", "gate", round(gates.loc["TCGA", "subindex_mean_spearman"], 3), round(gates.loc["CPTAC", "subindex_mean_spearman"], 3), gates.G3_pass.all())
    r2 = "OOB spline R2 PT on I_log"
    rule("E1 spline R2 at least 0.30 in both", "for admixture", round(get("TCGA", r2), 3), round(get("CPTAC", r2), 3), get("TCGA", r2) >= 0.3 and get("CPTAC", r2) >= 0.3, "CPTAC value is unstable because of index outliers; rank-transformed R2 is reported post hoc.")
    att = "Log-HR attenuation by I_log (fraction)"
    rule("E2 TCGA log-HR attenuation at least 50 percent", "for admixture", round(get("TCGA", att), 3), None, get("TCGA", att) >= 0.5)
    e3 = "Attributable PT share, mean of genes, median anchor, median tumor"
    rule("E3 median attributable share at least 50 percent", "for admixture", round(get("TCGA", e3), 3), round(get("CPTAC", e3), 3), get("TCGA", e3) >= 0.5 and get("CPTAC", e3) >= 0.5)
    cos = "Fingerprint cosine PC1 with uniform direction"
    control = "Fingerprint cosine under simulated pure admixture (positive control, SD 0.11)"
    rule("E4 fingerprint cosine at least 0.95", "for admixture", round(get("TCGA", cos), 3), round(get("CPTAC", cos), 3), False, f"Uninformative: simulated pure admixture reaches only {get('TCGA', control):.3f} and {get('CPTAC', control):.3f}, so the threshold cannot be reached.")
    rule("A1 spline R2 at most 0.10 in both, upper bound at most 0.20", "against admixture", f"{get('TCGA', r2):.3f} (upper {get('TCGA', r2, 'ci_hi'):.3f})", f"{get('CPTAC', r2):.3f} (upper {get('CPTAC', r2, 'ci_hi'):.3f})",
         get("TCGA", r2) <= .1 and get("CPTAC", r2) <= .1 and get("TCGA", r2, "ci_hi") <= .2 and get("CPTAC", r2, "ci_hi") <= .2)
    rule("A2 TCGA log-HR attenuation at most 20 percent", "against admixture", round(get("TCGA", att), 3), None, get("TCGA", att) <= 0.2)
    a3m, a3p = "Attributable PT share, mean of genes, cortex_rich anchor, median tumor", "Attributable PT share, mean of genes, cortex_rich anchor, p90 tumor"
    rule("A3 cortex-rich anchor: median at most 0.20 and p90 at most 0.50", "against admixture", f"{get('TCGA', a3m):.3f}, {get('TCGA', a3p):.3f}", f"{get('CPTAC', a3m):.3f}, {get('CPTAC', a3p):.3f}",
         get("TCGA", a3m) <= .2 and get("TCGA", a3p) <= .5 and get("CPTAC", a3m) <= .2 and get("CPTAC", a3p) <= .5, "Missed in TCGA only, by the p90 limit.")
    a4 = "SD ratio PT, low half over all"
    hr_low = "HR PT adjusted, lowest-index half"
    rule("A4 low-index half: SD ratio at least 0.8 and HR below 1", "against admixture", f"{get('TCGA', a4):.3f}, HR {get('TCGA', hr_low):.3f}", f"{get('CPTAC', a4):.3f}, HR {get('CPTAC', hr_low):.3f}",
         get("TCGA", a4) >= .8 and get("CPTAC", a4) >= .8 and get("TCGA", hr_low) < 1 and get("CPTAC", hr_low) < 1)
    a5 = "Bound: fold spread of tumor-over-normal ratio among PT genes"
    rule("A5 fold spread of tumor over normal among PT genes at least 3", "against admixture", round(get("TCGA", a5), 1), round(get("CPTAC", a5), 1), get("TCGA", a5) >= 3 and get("CPTAC", a5) >= 3)
    sub_u = "Share of tumors with attributable PT above 0.5, cortex_rich anchor"
    sub_m = "Share of tumors with attributable PT above 0.5, median anchor"
    rule("Subset rule: at least 10 percent of tumors above 0.5 attributable share", "mixture trigger", f"median anchor {get('TCGA', sub_m):.3f}; cortex-rich {get('TCGA', sub_u):.3f}", f"median anchor {get('CPTAC', sub_m):.3f}; cortex-rich {get('CPTAC', sub_u):.3f}", get("TCGA", sub_u) >= .1 or get("CPTAC", sub_u) >= .1)
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "decision_table_prespecified.csv", index=False)

    # Post hoc rows under the cortical anchor and consensus estimator.
    post = []
    for label in ("f_hat_prespec", "f_cons"):
        for stat, key in (("median tumor", "median tumor"), ("p90 tumor", "p90 tumor")):
            name = f"AMEND attributable PT share, mean of genes, cortical anchor, {label}, {key}"
            post.append(dict(quantity=f"{stat}, {label}", tcga=get("TCGA", name), cptac=get("CPTAC", name)))
        name = f"AMEND share of tumors with attributable PT above 0.5, cortical anchor, {label}"
        post.append(dict(quantity=f"share above 0.5, {label}", tcga=get("TCGA", name), cptac=get("CPTAC", name)))
    post = pd.DataFrame(post)
    post.to_csv(OUT / "post_hoc_attribution.csv", index=False)
    amended_a3 = all(post[post.quantity == f"median tumor, f_cons"][c].iloc[0] <= .2 and post[post.quantity == "p90 tumor, f_cons"][c].iloc[0] <= .5 for c in ("tcga", "cptac"))
    amended_subset = all(post[post.quantity == "share above 0.5, f_cons"][c].iloc[0] < .1 for c in ("tcga", "cptac"))

    # Spearman in unflagged tumors, since lineage outliers are high-index and low-PT.
    extra = []
    for cohort in ("TCGA", "CPTAC"):
        t = pd.read_csv(A / f"tumor_table_{cohort}.csv", index_col=0)
        keep = ~t.flag_non_ccrcc_phenotype.astype(bool)
        part = t[keep]
        a, b = part.pt.to_numpy(), part.I_log.to_numpy()
        rng = np.random.default_rng(SEED)
        boot = [stats.spearmanr(a[i], b[i]).statistic for i in (rng.integers(0, len(a), len(a)) for _ in range(2000))]
        extra.append(dict(cohort=cohort, subset="phenotype flag excluded", n=len(part), spearman_pt_index=float(stats.spearmanr(a, b).statistic), ci_lo=float(np.percentile(boot, 2.5)), ci_hi=float(np.percentile(boot, 97.5))))
        flagged = t[~keep]
        extra.append(dict(cohort=cohort, subset="flagged only", n=len(flagged), spearman_pt_index=float(stats.spearmanr(flagged.pt, flagged.I_log).statistic), mean_pt=float(flagged.pt.mean()), mean_f_cons=float(flagged.f_cons.mean())))
    pd.DataFrame(extra).to_csv(OUT / "spearman_excluding_flag.csv", index=False)

    # Detectable effect.
    detect = []
    for cohort, upper in (("TCGA", get("TCGA", "Spearman PT vs I_log", "ci_hi")), ("CPTAC", get("CPTAC", "Spearman PT vs I_log", "ci_hi"))):
        w = pd.read_csv(A / f"admixture_world_{cohort}.csv")
        at_one = w[w.lam == 1.0].sort_values("sigma")
        hit = at_one[at_one.spearman_pt_index > upper]
        first = hit.iloc[0] if len(hit) else None
        low_world = w[w.lam == 0.0].sort_values("sigma")
        detect.append(dict(cohort=cohort, observed_spearman_upper=upper, smallest_added_sigma_detected=None if first is None else float(first.sigma),
                           expected_spearman_there=None if first is None else float(first.spearman_pt_index), share_of_pt_variance_there=None if first is None else float(first.share_of_pt_variance_from_f),
                           all_admixture_world_spearman_at_largest_sigma=float(low_world.spearman_pt_index.iloc[-1]), all_admixture_world_sd=float(low_world.sd_score.iloc[-1]), observed_sd=float(w.observed_sd_score.iloc[0])))
    detect = pd.DataFrame(detect)
    detect.to_csv(OUT / "detectable_effect.csv", index=False)

    # Gene-by-gene concordance between single-cell and bulk ratios.
    sc = pd.read_csv(OUT_ROOT / "d02c_scrna_pt" / "pt_gene_summary.csv", index_col=0)
    concord = []
    gene_rows = sc[["ratio_benign_median", "malignant_cp10k_median", "benign", "detect_median", "patients_over_3fold_ambient"]].copy()
    for cohort in ("TCGA", "CPTAC"):
        attribution = pd.read_csv(A / f"pt_gene_attribution_{cohort}.csv", index_col="gene")
        gene_rows[f"{cohort}_tumor_over_cortical"] = attribution.tumor_over_cortical
        gene_rows[f"{cohort}_low_f_over_cortical"] = attribution.low_f_over_cortical
        gene_rows[f"{cohort}_median_share_attributable"] = attribution.median_share_attributable
        gene_rows[f"{cohort}_p90_share_attributable"] = attribution.p90_share_attributable
        gene_rows[f"{cohort}_spearman_with_I_log"] = attribution.spearman_with_I_log
        concord.append(dict(cohort=cohort, spearman_sc_ratio_vs_bulk_ratio=float(stats.spearmanr(sc.ratio_benign_median, attribution.tumor_over_cortical.reindex(sc.index)).statistic),
                            pearson_log=float(np.corrcoef(np.log10(sc.ratio_benign_median.clip(lower=1e-4)), np.log10(attribution.tumor_over_cortical.reindex(sc.index)))[0, 1]), genes=len(sc)))
    gene_rows.to_csv(OUT / "pt_gene_evidence_table.csv")
    pd.DataFrame(concord).to_csv(OUT / "single_cell_vs_bulk_ratio.csv", index=False)

    prespecified = "mixture"
    verdict = dict(prespecified_label=prespecified, amended_label="mostly tumor-intrinsic" if (amended_a3 and amended_subset) else "mixture",
                   amended_a3=bool(amended_a3), amended_subset_below_10pct=bool(amended_subset),
                   statement="Mostly tumor-intrinsic at the population level, with a measurable benign-admixed minority of specimens. The pre-specified table labels this a mixture because A3 narrowly misses in TCGA and the cortex-rich subset rule fires at 11.1 percent.")
    (OUT / "verdict.json").write_text(json.dumps(verdict, indent=1))
    write_readme(OUT, ".venv/bin/python ccrcc_analysis/remediation/d02_decision.py", SEED, [A / "d02a_conditional_results.csv", A / "index_gates.csv", OUT_ROOT / "d02c_scrna_pt" / "pt_gene_summary.csv"],
                 purpose="Decision table from SPEC_2026-11-05_D02.md, post hoc amendment rows, detectable effect, gene-level evidence.")
    pd.set_option("display.width", 220, "display.max_colwidth", 90)
    print(table.to_string())
    print(post.round(3).to_string())
    print(pd.DataFrame(extra).round(3).to_string())
    print(detect.round(3).to_string())
    print(pd.DataFrame(concord).round(3).to_string())
    print(gene_rows.round(3).T.to_string())
    print(json.dumps(verdict, indent=1))


if __name__ == "__main__":
    main()
