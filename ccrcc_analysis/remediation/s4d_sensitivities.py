"""S4 P12, P13, P14: the verdict rule per score (defect D6), Buffa without the restored gene (D11), PT by score interaction with a spline for PT (D12). Post hoc.
Spec: results/remediation_2026-11-05/s4_adjudication/SPEC_2026-11-05_S4.md.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s4d_sensitivities.py
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import s3_common as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import fast_ridge as FR  # noqa: E402
import modules as mod  # noqa: E402
import s3c_morphology as MO  # noqa: E402
import s3e_survival as SV  # noqa: E402
import s3p_post_hoc as P  # noqa: E402
from common import outdir, sha256, write_readme  # noqa: E402

OUT = outdir("s4_adjudication")
SPEC = OUT / "SPEC_2026-11-05_S4.md"
SPEC_SHA256 = "2a4d614257f6d5b93713efad8e5375a9460fa7d643e1e5a566f975bab9c3fd53"
PT = list(mod.PT_DIFFERENTIATION_NO_FBP1)
RESTORED = "ALDOA"
MIN_R = 0.99
MAX_CHANGE = 0.01


def rule_per_score(verdict, gate, reads, immune_coherent, morphology_coherent):
    """The rule of SPEC_S3 applied with each of the seven scores in the primary seat. Labels come from the saved outputs. R-PC was run for three scores only; a score with no R-PC reference cannot satisfy the central-hypothesis condition."""
    rows = []
    for name in C.SEVEN:
        part = gate[(gate.score == name) & (gate.set == "all tumors") & gate.cohort.isin(["TCGA", "CPTAC"])]
        gate_passes = bool(part.gate.astype(bool).all())
        if name == C.PRIMARY:
            myeloid, immune = verdict["immune_labels"]["myeloid_inflammation"], verdict["immune_labels"]["immune"]
        else:
            myeloid, immune = verdict["secondary_immune_labels"][f"{name}|myeloid_inflammation"], verdict["secondary_immune_labels"][f"{name}|immune"]
        limb = C.immune_limb([myeloid, immune])
        morphology = verdict["secondary_morphology_labels"][name]
        coherent = immune_coherent[(immune_coherent.score == name) & (immune_coherent.outcome == "myeloid_inflammation")]
        immune_beyond = bool(len(coherent) and coherent.beyond_RPC.all() and (coherent.partial_r > coherent.RPC_q975).all())
        morph_row = morphology_coherent[morphology_coherent.score == name]
        morph_beyond = bool(len(morph_row) and (morph_row.percentile_RPC_T2 >= 97.5).all())
        adds, replicated = bool(reads.loc[name, "adds_discrimination"]), bool(reads.loc[name, "direction_replicated"])
        rows.append(dict(score=name, gate_passes=gate_passes, myeloid_label=myeloid, immune_label=immune, immune_limb=limb, morphology_label=morphology, verdict=C.verdict(gate_passes, limb, morphology),
                         role=C.manuscript_role(gate_passes, limb, morphology, immune_beyond, morph_beyond, adds, replicated), limbs_positive=int(limb == "SUPPORTED") + int(morphology == "SUPPORTED"), limbs_negative=int(limb == "EXCLUDED") + int(morphology == "EXCLUDED"), rpc_run=bool(len(coherent))))
    return pd.DataFrame(rows)


def read_buffa(table, limit_r=MIN_R, limit_change=MAX_CHANGE):
    return "immaterial" if bool((table.r_50_51 >= limit_r).all() and (table.abs_change.dropna() <= limit_change).all()) else "material"


def p12():
    verdict = json.loads((C.OUT / "verdict.json").read_text())
    gate = pd.read_csv(C.OUT / "a_axes" / "gate_scores.csv")
    reads = pd.read_csv(C.OUT / "g_survival" / "survival_reads.csv").set_index("score")
    immune_coherent = pd.read_csv(C.OUT / "c_immune" / "immune_coherent_reference.csv")
    morphology_coherent = pd.read_csv(C.OUT / "d_morphology" / "morphology_coherent_reference.csv")
    table = rule_per_score(verdict, gate, reads, immune_coherent, morphology_coherent)
    table.to_csv(OUT / "p12_rule_per_score.csv", index=False)
    return table


def p13(sets, tcga, cptac, emtab):
    with_a, without_a = list(sets["buffa_metagene"]), [g for g in sets["buffa_metagene"] if g != RESTORED]
    rows, immune_rows = [], []
    for cohort in (tcga, cptac, emtab):
        pt, _ = C.module(cohort.expr, PT)
        cov = cohort.cov[cohort.cov_names].to_numpy(float)
        a, used_a = C.score(cohort.expr, with_a, cohort.floor)
        b, used_b = C.score(cohort.expr, without_a, cohort.floor)
        r_a, n_a = P.immune_partial(cohort, with_a, pt, cov)
        r_b, n_b = P.immune_partial(cohort, without_a, pt, cov)
        rows.append(dict(cohort=cohort.name, statistic="partial r with myeloid module", genes_51=len(used_a), genes_50=len(used_b), restored_gene_used=RESTORED in used_a, r_50_51=float(np.corrcoef(a, b)[0, 1]), value_51=r_a, value_50=r_b, abs_change=abs(r_a - r_b)))
    image = P.ImageData()
    position = pd.Series(np.arange(len(tcga.expr)), index=tcga.expr.index).loc[image.patients].to_numpy()
    expr = tcga.expr.iloc[position]
    pt_i = C.module(expr, PT)[0]
    image_pt = FR.oof_matrix(image.folds, pt_i[:, None], 5).mean(0)[:, 0]
    Y = np.column_stack([C.score(expr, genes, tcga.floor)[0] for genes in (with_a, without_a)])
    t1, t2 = MO.statistics(Y, MO.predict_residuals(image.folds, image.splits, Y, pt_i), pt_i, image_pt)
    r_image = float(np.corrcoef(Y[:, 0], Y[:, 1])[0, 1])
    rows.append(dict(cohort="TCGA images", statistic="T1", genes_51=np.nan, genes_50=np.nan, restored_gene_used=True, r_50_51=r_image, value_51=float(t1[0]), value_50=float(t1[1]), abs_change=abs(float(t1[0]) - float(t1[1]))))
    rows.append(dict(cohort="TCGA images", statistic="T2", genes_51=np.nan, genes_50=np.nan, restored_gene_used=True, r_50_51=r_image, value_51=float(t2[0]), value_50=float(t2[1]), abs_change=abs(float(t2[0]) - float(t2[1]))))
    table = pd.DataFrame(rows)
    table["read"] = read_buffa(table)
    table.to_csv(OUT / "p13_buffa_without_aldoa.csv", index=False)
    return table


def p14(sets, tcga):
    saved = pd.read_csv(C.OUT / "g_survival" / "survival_scores.csv")
    saved = saved[saved.cohort == "TCGA"].set_index("score")
    pt, _ = C.module(tcga.expr, PT)
    rows = []
    for name in C.SEVEN:
        values, _ = C.score(tcga.expr, sets[name], tcga.floor)
        d, covariates = SV.frame_for(tcga, values, pt)
        linear = SV.fit(d, covariates + ["pt", "score", "pt_x_score"]).summary.loc["pt_x_score"]
        if abs(float(np.exp(linear["coef"])) - saved.loc[name, "interaction_m3_hr"]) > 1e-6:
            raise SystemExit(f"Linear model does not reproduce the saved interaction for {name}")
        frame, names = SV.spline_columns(d, "pt")
        model = SV.fit(frame, covariates + ["pt"] + names + ["score", "pt_x_score"])
        s = model.summary.loc["pt_x_score"]
        rows.append(dict(score=name, n=len(d), events=int(d[SV.E].sum()), p_nonlinear_pt=float(saved.loc[name, "p_nonlinear_pt"]), hr_linear_pt=float(np.exp(linear["coef"])), p_linear_pt=float(linear["p"]), q_spec=float(saved.loc[name, "q_interaction"]), hr_spline_pt=float(np.exp(s["coef"])), lo_spline_pt=float(np.exp(s["coef lower 95%"])), hi_spline_pt=float(np.exp(s["coef upper 95%"])), p_spline_pt=float(s["p"])))
    table = pd.DataFrame(rows)
    table["q_spline_pt"] = C.bh(table.p_spline_pt.to_numpy())
    table.to_csv(OUT / "p14_interaction_spline_pt.csv", index=False)
    return table


def main():
    if sha256(SPEC) != SPEC_SHA256:
        raise SystemExit("Specification changed; write an amendment instead.")
    C.check_frozen()
    sets, _ = C.gene_sets()
    pd.set_option("display.width", 240, "display.max_columns", 40)
    rule = p12()
    print(rule.to_string())
    tcga, cptac, emtab = C.load_tcga(), C.load_cptac(), C.load_emtab()
    buffa = p13(sets, tcga, cptac, emtab)
    print(buffa.round(4).to_string())
    interaction = p14(sets, tcga)
    print(interaction.round(4).to_string())
    write_readme(OUT, "see each script named in SPEC_2026-11-05_S4.md; this README is rewritten by the last script run", C.SEED, [SPEC, C.SPEC, C.GENE_SETS, C.OUT / "verdict.json", C.OUT / "a_axes" / "gate_scores.csv", C.OUT / "g_survival" / "survival_scores.csv"],
                 purpose="Adjudication of the independent check of stages 2 and 3. Post hoc throughout. Nothing here overwrites an earlier output.")


if __name__ == "__main__":
    main()
