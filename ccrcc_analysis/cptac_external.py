"""External validation of the PT-identity prognostic module in CPTAC ccRCC (#9b).

Independent cohort (CPTAC discovery, n~110, 21 deaths). Scores the SAME a-priori
PT-identity module on CPTAC RNA and protein, then runs the adjusted Cox against
CPTAC overall survival. Low event count -> reported as replication of direction
and effect size, not as independent discovery. PH tested.
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
OUT = ART  # replaced by --output-dir
CPTAC = HERE.parent / "ccrcc_data" / "cptac_ccrcc"
sys.path.insert(0, str(HERE))
import modules as mod  # noqa: E402

from lifelines import CoxPHFitter  # noqa: E402
from lifelines.statistics import proportional_hazard_test  # noqa: E402


def load_omic(fname, want_genes):
    from cptac_io import load_omic as shared_loader
    return shared_loader(fname, want_genes, root=CPTAC)

def score(df, genes):
    present = [g for g in genes if g in df.columns]
    z = (df[present] - df[present].mean(0)) / (df[present].std(0) + 1e-9)
    return z.mean(axis=1)


def clinical():
    c = pd.read_csv(CPTAC / "clinical.csv")
    c = c.set_index("Patient_ID")
    out = pd.DataFrame(index=c.index)
    out["os_time"] = pd.to_numeric(c["Overall survival, days"], errors="coerce")
    out["os_event"] = pd.to_numeric(c["Survival status (1, dead; 0, alive)"], errors="coerce")
    out["age"] = pd.to_numeric(c["age"], errors="coerce")
    out["sex_male"] = (c["sex"].astype(str).str.lower() == "male").astype(float)
    out["grade_high"] = c["histologic_grade"].astype(str).str.extract(r"(G\d)")[0].map(
        {"G1": 0, "G2": 0, "G3": 1, "G4": 1})
    out["stage_high"] = c["tumor_stage_pathological"].astype(str).map(
        {"Stage I": 0, "Stage II": 0, "Stage III": 1, "Stage IV": 1})
    return out


def run_cox(df, score_col, rep, label):
    rep.append(f"\n### {label}")
    d = df[[score_col, "os_time", "os_event"]].dropna()
    d = d[d["os_time"] > 0]
    d[score_col] = (d[score_col]-d[score_col].mean())/d[score_col].std(ddof=0)
    m = CoxPHFitter().fit(d, "os_time", "os_event")
    r = m.summary.loc[score_col]
    rep.append(f"- univariate: HR {np.exp(r['coef']):.3f} "
               f"[{np.exp(r['coef lower 95%']):.3f},{np.exp(r['coef upper 95%']):.3f}] "
               f"p={r['p']:.3g}  C={m.concordance_index_:.3f}  (n={len(d)}, events={int(d['os_event'].sum())})")
    cov = ["age", "sex_male", "grade_high", "stage_high"]
    d2 = df[[score_col] + cov + ["os_time", "os_event"]].dropna()
    d2 = d2[d2["os_time"] > 0]
    if d2["os_event"].sum() >= 10:
        d2[score_col] = (d2[score_col]-d2[score_col].mean())/d2[score_col].std(ddof=0)
        m2 = CoxPHFitter().fit(d2, "os_time", "os_event")
        r = m2.summary.loc[score_col]
        try:
            phr = proportional_hazard_test(m2, d2, time_transform="rank")
            ph = f"{phr.summary.loc[score_col, 'p']:.3f}"
        except Exception:
            ph = "na"
        rep.append(f"- +age/sex/grade/stage: HR {np.exp(r['coef']):.3f} "
                   f"[{np.exp(r['coef lower 95%']):.3f},{np.exp(r['coef upper 95%']):.3f}] "
                   f"p={r['p']:.3g}  C={m2.concordance_index_:.3f}  (n={len(d2)}, "
                   f"events={int(d2['os_event'].sum())}, PH p={ph})")


def main():
    clin = clinical()
    want = mod.GENE_UNIVERSE
    rna, rcols = load_omic("transcriptomics.csv", want)
    pro, pcols = load_omic("proteomics.csv", want)

    rep = ["# External validation: PT-identity prognostic module in CPTAC ccRCC", "",
           f"CPTAC patients with survival: {int(clin['os_event'].notna().sum())}, "
           f"deaths: {int((clin['os_event'] == 1).sum())}.",
           f"PT-identity genes measured: RNA {sum(g in rna.columns for g in mod.PT_IDENTITY)}"
           f"/{len(mod.PT_IDENTITY)}, protein "
           f"{sum(g in pro.columns for g in mod.PT_IDENTITY)}/{len(mod.PT_IDENTITY)}.",
           "Low event count -> interpret as replication of effect direction/size.", ""]

    df = clin.copy()
    df["pt_rna"] = score(rna, mod.PT_IDENTITY).reindex(df.index)
    df["pt_protein"] = score(pro, mod.PT_IDENTITY).reindex(df.index)
    df["pt_rna_no_fbp1"] = score(rna, mod.PT_DIFFERENTIATION_NO_FBP1).reindex(df.index)
    df["pt_protein_no_fbp1"] = score(pro, mod.PT_DIFFERENTIATION_NO_FBP1).reindex(df.index)
    df["hifgly_rna"] = score(rna, mod.HYPOXIA_GLYCOLYSIS).reindex(df.index)
    for c in ["pt_rna", "pt_protein", "pt_rna_no_fbp1", "pt_protein_no_fbp1", "hifgly_rna"]:
        df[c] = (df[c] - df[c].mean()) / df[c].std()

    rep.append("## Cox replication (HR per SD; HR<1 = PT-identity protective, as in TCGA)")
    run_cox(df, "pt_rna_no_fbp1", rep, "No-FBP1 PT (RNA; primary definition)")
    run_cox(df, "pt_protein_no_fbp1", rep, "No-FBP1 PT (protein; primary definition)")
    run_cox(df, "pt_rna", rep, "Full PT (RNA; sensitivity)")
    run_cox(df, "pt_protein", rep, "Full PT (protein; sensitivity)")
    run_cox(df, "hifgly_rna", rep, "HIF/glycolysis (RNA, contrast)")

    # Protein module coherence (replicates the +0.395 coherence claim).
    present = [g for g in mod.PT_IDENTITY if g in pro.columns]
    P = pro[present].apply(pd.to_numeric, errors="coerce")
    Pz = (P - P.mean()) / (P.std() + 1e-9)
    C = np.corrcoef(np.nan_to_num(Pz.to_numpy()).T)
    iu = np.triu_indices(len(present), 1)
    rep.append(f"\n## Full PT protein-module coherence (sensitivity)")
    rep.append(f"- mean pairwise protein correlation = {C[iu].mean():+.3f} "
               f"({len(present)} proteins)")

    (OUT / "cptac_external_report.md").write_text("\n".join(rep) + "\n")
    df.to_csv(OUT / "cptac_external_table.csv")
    print("\n".join(rep))
    print(f"\n[wrote] {OUT/'cptac_external_report.md'}")


if __name__ == "__main__":
    import argparse
    _parser = argparse.ArgumentParser()
    _parser.add_argument("--output-dir", type=Path, default=ART)
    OUT = _parser.parse_args().output_dir
    OUT.mkdir(parents=True, exist_ok=True)
    main()
