"""PT two-axis therapeutic-state classifier + survival, mediation, amplitude control.

Operationalizes the corrected-sign model:
  PT-high / HIF-VEGF-ligand-high = differentiated angiogenic oxidative state
  PT-low  / myeloid-high         = dedifferentiated myeloid-inflamed mesenchymal state

Tests (TCGA KIRC, PT = PT_identity_no_FBP1 throughout):
 1. four-state classifier (PT x {VEGF-ligand | myeloid});
 2. survival by state after clinical + purity (is PT-low/myeloid-high worst?);
 3. mediation ladder: does PT's prognostic value attenuate when adding myeloid/EMT?
 4. differentiation-amplitude control: do the discriminating signs survive a global
    tumor-metabolic-amplitude covariate? (A single amplitude factor can only create
    SAME-sign couplings, so the opposite-signed myeloid/EMT arm is amplitude-robust
    by construction.)
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
OUT = ART  # replaced by --output-dir
sys.path.insert(0, str(HERE))
import modules as mod  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402

METAB = ["hif_target", "glycolysis", "oxphos_tca", "fatty_acid_oxidation",
         "mtorc1", "nutrient_stress_upr", "vegf_ligand_hypoxia"]


def z(s): return (s - s.mean()) / s.std()


def pcorr(a, b, Z):
    C = np.column_stack([np.ones(len(Z)), Z])
    ra = a - C @ np.linalg.lstsq(C, a, rcond=None)[0]
    rb = b - C @ np.linalg.lstsq(C, b, rcond=None)[0]
    return stats.pearsonr(ra, rb)


def main():
    expr = mod.build_tcga_cache()
    sc = pd.DataFrame({n: mod.module_score(expr, g)
                       for n, g in {**mod.MODULES, **mod.THERAPEUTIC}.items()}, index=expr.index)
    sc["pt"] = mod.module_score(expr, [g for g in mod.PT_IDENTITY if g != "FBP1"])
    surv = pd.read_csv(ART / "survival_table.csv", index_col=0)
    df = sc.join(surv[["os_time", "os_event", "age", "sex_male", "grade_high", "stage_high"]])
    df["immune_stromal_infiltration_score"] = (z(df["immune"]) + z(df["stromal"])) / 2
    df["amplitude"] = df[METAB].apply(z).mean(axis=1)          # tumor-metabolic amplitude
    for c in ["pt", "myeloid_inflammation", "vegf_ligand_hypoxia", "emt", "hif_target",
              "fatty_acid_oxidation", "immune_stromal_infiltration_score", "amplitude"]:
        df[c] = z(df[c])
    df = df[df["os_time"] > 0]

    rep = ["# PT two-axis therapeutic-state classifier (TCGA KIRC)", "",
           f"n={len(df)}, events={int(df['os_event'].sum())}. PT = PT_identity_no_FBP1.", ""]

    # ---- 4. Differentiation-amplitude control (report first; it underpins the rest) ----
    rep.append("## Amplitude control (does the discriminating structure survive?)")
    rep.append(f"- PT vs global tumor-metabolic amplitude: r={stats.pearsonr(df['pt'],df['amplitude'])[0]:+.2f} "
               f"(differentiated tumors express more metabolic genes — the confound).")
    rep.append("- A single amplitude factor can only induce SAME-sign couplings; PT's "
               "OPPOSITE-signed myeloid/EMT arm is therefore amplitude-robust by construction.")
    covs = ["age", "sex_male", "grade_high", "stage_high", "immune_stromal_infiltration_score"]
    rep.append("")
    rep.append("| axis | r (adj) | r (adj + amplitude) | sign |")
    rep.append("|---|--:|--:|---|")
    for ax in ["fatty_acid_oxidation", "hif_target", "vegf_ligand_hypoxia", "glycolysis",
               "myeloid_inflammation", "emt"]:
        sub = df[["pt", ax, "amplitude"] + covs].dropna()
        r0 = pcorr(sub["pt"].to_numpy(), sub[ax].to_numpy(), sub[covs].to_numpy())[0]
        r1 = pcorr(sub["pt"].to_numpy(), sub[ax].to_numpy(), sub[covs + ["amplitude"]].to_numpy())[0]
        rep.append(f"| {ax} | {r0:+.3f} | {r1:+.3f} | {'PT-high' if r0>0 else 'PT-low'} |")

    # ---- 1. Four-state classifier ----
    pt_hi = df["pt"] > df["pt"].median()
    lig_hi = df["vegf_ligand_hypoxia"] > df["vegf_ligand_hypoxia"].median()
    mye_hi = df["myeloid_inflammation"] > df["myeloid_inflammation"].median()
    state = pd.Series(index=df.index, dtype=object)
    state[pt_hi & lig_hi] = "PThi_VEGFhi"
    state[pt_hi & ~lig_hi] = "PThi_VEGFlo"
    state[~pt_hi & mye_hi] = "PTlo_MYELOIDhi"
    state[~pt_hi & ~mye_hi] = "PTlo_MYELOIDlo"
    df["state"] = state
    rep.append("")
    rep.append("## 1. Four-state classifier (counts)")
    for s, n in df["state"].value_counts().items():
        rep.append(f"- {s}: {n}")

    # ---- 2. Survival by state ----
    rep.append("")
    rep.append("## 2. Survival by state (Cox, ref = PThi_VEGFlo, + age/sex/grade/stage/purity)")
    dd = df.copy()
    dd["state"] = pd.Categorical(dd["state"],
        categories=["PThi_VEGFlo", "PThi_VEGFhi", "PTlo_MYELOIDlo", "PTlo_MYELOIDhi"])
    dmat = pd.get_dummies(dd[["state"]], drop_first=True).astype(float)
    cfit_df = pd.concat([dmat, dd[["age", "sex_male", "grade_high", "stage_high",
                                   "immune_stromal_infiltration_score", "os_time", "os_event"]]], axis=1).dropna()
    cfit = CoxPHFitter().fit(cfit_df, "os_time", "os_event")
    for term in [c for c in cfit_df.columns if c.startswith("state_")]:
        r = cfit.summary.loc[term]
        rep.append(f"- {term.replace('state_','')}: HR {np.exp(r['coef']):.2f} "
                   f"[{np.exp(r['coef lower 95%']):.2f},{np.exp(r['coef upper 95%']):.2f}] p={r['p']:.2g}")

    # ---- 3. Mediation ladder ----
    rep.append("")
    rep.append("## 3. Mediation: does PT survival attenuate when adding myeloid/EMT?")
    base = ["age", "sex_male", "grade_high", "stage_high", "immune_stromal_infiltration_score"]
    ladders = [
        ("clinical+purity+PT", base + ["pt"]),
        ("  +myeloid", base + ["pt", "myeloid_inflammation"]),
        ("  +EMT", base + ["pt", "emt"]),
        ("  +myeloid+EMT+HIF-ligand", base + ["pt", "myeloid_inflammation", "emt", "vegf_ligand_hypoxia"]),
    ]
    rep.append("| model | PT HR [95% CI] | PT p |")
    rep.append("|---|---|--:|")
    for name, cols in ladders:
        d = df[cols + ["os_time", "os_event"]].dropna()
        m = CoxPHFitter().fit(d, "os_time", "os_event")
        r = m.summary.loc["pt"]
        rep.append(f"| {name} | {np.exp(r['coef']):.3f} "
                   f"[{np.exp(r['coef lower 95%']):.3f},{np.exp(r['coef upper 95%']):.3f}] | {r['p']:.2g} |")

    df_out = df[["pt", "vegf_ligand_hypoxia", "myeloid_inflammation", "emt", "state",
                 "os_time", "os_event"]]
    df_out.to_csv(OUT / "pt_state_table.csv")
    (OUT / "pt_state_report.md").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"\n[wrote] {OUT/'pt_state_report.md'}")


if __name__ == "__main__":
    import argparse
    _parser = argparse.ArgumentParser()
    _parser.add_argument("--output-dir", type=Path, default=ART)
    OUT = _parser.parse_args().output_dir
    OUT.mkdir(parents=True, exist_ok=True)
    main()
