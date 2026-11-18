"""Summarize MIL refits: seed variance, leave-one-site-out, whole-pipeline permutations, H2 stability.
    .venv/bin/python ccrcc_analysis/remediation/mil_summary.py
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ART, REPO, XPS, outdir, sha256, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from scipy import stats  # noqa: E402

warnings.filterwarnings("ignore")
OUT = outdir("d09_d11_mil_refits")
FITS = OUT / "fits"
COV = ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"]


def z(x):
    return (x - x.mean()) / x.std(ddof=0)


def main():
    oof = pd.read_csv(XPS / "oof_abmil.csv", index_col=0)
    y = oof["rna_pt_identity_no_fbp1"]
    # Saved run as replicate 0.
    saved_folds = pd.read_csv(XPS / "fold_predictions_abmil.csv")
    rows, per_repeat_rows, ensembles = [], [], {}
    saved = saved_folds.pivot_table(index="patient", columns="repeat", values="pt_identity_no_fbp1")
    ensembles[0] = saved.mean(axis=1)
    for r in saved.columns:
        per_repeat_rows.append(dict(replicate=0, repeat=int(r), rho=float(stats.spearmanr(y.loc[saved.index], saved[r]).statistic)))
    for replicate in range(1, 7):
        files = sorted(FITS.glob(f"seed{replicate}_fit*.csv"))
        if len(files) < 25:
            continue
        fits = []
        for k, path in enumerate(files):
            frame = pd.read_csv(path).assign(repeat=k // 5)
            fits.append(frame)
        fits = pd.concat(fits)
        wide = fits.pivot_table(index="patient", columns="repeat", values="pt")
        ensembles[replicate] = wide.mean(axis=1)
        for r in wide.columns:
            per_repeat_rows.append(dict(replicate=replicate, repeat=int(r), rho=float(stats.spearmanr(y.loc[wide.index], wide[r]).statistic)))
    per_repeat = pd.DataFrame(per_repeat_rows)
    per_repeat.to_csv(OUT / "seed_per_repeat_rho.csv", index=False)
    joint = oof.join(pd.DataFrame(ensembles).add_prefix("rep_"), how="inner")
    d = joint.dropna(subset=COV + ["os_time", "os_event"])
    d = d[d.os_time > 0]
    for replicate, score in ensembles.items():
        column = f"rep_{replicate}"
        rho = float(stats.spearmanr(joint.rna_pt_identity_no_fbp1, joint[column]).statistic)
        r2 = float(1 - ((joint.rna_pt_identity_no_fbp1 - joint[column]) ** 2).sum() / ((joint.rna_pt_identity_no_fbp1 - joint.rna_pt_identity_no_fbp1.mean()) ** 2).sum())
        part = d[COV + ["os_time", "os_event"]].copy()
        part["age"], part["purity_absolute"] = z(part.age), z(part.purity_absolute)
        part["img"], part["rna"] = z(d[column]), z(d.rna_pt_identity_no_fbp1)
        base = CoxPHFitter().fit(part.drop(columns=["img", "rna"]), "os_time", "os_event")
        alone = CoxPHFitter().fit(part.drop(columns=["rna"]), "os_time", "os_event")
        rna = CoxPHFitter().fit(part.drop(columns=["img"]), "os_time", "os_event")
        both = CoxPHFitter().fit(part, "os_time", "os_event")
        rows.append(dict(replicate=replicate, source="saved run" if replicate == 0 else "new seed, same folds", ensemble_rho=rho, r2=r2,
                         hr_image_alone=float(np.exp(alone.params_["img"])), hr_image_with_rna=float(np.exp(both.params_["img"])), hr_rna_with_image=float(np.exp(both.params_["rna"])),
                         delta_c_image_over_clinical_in_sample=float(alone.concordance_index_ - base.concordance_index_), delta_c_image_over_rna_in_sample=float(both.concordance_index_ - rna.concordance_index_)))
    seeds = pd.DataFrame(rows)
    seeds.to_csv(OUT / "seed_replicates.csv", index=False)

    # Leave-one-site-out.
    loso_rows, pooled_pred = [], {}
    for site in ("BP", "B0", "CJ", "A3", "CZ", "B8", "AK"):
        frames = [pd.read_csv(p) for p in sorted(FITS.glob(f"loso_{site}_rep*.csv"))]
        if not frames:
            continue
        reps = [float(stats.spearmanr(y.loc[f.patient], f.pt).statistic) for f in frames]
        mean_pred = pd.concat(frames).groupby("patient").pt.mean()
        pooled_pred.update(mean_pred.to_dict())
        loso_rows.append(dict(site=site, n=len(mean_pred), replicates=len(frames), rho_mean_prediction=float(stats.spearmanr(y.loc[mean_pred.index], mean_pred).statistic), rho_rep_min=min(reps), rho_rep_max=max(reps)))
    loso = pd.DataFrame(loso_rows)
    loso.to_csv(OUT / "leave_one_site_out_mil.csv", index=False)
    pooled = pd.Series(pooled_pred)
    pooled_rho = float(stats.spearmanr(y.loc[pooled.index], pooled).statistic) if len(pooled) else float("nan")

    # Whole-pipeline MIL permutations, repeat-0 folds.
    perm_rows = []
    for perm in range(1, 11):
        files = sorted(FITS.glob(f"perm{perm}_fit*.csv"))
        label_file = FITS / f"perm{perm}_labels.csv"
        if len(files) < 5 or not label_file.exists():
            continue
        pred = pd.concat([pd.read_csv(f) for f in files]).set_index("patient").pt
        labels = pd.read_csv(label_file, index_col=0).pt
        perm_rows.append(dict(permutation=perm, rho=float(stats.spearmanr(labels.loc[pred.index], pred).statistic)))
    perms = pd.DataFrame(perm_rows)
    perms.to_csv(OUT / "mil_permutation_rho.csv", index=False)
    summary = dict(ensemble_rho_mean=float(seeds.ensemble_rho.mean()), ensemble_rho_sd=float(seeds.ensemble_rho.std()), ensemble_rho_min=float(seeds.ensemble_rho.min()), ensemble_rho_max=float(seeds.ensemble_rho.max()),
                   single_repeat_rho_mean=float(per_repeat.rho.mean()), single_repeat_rho_sd=float(per_repeat.rho.std()), single_repeat_rho_min=float(per_repeat.rho.min()), single_repeat_rho_max=float(per_repeat.rho.max()),
                   hr_image_alone_min=float(seeds.hr_image_alone.min()), hr_image_alone_max=float(seeds.hr_image_alone.max()), hr_image_with_rna_min=float(seeds.hr_image_with_rna.min()), hr_image_with_rna_max=float(seeds.hr_image_with_rna.max()),
                   delta_c_image_over_rna_min=float(seeds.delta_c_image_over_rna_in_sample.min()), delta_c_image_over_rna_max=float(seeds.delta_c_image_over_rna_in_sample.max()),
                   loso_pooled_rho=pooled_rho, loso_n=len(pooled),
                   permutation_rho_mean=float(perms.rho.mean()) if len(perms) else None, permutation_rho_sd=float(perms.rho.std()) if len(perms) else None, permutation_rho_min=float(perms.rho.min()) if len(perms) else None, permutation_rho_max=float(perms.rho.max()) if len(perms) else None, permutations=len(perms), replicates=len(seeds))
    (OUT / "mil_summary.json").write_text(json.dumps(summary, indent=1))
    write_readme(OUT, ".venv/bin/python ccrcc_analysis/remediation/mil_refits.py --threads 4; .venv/bin/python ccrcc_analysis/remediation/mil_summary.py", "C.SEED + k + 1000*replicate; see script",
                 [XPS / "provenance" / "executed_train_mil.py", XPS / "cv_assignments.csv", XPS / "fold_predictions_abmil.csv", XPS / "oof_abmil.csv"],
                 purpose="MIL refits with the executed training source (SHA-256 d9120f0b7cf1e3ee28848c421741d8fea5e624d7c63a6fb5595b35201a0f0276), not HEAD's train_mil.py.",
                 notes="Fit-level CSVs in fits/ act as checkpoints. repro_check.json compares one refit with the saved predictions. CPU only, 4 threads. Model checkpoints were not saved.")
    pd.set_option("display.width", 200)
    print(seeds.round(4).to_string())
    print(loso.round(3).to_string())
    print(perms.round(3).to_string())
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
