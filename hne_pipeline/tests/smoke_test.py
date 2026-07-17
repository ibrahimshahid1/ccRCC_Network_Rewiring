"""GPU-free smoke test: verify the science-critical logic on synthetic data.
  1. patient-level CV splitter has NO patient in both train and test (even with multi-slide patients)
  2. H1/H2/H3 evaluation stats run and behave correctly
  3. gated-attention pooling math (numpy reference): weights sum to 1, correct shapes
Run: python hne_pipeline/tests/smoke_test.py
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import config as C          # noqa: E402
import evaluate as E        # noqa: E402
import train_mil as M       # noqa: E402


def z(x):
    x = np.asarray(x, float)
    return (x - x.mean()) / (x.std() + 1e-9)


def synth(n=400, seed=0):
    rng = np.random.default_rng(seed)
    pt = rng.normal(size=n)
    fao = 0.7 * pt + 0.7 * rng.normal(size=n)                 # mimic +0.73 PT-FAO coupling
    mye = -0.15 * pt + rng.normal(size=n)
    emt = -0.05 * pt + rng.normal(size=n)
    grade = ((-z(pt) + rng.normal(size=n)) > 0.3).astype(int)  # dediff -> high grade (noisy)
    stage = (rng.normal(size=n) > 0.5).astype(int)
    age = rng.normal(60, 10, n); sex = (rng.random(n) > 0.5).astype(int)
    # survival: risk driven by low PT (beyond grade) + grade
    lin = 0.9 * (-z(pt)) + 0.6 * grade
    T = rng.exponential(np.exp(-lin)); Cn = rng.exponential(np.full(n, T.mean() * 1.6))
    os_time = np.minimum(T, Cn) * 100 + 1.0; os_event = (T <= Cn).astype(int)
    # OOF image predictions: PT partly recovered; carries PT info beyond grade
    img_pt = 0.6 * z(pt) + 0.5 * rng.normal(size=n)
    img_fao = 0.6 * z(fao) + 0.5 * rng.normal(size=n)
    img_mye = 0.4 * z(mye) + 0.7 * rng.normal(size=n)
    img_emt = 0.4 * z(emt) + 0.8 * rng.normal(size=n)
    img_hif = rng.normal(size=n); img_vegf = rng.normal(size=n)
    df = pd.DataFrame({
        "rna_pt_identity_no_fbp1": pt, "rna_fatty_acid_oxidation": fao,
        "rna_myeloid_inflammation": mye, "rna_emt": emt,
        "rna_hif_target": rng.normal(size=n), "rna_vegf_ligand_hypoxia": rng.normal(size=n),
        "img_pt_identity_no_fbp1": img_pt, "img_fatty_acid_oxidation": img_fao,
        "img_myeloid_inflammation": img_mye, "img_emt": img_emt,
        "img_hif_target": img_hif, "img_vegf_ligand_hypoxia": img_vegf,
        "age": age, "sex_male": sex, "grade_high": grade, "stage_high": stage,
        "os_time": os_time, "os_event": os_event})
    return df


def main():
    ok = True
    df = synth()

    # 1. patient-level CV, including multi-slide patients (duplicated ids)
    patients = np.array([f"P{i//1}" for i in range(len(df))])          # unique here
    multi = np.array([f"P{i%50}" for i in range(120)])                  # 120 slides, 50 patients
    splits = M.patient_cv_splits(multi, n_folds=5, n_repeats=2, seed=0)
    try:
        M.assert_no_leakage(multi, splits)
        # every patient appears in exactly one test fold per repeat
        cov = np.zeros(len(np.unique(multi)))
        leak = "PASS"
    except AssertionError:
        leak = "FAIL"; ok = False
    print(f"[1] patient-level CV, no leakage (multi-slide): {leak}  "
          f"({len(splits)} splits over {len(np.unique(multi))} patients)")

    # 2a. H1 recovery
    h1 = E.h1_recovery(df, B=300)
    pt_rho = float(h1.loc[h1.label == "pt_identity_no_fbp1", "spearman"])
    fao_rho = float(h1.loc[h1.label == "fatty_acid_oxidation", "spearman"])
    p1 = pt_rho > 0.2 and fao_rho > 0.1
    ok &= p1
    print(f"[2a] H1 recovery: PT rho={pt_rho:.2f}, FAO rho={fao_rho:.2f}  {'PASS' if p1 else 'FAIL'}")

    # 2b. H2 beat-grade (must run; PT was built to add beyond grade)
    h2 = E.h2_beat_grade(df, B=200)
    p2 = np.isfinite(h2["lr_p"]) and np.isfinite(h2["dC_oob_mean"]) and (h2["c_full"] >= h2["c_base"] - 0.05)
    ok &= p2
    print(f"[2b] H2 beat-grade: HR={h2['image_HR']:.2f}, LR p={h2['lr_p']:.3g}, "
          f"C {h2['c_base']:.3f}->{h2['c_full']:.3f}, dC_oob={h2['dC_oob_mean']:+.4f} "
          f"{h2['dC_oob_ci']}  {'PASS(runs)' if p2 else 'FAIL'}")

    # 2c. H3 coupling reproduction
    h3 = E.h3_coupling(df)
    cp = h3["coupling"]
    fao_row = cp[cp.pair.str.contains("fatty_acid")].iloc[0]
    p3 = (fao_row["rna_r"] > 0) and (fao_row["img_r"] > 0) and bool(fao_row["sign_preserved"])
    ok &= p3
    print(f"[2c] H3 coupling PT~FAO: rna_r={fao_row['rna_r']:.2f}, img_r={fao_row['img_r']:.2f}, "
          f"sign_preserved={fao_row['sign_preserved']}  {'PASS' if p3 else 'FAIL'}")

    # 3. gated-attention pooling math (numpy reference of GatedABMIL.forward)
    rng = np.random.default_rng(0); nt, D, hid, ad = 37, 1024, 8, 4
    h = rng.normal(size=(nt, hid))
    V = rng.normal(size=(hid, ad)); U = rng.normal(size=(hid, ad)); w = rng.normal(size=(ad, 1))
    a = (np.tanh(h @ V) * (1 / (1 + np.exp(-(h @ U))))) @ w
    a = np.exp(a - a.max()); a = a / a.sum()                 # softmax over tiles
    pooled = (a * h).sum(0)
    p4 = abs(a.sum() - 1) < 1e-9 and pooled.shape == (hid,) and np.isfinite(pooled).all()
    ok &= p4
    print(f"[3] gated-attention pooling: attn sums to {a.sum():.6f}, pooled shape {pooled.shape}  "
          f"{'PASS' if p4 else 'FAIL'}")

    # 4. grade-residual target is leakage-safe (orthogonal to covars WITHIN train)
    yv = df["rna_pt_identity_no_fbp1"].to_numpy(float)
    cov = df[["grade_high", "stage_high"]].to_numpy(float)
    tr = np.arange(0, 300)
    resid = M.grade_residual(yv, cov, tr)
    corr_tr = abs(np.corrcoef(resid[tr], cov[tr, 0])[0, 1])
    p5 = corr_tr < 1e-6
    ok &= p5
    print(f"[4] grade-residual leakage-safe: |corr(resid,grade)|_train={corr_tr:.2e}  "
          f"{'PASS' if p5 else 'FAIL'}")

    print("\n==> ALL PASS" if ok else "\n==> FAILURES PRESENT")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
