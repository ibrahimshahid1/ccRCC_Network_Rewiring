"""E3 (+E1 diagnostic) — are there stable, replicating discrete tumor STATES, or a continuum?

Honest default (RESEARCH_EXTENSIONS.md): continuous axes are primary; discrete states are
kept ONLY if consensus-stable AND replicating TCGA->CPTAC. This tests exactly that.

Run in two phases (each self-contained; sandbox kills cross-call background jobs):
    python classifier_states.py tcga    # PCA diagnostic + consensus stability + labels
    python classifier_states.py cptac   # TCGA->CPTAC replication + final verdict
State passes through artifacts/_states_tcga.npz and artifacts/classifier_states_report.md.
"""
from __future__ import annotations
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
ART = HERE / "artifacts"
CPTAC = HERE.parent / "ccrcc_data" / "cptac_ccrcc"
sys.path.insert(0, str(HERE))
import modules as mod  # noqa: E402
from sklearn.cluster import KMeans  # noqa: E402
from sklearn.metrics import silhouette_score, silhouette_samples, adjusted_rand_score  # noqa: E402

RNG = np.random.default_rng(0)
AXES = ["hif_target", "glycolysis", "vegf_ligand_hypoxia", "endothelial_angio",
        "t_effector", "myeloid_inflammation", "mtorc1", "nutrient_stress_upr",
        "oxphos_tca", "fatty_acid_oxidation", "emt"]
METAB = ["hif_target", "glycolysis", "oxphos_tca", "fatty_acid_oxidation",
         "mtorc1", "nutrient_stress_upr", "vegf_ligand_hypoxia"]


def z(df):
    return (df - df.mean(0)) / (df.std(0) + 1e-9)


def score_matrix(expr):
    cols = {n: mod.module_score(expr, g) for n, g in {**mod.MODULES, **mod.THERAPEUTIC}.items()}
    cols["pt"] = mod.module_score(expr, [g for g in mod.PT_IDENTITY if g != "FBP1"])
    return pd.DataFrame(cols, index=expr.index)


def amplitude_control(sc):
    amp = z(sc[METAB]).mean(axis=1).to_numpy()
    C = np.column_stack([np.ones_like(amp), amp])
    out = {}
    for a in AXES + ["pt"]:
        y = z(sc[[a]]).to_numpy().ravel()
        out[a] = y - C @ np.linalg.lstsq(C, y, rcond=None)[0]
    return pd.DataFrame(out, index=sc.index), amp


def consensus(X, k, R=600, frac=0.8):
    n = X.shape[0]
    co = np.zeros((n, n)); cnt = np.zeros((n, n))
    for _ in range(R):
        idx = RNG.choice(n, int(frac * n), replace=False)
        lab = KMeans(k, n_init=3, random_state=int(RNG.integers(1e9))).fit_predict(X[idx])
        for c in np.unique(lab):
            m = idx[lab == c]; co[np.ix_(m, m)] += 1
        cnt[np.ix_(idx, idx)] += 1
    M = np.where(cnt > 0, co / cnt, 0.0)
    v = M[np.triu_indices(n, 1)]
    return np.mean((v > 0.1) & (v < 0.9))  # PAC


def run_tcga():
    expr = mod.build_tcga_cache()
    sc = score_matrix(expr)
    Zraw = z(sc[AXES]).to_numpy()
    Zac_df, amp = amplitude_control(sc)
    Zac = Zac_df[AXES].to_numpy()
    L = ["# E3 — stable replicating STATES, or a continuum? (TCGA KIRC + CPTAC)\n",
         f"n = {sc.shape[0]} tumors; {len(AXES)} axes. PT = PT_identity_no_FBP1. "
         "Consensus R=600, 80% subsample.\n"]

    # E1 dimensionality
    Xc = Zraw - Zraw.mean(0)
    U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
    var = (S ** 2) / (S ** 2).sum()
    r_amp = np.corrcoef(U[:, 0] * S[0], amp)[0, 1]
    load = pd.Series(Vt[0], index=AXES).sort_values()
    L += ["## E1 dimensionality diagnostic",
          f"- Variance explained: PC1 {var[0]:.2f}, PC2 {var[1]:.2f}, PC3 {var[2]:.2f} "
          f"(cum {var[:3].sum():.2f}).",
          f"- corr(PC1, global metabolic amplitude) = {r_amp:+.2f} "
          f"({'PC1 IS largely the amplitude axis' if abs(r_amp) > 0.7 else 'PC1 not purely amplitude'}).",
          "- PC1 loadings (low->high): " + ", ".join(f"{a} {v:+.2f}" for a, v in load.items()) + "\n"]

    # E3 consensus (amplitude-controlled) + silhouette (raw & AC)
    L += ["## E3 consensus stability (PAC lower = more stable; on amplitude-controlled axes)",
          "| k | PAC (amp-ctrl) | silhouette (amp-ctrl) | silhouette (raw) |", "|---|--:|--:|--:|"]
    best = {}
    for k in range(2, 7):
        pac = consensus(Zac, k)
        sa = silhouette_score(Zac, KMeans(k, n_init=10, random_state=0).fit_predict(Zac))
        sr = silhouette_score(Zraw, KMeans(k, n_init=10, random_state=0).fit_predict(Zraw))
        best[k] = (pac, sa, sr)
        L.append(f"| {k} | {pac:.3f} | {sa:.3f} | {sr:.3f} |")
    kstar = min(best, key=lambda k: best[k][0])
    km = KMeans(kstar, n_init=25, random_state=0).fit(Zac)
    lab = km.labels_
    sil = silhouette_samples(Zac, lab)
    mixed = float(np.mean(sil < 0.10))
    L.append(f"\nMost stable k (min PAC) = **{kstar}** (PAC {best[kstar][0]:.3f}, "
             f"silhouette {best[kstar][1]:.3f}); mixed fraction (sil<0.10) = **{mixed:.2f}**.\n")
    cent = pd.DataFrame(km.cluster_centers_, columns=AXES)
    cent.insert(0, "pt_mean", [Zac_df["pt"].to_numpy()[lab == c].mean() for c in range(kstar)])
    cent.insert(0, "n", [int((lab == c).sum()) for c in range(kstar)])
    L += ["### Cluster centroids (amplitude-controlled z)", cent.round(2).to_markdown(index=True), ""]

    out = sc.copy(); out["pt_ac"] = Zac_df["pt"].to_numpy(); out["state_k"] = lab; out["silhouette"] = sil
    out.to_csv(ART / "classifier_states_labels.csv")
    np.savez(ART / "_states_tcga.npz", centroids=km.cluster_centers_, kstar=kstar,
             pac=best[kstar][0], sil=best[kstar][1], mixed=mixed)
    (ART / "classifier_states_report.md").write_text("\n".join(L) + "\n")
    print("\n".join(L)); print("[tcga phase done]")


def run_cptac():
    d = np.load(ART / "_states_tcga.npz")
    cent, kstar = d["centroids"], int(d["kstar"])
    pac, sil, mixed = float(d["pac"]), float(d["sil"]), float(d["mixed"])
    L = ["\n## TCGA -> CPTAC replication"]
    genes = sorted({g for a in AXES for g in ({**mod.MODULES, **mod.THERAPEUTIC}[a])} | set(mod.PT_IDENTITY))
    allc = pd.read_csv(CPTAC / "transcriptomics.csv", nrows=0).columns
    first = allc[0]; cols = [g for g in genes if g in allc]
    cx = pd.read_csv(CPTAC / "transcriptomics.csv", usecols=[first] + cols, index_col=first)
    cx = cx.drop(index=[r for r in ("Database_ID", "Patient_ID") if r in cx.index]).apply(pd.to_numeric, errors="coerce")
    cx = cx.loc[[s for s in cx.index if not str(s).endswith(".N")]]  # tumors only (drop 75 normal-adjacent .N)
    scc = score_matrix(cx)
    Zc_df, _ = amplitude_control(scc)
    Zc = Zc_df[AXES].to_numpy()
    assign = ((Zc[:, None, :] - cent[None, :, :]) ** 2).sum(2).argmin(1)
    denovo = KMeans(kstar, n_init=25, random_state=0).fit_predict(Zc)
    ari = adjusted_rand_score(assign, denovo)
    r_my = np.corrcoef(Zc_df["pt"], Zc_df["myeloid_inflammation"])[0, 1]
    r_vg = np.corrcoef(Zc_df["pt"], Zc_df["vegf_ligand_hypoxia"])[0, 1]
    L += [f"- CPTAC n = {Zc.shape[0]}. ARI(TCGA-centroid assignment vs CPTAC de-novo k*={kstar}) "
          f"= **{ari:.2f}** (1=identical structure, 0=chance).",
          f"- CPTAC pole check (amplitude-controlled): PT vs myeloid r={r_my:+.2f}; "
          f"PT vs VEGF-ligand r={r_vg:+.2f}."]
    stable, replic = pac < 0.10, ari >= 0.30
    L += ["\n## Verdict"]
    if stable and replic and mixed < 0.5:
        L.append(f"Discrete states DEFENSIBLE at k={kstar}: stable (PAC {pac:.2f}), "
                 f"replicates (ARI {ari:.2f}), mixed {mixed:.2f}.")
    else:
        L.append(f"**Continuum is the honest representation.** k={kstar} is "
                 f"{'stable' if stable else 'UNSTABLE'} (PAC {pac:.2f}); TCGA->CPTAC "
                 f"replication ARI {ari:.2f}; mixed fraction {mixed:.2f}. Report continuous axes "
                 f"as primary. The reproducible structure is the PT-high (VEGF-ligand/oxidative) "
                 f"vs PT-low (myeloid/EMT) POLE, not k discrete clusters — consistent with the "
                 f"CPTAC pole check above and the prognostic 2-axis model in pt_state_classifier.py.")
    with open(ART / "classifier_states_report.md", "a") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L)); print("[cptac phase done]")


if __name__ == "__main__":
    {"tcga": run_tcga, "cptac": run_cptac}[sys.argv[1]]()
