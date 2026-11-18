"""Render a static scientific figure from saved, reviewed run tables (no model refits)."""
from __future__ import annotations
import argparse
import ast
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression
from sklearn.preprocessing import SplineTransformer
from sklearn.pipeline import make_pipeline
import config as C


def render(run):
    run = Path(run)
    primary = pd.read_csv(run / "oof_abmil.csv", index_col=0)
    recovery = pd.read_csv(run / "h1_recovery.csv").iloc[0]
    ridge = pd.read_csv(run / "ridge_recovery.csv").iloc[0]
    baselines = pd.read_csv(run / "h1_baselines.csv").set_index("baseline")
    null_path = run / "permuted_diagnostics.csv"
    if not null_path.exists():
        null_path = run / "null_recovery.csv"  # first continuation's preserved diagnostic
    null = pd.read_csv(null_path).iloc[0]
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
                        "savefig.facecolor":"white"})
    fig, axes = plt.subplots(1,2,figsize=(12,5.3),gridspec_kw={"width_ratios":[1,1.2]})
    y = primary[f"rna_{C.PRIMARY_LABEL}"]
    p = primary[f"img_{C.PRIMARY_LABEL}"]
    axes[0].scatter(y,p,s=15,color="#176B87",alpha=.55,edgecolors="none")
    bounds = [min(y.min(),p.min())-.1,max(y.max(),p.max())+.1]
    axes[0].plot(bounds,bounds,ls="--",lw=1,color="#777777",label="Perfect calibration")
    axes[0].set(xlim=bounds,ylim=bounds,xlabel="Frozen RNA PT score (no FBP1)",
                ylabel="Out-of-fold image PT prediction",title="A  Held-out predictions, n=510")
    axes[0].text(.03,.97,f"Spearman ρ={recovery.spearman:.3f}\n95% site CI {recovery.ci_lo:.3f}–{recovery.ci_hi:.3f}\nR²={recovery.r2:.3f}",
                 transform=axes[0].transAxes,va="top",bbox=dict(facecolor="white",edgecolor="none",alpha=.9))
    names = ["Attention MIL (n=510)","Mean-pool ridge (n=510)","Clinical + ABSOLUTE (n=469)",
             "Fuhrman grade (n=502)","ABSOLUTE spline (n=479)","Shuffled MIL (n=510)"]
    values = [recovery,ridge,baselines.loc["grade + stage + site + purity"],
              baselines.loc["grade (4-level)"],baselines.loc["purity (ABSOLUTE spline sensitivity)"],null]
    for i,row in enumerate(values):
        axes[1].errorbar(row.spearman,i,xerr=[[row.spearman-row.ci_lo],[row.ci_hi-row.spearman]],
                         fmt="o",color="#176B87" if i<2 else "#777777",capsize=3)
        axes[1].text(row.ci_hi+.015,i,f"{row.spearman:.3f}",va="center",fontsize=9)
    axes[1].axvline(0,color="#444444",lw=.8,ls="--")
    axes[1].set(yticks=range(len(names)),yticklabels=names,xlim=(-.28,.66),
                xlabel="OOF Spearman correlation (95% site-cluster CI)",title="B  Same saved site folds")
    axes[1].invert_yaxis()
    fig.suptitle("PT recovery from the overnight Phikon-v2 embeddings",fontsize=15,y=.99)
    fig.text(.02,.03,"Five site-disjoint folds × five repeats; intervals condition on saved OOF predictions.\n"
             "Clinical baselines use their own complete cases; paired comparisons are in h1_baselines.csv.",fontsize=9,color="#444444")
    fig.tight_layout(rect=(0,.10,1,.94))
    fig.savefig(run / "h1_overview.png",dpi=180)
    fig.savefig(run / "h1_overview.svg")
    plt.close(fig)

    purity = pd.read_csv(C.STUDY / "inputs_v2/published_purity.csv",index_col=0)
    labels = pd.read_csv(C.LABELS_CSV,index_col=0)
    data = labels.join(purity,validate="one_to_one")
    associations = pd.read_csv(run / "rna_analysis/rna_purity_associations.csv").set_index("purity")
    fig,axes = plt.subplots(1,2,figsize=(11,4.5),sharey=True)
    for axis,column,title in zip(axes,["purity_absolute","purity_cpe"],["ABSOLUTE DNA purity","CPE sensitivity"]):
        d=data[[column,C.PRIMARY_LABEL]].dropna();x=d[[column]].to_numpy();y=d[C.PRIMARY_LABEL].to_numpy()
        grid=np.linspace(x.min(),x.max(),200)[:,None]
        linear=LinearRegression().fit(x,y)
        spline=make_pipeline(SplineTransformer(n_knots=4,degree=3,include_bias=False),LinearRegression()).fit(x,y)
        axis.scatter(x[:,0],y,s=12,color="#777777",alpha=.35,edgecolors="none")
        axis.plot(grid[:,0],linear.predict(grid),color="#A45B21",ls="--",label="Linear fit")
        axis.plot(grid[:,0],spline.predict(grid),color="#176B87",lw=2,label="Spline fit")
        a=associations.loc[column]
        axis.set(xlabel="Published purity estimate",title=f"{title}, n={len(d)}")
        axis.text(.03,.97,f"Linear R²={a.linear_r2:.3f}\nSpline CV R²={a.spline_cv_r2:.3f}",
                  transform=axis.transAxes,va="top")
    axes[0].set_ylabel("Frozen RNA PT score (no FBP1)")
    axes[1].legend(loc="lower right",frameon=False)
    fig.text(.02,.02,"Curves fit all displayed samples; CV R² uses separate training-fold fits. These associations do not quantify benign kidney contamination.",fontsize=8.5)
    fig.tight_layout(rect=(0,.06,1,1))
    fig.savefig(run / "purity_relationships.png",dpi=180)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir",type=Path,required=True)
    args=parser.parse_args()
    render(args.run_dir)


if __name__ == "__main__":
    main()
