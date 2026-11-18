"""Describe raw-slide availability and fixed-OOF sensitivity; never read SVS bytes.

Availability is supplied by a separate on-disk inventory. Size-matched presence is
not MD5 verification, successful slide decoding, pathology QC, or tumor purity.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import config as C

RUN = C.STUDY / "runs/xps_2026-11-04_v1"
DEFAULT_OUTPUT = C.STUDY / "runs/raw_slides_2026-11-05/cohort_analysis"


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bool_availability(series, available_values):
    """Parse explicit inventory values; unknown/missing values remain unavailable."""
    values = {str(v).strip().lower() for v in available_values}
    return series.astype("string").str.strip().str.lower().isin(values).fillna(False)


def metrics(y, prediction):
    y, prediction = np.asarray(y, float), np.asarray(prediction, float)
    if len(y) < 3 or np.ptp(y) == 0 or np.ptp(prediction) == 0:
        return dict(spearman=np.nan, r2=np.nan, mae=np.nan)
    return dict(spearman=float(stats.spearmanr(y, prediction).statistic),
                r2=float(1-((y-prediction)**2).sum()/((y-y.mean())**2).sum()),
                mae=float(np.abs(y-prediction).mean()))


def fixed_oof_metrics(frame, column, B=1000, seed=0):
    y = frame[f"rna_{C.PRIMARY_LABEL}"].to_numpy(float)
    prediction = frame[column].to_numpy(float)
    sites = frame.tss.astype(str).to_numpy()
    keep = np.isfinite(y) & np.isfinite(prediction)
    y, prediction, sites = y[keep], prediction[keep], sites[keep]
    result = dict(n=int(len(y)), n_site_clusters=int(len(np.unique(sites))),
                  **metrics(y, prediction))
    if not len(y):
        return result
    unique, counts = np.unique(sites, return_counts=True)
    result["largest_site_fraction"] = float(counts.max()/counts.sum())
    bootstrap = []
    if len(unique) >= 2:
        rng = np.random.default_rng(seed)
        for _ in range(B):
            index = np.concatenate([np.flatnonzero(sites == site)
                for site in rng.choice(unique, len(unique), replace=True)])
            bootstrap.append(metrics(y[index], prediction[index]))
    for name in ("spearman", "r2", "mae"):
        values = np.array([row[name] for row in bootstrap], float)
        values = values[np.isfinite(values)]
        result[f"{name}_bootstrap_valid"] = int(len(values))
        low, high = np.percentile(values, [2.5,97.5]) if len(values) else (np.nan,np.nan)
        result[f"{name}_ci_lo"], result[f"{name}_ci_hi"] = float(low), float(high)
    return result


def categorical_tables(frame):
    rows, contrasts = [], []
    for column in ("tss", "grade4", "stage4", "sex_male"):
        levels = frame[column].fillna("<missing>").astype(str)
        fractions = {}
        for group in ("retained", "not_retained"):
            selected = levels[frame.availability_group.eq(group)]
            counts = selected.value_counts()
            fractions[group] = counts/len(selected) if len(selected) else counts.astype(float)
            for level in sorted(levels.unique()):
                n = int(counts.get(level,0))
                rows.append(dict(variable=column,level=level,availability_group=group,
                                 n=n,denominator=len(selected),fraction=n/len(selected) if len(selected) else np.nan))
        a,b = fractions["retained"],fractions["not_retained"]
        all_levels = sorted(set(a.index)|set(b.index))
        differences = a.reindex(all_levels,fill_value=0)-b.reindex(all_levels,fill_value=0)
        contrasts.append(dict(variable=column,total_variation_distance=float(differences.abs().sum()/2),
            largest_absolute_percentage_point_difference=float(differences.abs().max()*100),
            largest_difference_level=str(differences.abs().idxmax())))
    return pd.DataFrame(rows),pd.DataFrame(contrasts)


def continuous_tables(frame):
    rows,contrasts = [],[]
    columns = [f"rna_{C.PRIMARY_LABEL}","age","purity_absolute","purity_cpe","expected_bytes"]
    for column in columns:
        groups = {}
        for group in ("retained","not_retained"):
            all_values = pd.to_numeric(frame.loc[frame.availability_group.eq(group),column],errors="coerce")
            values = all_values.dropna()
            groups[group] = values
            rows.append(dict(variable=column,availability_group=group,n=int(len(values)),
                missing=int(all_values.isna().sum()),denominator=len(all_values),
                mean=float(values.mean()),sd=float(values.std()),median=float(values.median()),
                q25=float(values.quantile(.25)),q75=float(values.quantile(.75))))
        a,b = groups["retained"],groups["not_retained"]
        scale = np.sqrt((a.var()+b.var())/2)
        contrasts.append(dict(variable=column,
            standardized_mean_difference=float((a.mean()-b.mean())/scale) if scale>0 else np.nan,
            ks_distance=float(stats.ks_2samp(a,b).statistic) if len(a) and len(b) else np.nan))
    return pd.DataFrame(rows),pd.DataFrame(contrasts)


def plot(output, categories, performance):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False})
    fig,axes = plt.subplots(1,2,figsize=(12.5,7),gridspec_kw={"width_ratios":[1,1.2]})
    sites = categories[categories.variable.eq("tss")].pivot(index="level",columns="availability_group",values="n").fillna(0)
    sites = sites.loc[sites.sum(axis=1).sort_values().index]
    y = np.arange(len(sites))
    axes[0].barh(y,sites.retained,color="#176B87",label="Size-matched retained slides")
    axes[0].barh(y,sites.not_retained,left=sites.retained,color="#C8CDD2",label="Other selected cases")
    axes[0].set(yticks=y,yticklabels=sites.index,xlabel="Patients",ylabel="Original TSS",title="A  Availability across sites")
    axes[0].legend(loc="lower right",fontsize=8,frameon=False)
    groups = ["all_selected","retained","not_retained"]
    for j,model in enumerate(["abmil","ridge"]):
        d = performance[performance.model.eq(model)].set_index("availability_group").loc[groups]
        ys = np.arange(3)+(j-.5)*.18
        axes[1].errorbar(d.spearman,ys,
            xerr=[d.spearman-d.spearman_ci_lo,d.spearman_ci_hi-d.spearman],fmt="o",capsize=3,
            color=["#176B87","#A45B21"][j],label=model)
    d = performance[performance.model.eq("abmil")].set_index("availability_group")
    labels = [f"All selected (n={int(d.loc[g,'n'])})" if g=="all_selected" else
              f"{'Retained' if g=='retained' else 'Other cases'} (n={int(d.loc[g,'n'])})" for g in groups]
    axes[1].set(yticks=range(3),yticklabels=labels,xlabel="Fixed OOF PT Spearman (95% site-cluster CI)",
                title="B  Existing predictions, no retraining")
    axes[1].invert_yaxis();axes[1].axvline(0,color="#777777",ls="--",lw=.8)
    axes[1].legend(frameon=False)
    fig.suptitle("Size-matched raw-slide availability and PT recovery",fontsize=15)
    fig.text(.02,.025,"Availability is not pathology QC or tumor purity. Confidence intervals condition on saved OOF predictions;\n"
             "subsets were not retrained, selected for performance, or externally validated.",fontsize=9,color="#444444")
    fig.tight_layout(rect=(0,.08,1,.95));fig.savefig(output/"retained_cohort_overview.png",dpi=180);plt.close(fig)


def analyze(inventory_path,output=DEFAULT_OUTPUT,availability_column="size_match",available_values=("true","1"),B=1000):
    inventory_path,output = Path(inventory_path),Path(output)
    output.mkdir(parents=True,exist_ok=True)
    inventory_bytes = inventory_path.read_bytes()
    inventory = pd.read_csv(io.BytesIO(inventory_bytes))
    if availability_column not in inventory:
        raise ValueError(f"Inventory lacks explicit availability column {availability_column}; have {list(inventory)}")
    manifest = pd.read_csv(C.MANIFEST_CSV)
    if manifest.patient.duplicated().any() or manifest.file_id.duplicated().any():
        raise ValueError("Selected manifest is not one-to-one")
    key = "file_id" if "file_id" in inventory else "patient"
    if key not in inventory or inventory[key].duplicated().any():
        raise ValueError("Inventory must have unique file_id or patient keys")
    avail = inventory[[key,availability_column]].copy()
    avail["raw_slide_available"] = bool_availability(avail[availability_column],available_values)
    joined = manifest.merge(avail[[key,"raw_slide_available"]],on=key,how="left",validate="one_to_one")
    joined["raw_slide_available"] = joined.raw_slide_available.fillna(False).astype(bool)
    joined["availability_group"] = np.where(joined.raw_slide_available,"retained","not_retained")
    if not 0<joined.raw_slide_available.sum()<len(joined):
        raise ValueError("Need nonempty retained and non-retained groups for this sensitivity")
    primary_path,ridge_path,cov_path = RUN/"oof_abmil.csv",RUN/"oof_ridge.csv",RUN/"analysis_covariates.csv"
    primary = pd.read_csv(primary_path,index_col=0)
    covariates = pd.read_csv(cov_path,index_col=0)
    ridge = pd.read_csv(ridge_path,index_col=0)
    if not primary.index.is_unique or set(primary.index)!=set(manifest.patient) or set(ridge.index)!=set(primary.index):
        raise ValueError("OOF prediction cohort differs from the frozen manifest")
    frame = primary.join(covariates.drop(columns=[c for c in covariates if c in primary]),validate="one_to_one")
    frame = frame.join(joined.set_index("patient")[["availability_group","raw_slide_available","file_id"]],validate="one_to_one")
    expected = pd.read_csv(C.FROZEN_MANIFEST,sep="\t").set_index("id")["size"]
    frame["expected_bytes"] = frame.file_id.map(expected)
    frame["ridge_prediction"] = ridge.loc[frame.index,f"img_{C.PRIMARY_LABEL}"]
    categories,category_contrasts = categorical_tables(frame)
    continuous,continuous_contrasts = continuous_tables(frame)
    missing=[]
    for group in ("retained","not_retained"):
        d=frame[frame.availability_group.eq(group)]
        for column in ["age","sex_male","grade4","stage4","purity_absolute","purity_cpe","os_time","os_event"]:
            missing.append(dict(availability_group=group,variable=column,n=len(d),missing=int(d[column].isna().sum()),
                                fraction_missing=float(d[column].isna().mean())))
    performance=[]
    for group in ("all_selected","retained","not_retained"):
        d=frame if group=="all_selected" else frame[frame.availability_group.eq(group)]
        for model,column in [("abmil",f"img_{C.PRIMARY_LABEL}"),("ridge","ridge_prediction")]:
            performance.append(dict(availability_group=group,model=model,**fixed_oof_metrics(d,column,B)))
    performance=pd.DataFrame(performance)
    for name,table in [("patient_availability",frame[["availability_group","raw_slide_available","file_id","tss"]].reset_index()),
        ("categorical_distribution",categories),("categorical_contrasts",category_contrasts),
        ("continuous_distribution",continuous),("continuous_contrasts",continuous_contrasts),
        ("missingness",pd.DataFrame(missing)),("fixed_oof_recovery",performance)]:
        table.to_csv(output/f"{name}.csv",index=False)
    sources={str(p):digest(p) for p in [inventory_path,C.MANIFEST_CSV,C.FROZEN_MANIFEST,primary_path,ridge_path,cov_path]}
    sources[str(inventory_path)] = hashlib.sha256(inventory_bytes).hexdigest()
    sources[str(Path(__file__).resolve())] = digest(__file__)
    inventory_retained = bool_availability(inventory[availability_column],available_values)
    checksum_counts = (inventory.loc[inventory_retained,"checksum_status"].fillna("not_recorded").value_counts().to_dict()
                       if "checksum_status" in inventory else {"not_recorded":int(inventory_retained.sum())})
    receipt=dict(created_utc=dt.datetime.now(dt.timezone.utc).isoformat(),inventory_column=availability_column,
        available_values=list(available_values),n_selected=len(frame),n_retained=int(frame.raw_slide_available.sum()),
        n_retained_sites=int(frame.loc[frame.raw_slide_available,"tss"].nunique()),
        inventory_retained_checksum_status_counts=checksum_counts,
        sources_sha256=sources,bootstrap=B,bootstrap_seed=0,
        interpretation="Descriptive raw-file availability sensitivity of existing OOF predictions; no retraining, pathology labels, purity measurement, or external validation")
    (output/"analysis_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    r=performance[(performance.model=="abmil")&(performance.availability_group=="retained")].iloc[0]
    report=["# Size-matched retained-slide cohort sensitivity", "",
        f"The inventory criterion `{availability_column}` with values `{','.join(available_values)}` identifies "
        f"{receipt['n_retained']} of {len(frame)} selected cases across {receipt['n_retained_sites']} original TSS sites.", "",
        "For this pass, retained means expected-size equality only. "
        f"Checksum status at the inventory read: `{checksum_counts}`. "
        "This definition must be interpreted using the inventory's integrity checks. Size-matched presence alone "
        "does not mean MD5 verification, successful image decoding, pathology QC, or measured tumor purity.", "",
        "## Existing OOF PT recovery",performance.to_markdown(index=False,floatfmt=".4g"), "",
        "Whole original TSS sites are resampled with replacement. Intervals condition on the saved OOF scores; "
        "the imaging models were not refitted on these subsets. Subset differences are descriptive and cannot "
        "establish a causal effect of retaining a raw slide or constitute a new validation cohort.", "",
        "## Availability composition", category_contrasts.to_markdown(index=False,floatfmt=".4g"), "",
        continuous_contrasts.to_markdown(index=False,floatfmt=".4g"), "",
        "Categorical total-variation distance is half the sum of absolute differences in group proportions, "
        "including missing values as a category. Standardized mean differences divide retained-minus-other "
        "means by sqrt((variance_retained + variance_other)/2). KS distances are descriptive distribution "
        "comparisons; no hypothesis-test p values or causal interpretations are attached.", "",
        "Detailed original-site, grade, stage, age, PT, purity and missingness distributions are saved as CSVs. "
        "The frozen review pilot remains unchanged; an availability subset should not silently replace the "
        "full-cohort analysis or be treated as representative based on these summaries alone.", "",
        "![Retained cohort overview](retained_cohort_overview.png)"]
    (output/"retained_cohort_report.md").write_text("\n".join(report)+"\n")
    plot(output,categories,performance)
    print(json.dumps({k:v for k,v in receipt.items() if k!="sources_sha256"},indent=2))
    print(performance.to_string(index=False))
    return receipt


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inventory",type=Path,required=True)
    parser.add_argument("--availability-column",default="size_match")
    parser.add_argument("--available-values",default="true,1")
    parser.add_argument("--output",type=Path,default=DEFAULT_OUTPUT)
    parser.add_argument("--bootstrap",type=int,default=1000)
    args=parser.parse_args()
    analyze(args.inventory,args.output,args.availability_column,args.available_values.split(","),args.bootstrap)


if __name__=="__main__":
    main()
