"""Retrospective matched-cohort artifact sensitivity of frozen PT embeddings.

Refits pooled-feature Ridge on original means and independently derived GrandQC-clean
means for exactly the same geometry-validated patients. The frozen RNA endpoint and
original outer site assignments are unchanged. No WSI or original bag is modified.
"""
from __future__ import annotations

import argparse
import datetime as dt
import io
import importlib.metadata
import json
from pathlib import Path
import platform

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import Ridge
from sklearn.model_selection import GridSearchCV, GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

import config as C
from contracts import atomic_text, file_sha256, verify_labels

ORIGINAL_RUN = C.STUDY / "runs/xps_2026-11-04_v1"
ORIGINAL_CACHE = ORIGINAL_RUN / "input_audit/mean_embeddings.npz"
DEFAULT_OUTPUT = C.STUDY / "runs/raw_slides_2026-11-05/artifact_sensitivity"
ALPHAS = np.logspace(0,6,7)


def exact_values(series, accepted):
    return series.astype("string").str.strip().str.lower().isin(
        {str(v).strip().lower() for v in accepted}).fillna(False)


def regression_metrics(y,prediction):
    y,prediction=np.asarray(y,float),np.asarray(prediction,float)
    if not len(y):
        return dict(spearman=np.nan,r2=np.nan,mae=np.nan)
    sst=float(((y-y.mean())**2).sum())
    return dict(spearman=float(stats.spearmanr(y,prediction).statistic)
        if len(y)>=3 and np.ptp(y)>0 and np.ptp(prediction)>0 else np.nan,
        r2=float(1-((y-prediction)**2).sum()/sst) if sst>0 else np.nan,
        mae=float(np.abs(y-prediction).mean()))


def paired_site_bootstrap(y,original,clean,sites,B=1000,seed=0):
    """Conditional intervals; no model refitting within bootstrap replicates."""
    sites=np.asarray(sites).astype(str)
    levels=np.unique(sites)
    if len(levels)<2:
        raise ValueError("At least two independent site clusters are needed for the diagnostic bootstrap")
    rng=np.random.default_rng(seed)
    draws={name:[] for name in ("original","clean","clean_minus_original")}
    for _ in range(B):
        i=np.concatenate([np.flatnonzero(sites==site) for site in rng.choice(levels,len(levels),replace=True)])
        a,b=regression_metrics(y[i],original[i]),regression_metrics(y[i],clean[i])
        draws["original"].append(a);draws["clean"].append(b)
        draws["clean_minus_original"].append({name:b[name]-a[name] for name in a})
    a,b=regression_metrics(y,original),regression_metrics(y,clean)
    estimates={"original":a,"clean":b,"clean_minus_original":{name:b[name]-a[name] for name in a}}
    rows=[]
    for condition in draws:
        for name in ("spearman","r2","mae"):
            values=np.array([row[name] for row in draws[condition]])
            values=values[np.isfinite(values)]
            lo,hi=np.percentile(values,[2.5,97.5]) if len(values) else (np.nan,np.nan)
            rows.append(dict(condition=condition,metric=name,estimate=estimates[condition][name],
                ci_lo=float(lo),ci_hi=float(hi),bootstrap_valid=len(values),n=len(y),n_sites=len(levels)))
    return pd.DataFrame(rows)


def restricted_outer_folds(patients,sites,assignments):
    """Preserve all original 25 outer fold identities, including an empty restricted test fold."""
    patients=np.asarray(patients).astype(str);sites=np.asarray(sites).astype(str)
    if not pd.Index(patients).is_unique:
        raise ValueError("Duplicate selected patients")
    if not {"patient","tss","repeat","fold"}<=set(assignments):
        raise ValueError("Original assignment schema changed")
    if set(assignments["repeat"])!=set(range(5)):
        raise ValueError("Expected the original five repeats")
    rows=[]
    for repeat in range(5):
        full=assignments[assignments["repeat"].eq(repeat)]
        if full.patient.duplicated().any() or set(full.fold)!=set(range(5)):
            raise ValueError("Original fold identities or patient uniqueness changed")
        if not set(patients)<=set(full.patient):
            raise ValueError("Sensitivity cases absent from the original folds")
        selected=full.set_index("patient").loc[patients]
        if not np.array_equal(selected.tss.to_numpy(str),sites):
            raise ValueError("Original TSS assignments disagree with cohort metadata")
        if (full.groupby("tss").fold.nunique()>1).any():
            raise ValueError("Site leakage in original assignments")
        for fold in range(5):
            test=np.flatnonzero(selected.fold.to_numpy()==fold)
            train=np.flatnonzero(selected.fold.to_numpy()!=fold)
            if set(sites[train])&set(sites[test]) or set(patients[train])&set(patients[test]):
                raise ValueError("Patient or site leakage in restricted folds")
            if len(test) and len(np.unique(sites[train]))<3:
                raise ValueError("Restricted training fold has fewer than three sites for unchanged inner CV")
            rows.append((repeat,fold,train,test))
    return rows


def fit_condition(X,y,train,test,groups):
    """Same estimator, alpha grid, scoring and training-only scaler as train_mil.fit_ridge."""
    inner=GroupKFold(n_splits=3)
    model=GridSearchCV(make_pipeline(StandardScaler(),Ridge(solver="lsqr")),
        {"ridge__alpha":ALPHAS},cv=inner,scoring="neg_mean_squared_error",error_score="raise")
    model.fit(X[train],y[train],groups=groups[train])
    return model.predict(X[test]),float(model.best_params_["ridge__alpha"]),float(model.best_score_)


def load_inputs(clean_cache,audit_path,summary_path,eligible_column,eligible_values,
                geometry_column,geometry_values,original_cache=ORIGINAL_CACHE):
    summary=json.loads(Path(summary_path).read_text())
    if summary.get("completed") is not True:
        raise ValueError("GrandQC audit is not marked complete; do not fit a partial cache")
    if (not np.isclose(summary.get("threshold",np.nan),.90,rtol=0,atol=1e-12)
            or summary.get("minimum_retained_tiles")!=300 or summary.get("erosion_mask_pixels")!=1):
        raise ValueError("GrandQC cache was not generated with the required 90%/300-tile/one-pixel-eroded rule")
    classes=summary.get("class_mapping",{})
    if (classes.get("0")!="unknown_or_unprocessed" or classes.get("1")!="tissue_without_detected_artifact"):
        raise ValueError("GrandQC class0/class1 semantics are not the required unknown/tissue mapping")
    upstream_spec_path=Path(summary_path).parent/"sensitivity_spec.json"
    upstream_spec=json.loads(upstream_spec_path.read_text())
    if (file_sha256(upstream_spec_path)!=summary.get("sensitivity_spec_sha256")
            or upstream_spec.get("clean_rule")!="one-mask-pixel-eroded class1 physical area fraction >= threshold"
            or not np.isclose(upstream_spec.get("threshold",np.nan),.90,rtol=0,atol=1e-12)
            or upstream_spec.get("minimum_retained_tiles")!=300
            or "class0/uncovered area unknown" not in upstream_spec.get("projection","")):
        raise ValueError("Upstream projection/clean rule is missing or differs from the completed summary")
    audit_bytes=Path(audit_path).read_bytes()
    audit_sha=__import__("hashlib").sha256(audit_bytes).hexdigest()
    if audit_sha!=summary.get("patient_audit_sha256") or file_sha256(clean_cache)!=summary.get("cache_sha256"):
        raise ValueError("Completed GrandQC summary does not bind this audit/cache")
    audit=pd.read_csv(io.BytesIO(audit_bytes))
    for column in ("patient",eligible_column,geometry_column,"status","clean_threshold","minimum_retained_tiles",
                   "n_tiles","n_clean_retained","bag_sha256","mask_sha256"):
        if column not in audit:
            raise ValueError(f"GrandQC audit does not contain required field {column}")
    if audit.patient.duplicated().any():
        raise ValueError("GrandQC audit has duplicate patients")
    with np.load(clean_cache,allow_pickle=False) as cache:
        required={"patients","X","original_X","retained_counts","original_counts","bag_sha256","mask_sha256"}
        if not required<=set(cache.files):
            raise ValueError(f"Clean cache schema missing {required-set(cache.files)}")
        saved={name:cache[name].copy() for name in required}
    with np.load(original_cache,allow_pickle=False) as original:
        patients_full=original["patients"].astype(str)
        original_full=original["X"].copy()
    clean_patients=saved["patients"].astype(str)
    if not pd.Index(clean_patients).is_unique or not len(clean_patients):
        raise ValueError("Clean cache needs nonempty unique patient identifiers")
    if (not pd.Index(patients_full).is_unique or original_full.shape!=(len(patients_full),1024)
            or original_full.dtype!=np.float32 or not np.isfinite(original_full).all()):
        raise ValueError("Original mean cache must have unique patients and finite float32 feature vectors")
    expected=(exact_values(audit[eligible_column],eligible_values)
              &exact_values(audit[geometry_column],geometry_values)&audit.status.eq("clean_cache_eligible"))
    if set(clean_patients)!=set(audit.loc[expected,"patient"]):
        raise ValueError("Clean-cache cohort differs from explicitly geometry-validated eligible audit cases")
    audit_selected=audit.set_index("patient").loc[clean_patients]
    if (not np.allclose(audit_selected.clean_threshold.to_numpy(float),.90,rtol=0,atol=1e-12)
            or not audit_selected.minimum_retained_tiles.eq(300).all()):
        raise ValueError("Per-patient GrandQC thresholds differ from the completed configuration")
    if summary.get("n_selected")!=len(audit) or summary.get("n_sensitivity_eligible")!=len(clean_patients):
        raise ValueError("Completed summary cohort counts disagree with audit/cache")
    for name in ("X","original_X"):
        values=saved[name]
        if values.shape!=(len(clean_patients),1024) or values.dtype!=np.float32 or not np.isfinite(values).all():
            raise ValueError(f"Invalid clean cache {name} shape, type or values")
    for name in ("retained_counts","original_counts","bag_sha256","mask_sha256"):
        if saved[name].shape!=(len(clean_patients),):
            raise ValueError(f"Clean cache {name} does not align with the patient array")
    for name in ("retained_counts","original_counts"):
        if (not np.issubdtype(saved[name].dtype,np.number) or not np.isfinite(saved[name]).all()
                or not np.equal(saved[name],np.floor(saved[name])).all()):
            raise ValueError(f"Clean cache {name} must contain finite integer tile counts")
    if (saved["retained_counts"]<300).any() or (saved["retained_counts"]>saved["original_counts"]).any():
        raise ValueError("Every sensitivity case must have at least 300 retained original tiles")
    for cache_name,audit_name in [("retained_counts","n_clean_retained"),("original_counts","n_tiles"),
                                  ("bag_sha256","bag_sha256"),("mask_sha256","mask_sha256")]:
        if not np.array_equal(saved[cache_name],audit_selected[audit_name].to_numpy()):
            raise ValueError(f"GrandQC cache {cache_name} differs from its per-patient audit")
    for name in ("bag_sha256","mask_sha256"):
        if not all(len(value)==64 and all(char in "0123456789abcdef" for char in value.lower())
                   for value in saved[name].astype(str)):
            raise ValueError(f"Missing or malformed provenance hashes in {name}")
    if not set(clean_patients)<=set(patients_full):
        raise ValueError("Clean patients are not in the original mean-feature cache")
    baseline_audit=pd.read_csv(ORIGINAL_RUN/"input_audit/bag_inventory.csv").set_index("patient").loc[clean_patients]
    if (not np.array_equal(saved["bag_sha256"].astype(str),baseline_audit.sha256.to_numpy(str))
            or not np.array_equal(saved["original_counts"],baseline_audit.n_tiles.to_numpy())):
        raise ValueError("GrandQC bag identity/count differs from the original immutable bag audit")
    original_index={patient:i for i,patient in enumerate(patients_full)}
    reference=np.stack([original_full[original_index[p]] for p in clean_patients])
    max_difference=float(np.max(np.abs(saved["original_X"]-reference)))
    if not np.allclose(saved["original_X"],reference,rtol=1e-5,atol=1e-7):
        raise ValueError("GrandQC original means disagree with the original feature cache")
    # Preserve original manifest/cache patient order for both conditions.
    selected_order=[patient for patient in patients_full if patient in set(clean_patients)]
    lookup={patient:i for i,patient in enumerate(clean_patients)}
    index=np.array([lookup[patient] for patient in selected_order])
    selected_original=np.stack([original_full[original_index[p]] for p in selected_order])
    for name in saved:
        saved[name]=saved[name][index]
    saved["patients"]=np.asarray(selected_order)
    saved["reference_original_X"]=selected_original
    saved["max_original_mean_difference"]=max_difference
    saved["audit_bytes_sha256"]=audit_sha
    saved["audit_selected"]=audit.set_index("patient").loc[selected_order]
    saved["audit_total_n"]=len(audit)
    saved["summary"]=summary
    saved["upstream_spec"]=upstream_spec
    return saved


def check_mean_arithmetic(saved,tile_metrics_dir):
    """Independently recheck three deterministic cases from feature bags, never WSI bytes."""
    import h5py
    checks=[]
    for i in sorted({0,len(saved["patients"])//2,len(saved["patients"])-1}):
        patient=saved["patients"][i]
        path=Path(tile_metrics_dir)/f"{patient}.npz"
        with np.load(path,allow_pickle=False) as tile:
            indices=tile["clean90_indices"]
            if (indices.ndim!=1 or not np.issubdtype(indices.dtype,np.integer)
                    or len(np.unique(indices))!=len(indices)
                    or not np.array_equal(indices,np.flatnonzero(tile["clean_fraction_conservative"]>=.90))
                    or len(indices)!=saved["retained_counts"][i]):
                raise ValueError(f"Stored clean indices do not reproduce the threshold/count for {patient}")
            coordinates=tile["coords"].copy()
            source_file_id=str(tile["source_file_id"].item())
        bag_path=C.EMB_DIR/f"{patient}.h5"
        if file_sha256(bag_path)!=saved["bag_sha256"][i]:
            raise ValueError(f"Sampled source bag changed: {patient}")
        with h5py.File(bag_path,"r") as bag:
            if (source_file_id!=bag.attrs["file_id"]
                    or source_file_id!=saved["audit_selected"].loc[patient,"file_id"]
                    or not np.array_equal(coordinates,bag["coords"][:])):
                raise ValueError(f"Tile-metric/source-bag coordinate identity mismatch for {patient}")
            features=bag["emb"][:]
        if not len(indices) or indices.min()<0 or indices.max()>=len(features):
            raise ValueError("Clean tile index outside the original feature bag")
        expected=features[indices].mean(0)
        if not np.allclose(expected,saved["X"][i],rtol=1e-5,atol=1e-7):
            raise ValueError(f"Clean mean does not reproduce from retained vectors for {patient}")
        checks.append(dict(patient=patient,n_clean=len(indices),
            max_clean_mean_abs_difference=float(np.max(np.abs(expected-saved["X"][i]))),
            tile_metrics_sha256=file_sha256(path),bag_sha256=saved["bag_sha256"][i]))
    return checks


def run(clean_cache,audit_path,summary_path,output,eligible_column,eligible_values,
        geometry_column,geometry_values,original_cache=ORIGINAL_CACHE,B=1000):
    output=Path(output)
    if (output/"oof_predictions.csv").exists():
        raise FileExistsError("Completed sensitivity outputs are immutable; use a new output directory")
    saved=load_inputs(clean_cache,audit_path,summary_path,eligible_column,eligible_values,
                      geometry_column,geometry_values,original_cache)
    sampled_arithmetic=check_mean_arithmetic(saved,Path(clean_cache).parent/"tile_metrics")
    patients=saved["patients"]
    verify_labels(C.LABELS_CSV)
    labels=pd.read_csv(C.LABELS_CSV,index_col=0)
    covariates=pd.read_csv(ORIGINAL_RUN/"analysis_covariates.csv",index_col=0)
    if not labels.index.is_unique or not covariates.index.is_unique:
        raise ValueError("Labels/covariates have duplicate patient keys")
    y=labels.loc[patients,C.PRIMARY_LABEL].to_numpy(float)
    groups=covariates.loc[patients,"tss"].to_numpy(str)
    if not np.isfinite(y).all():
        raise ValueError("Frozen PT target missing in the selected cohort")
    assignments=pd.read_csv(ORIGINAL_RUN/"cv_assignments.csv",dtype={"tss":str})
    folds=restricted_outer_folds(patients,groups,assignments)
    output.mkdir(parents=True,exist_ok=True)
    source_paths=[Path(clean_cache),Path(audit_path),Path(summary_path),Path(original_cache),
        C.LABELS_CSV,ORIGINAL_RUN/"cv_assignments.csv",ORIGINAL_RUN/"analysis_covariates.csv",Path(__file__),
        Path(__file__).parent/"train_mil.py"]
    source_paths += [ORIGINAL_RUN/"input_audit/bag_inventory.csv",Path(summary_path).parent/"sensitivity_spec.json"]
    sources={str(path):file_sha256(path) for path in source_paths}
    sources[str(Path(audit_path))]=saved["audit_bytes_sha256"]
    spec=dict(created_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
        status="new retrospective artifact sensitivity after the original full-cohort results; not preregistration or external validation",
        target=C.PRIMARY_LABEL,target_sha256=verify_labels(C.LABELS_CSV),
        tissue_threshold=.90,min_clean_tiles=300,classes="class1 tissue only; class0 is excluded, never inferred as clean",
        eligibility_column=eligible_column,eligibility_values=list(eligible_values),
        geometry_column=geometry_column,geometry_values=list(geometry_values),
        geometry_scope="native source-grid/dimension compatibility; not independent proof of exact pixel registration",
        upstream_projection=saved["upstream_spec"],
        upstream_execution_scope=saved["summary"].get("execution_scope","not_recorded"),
        environment=dict(python=platform.python_version(),packages={name:importlib.metadata.version(name)
            for name in ["numpy","pandas","scipy","scikit-learn","h5py"]}),
        n_audited=saved["audit_total_n"],n_eligible=len(patients),n_sites=len(np.unique(groups)),
        total_original_tiles=int(saved["original_counts"].sum()),total_clean_tiles=int(saved["retained_counts"].sum()),
        original_mean_reference_max_abs_difference=saved["max_original_mean_difference"],
        conditions=["original pooled means","GrandQC-clean pooled means"],
        original_predictions_reused=False,original_25_outer_fold_identities_preserved=True,
        estimator=dict(feature_preprocessing="StandardScaler fit within each training fold",solver="lsqr",
            ridge_alphas=ALPHAS.tolist(),inner_cv="GroupKFold(3) on original TSS sites",
            scoring="neg_mean_squared_error",target_scaling="none"),
        bootstrap=dict(B=B,seed=0,unit="original TSS cluster",paired=True,refit_models=False),
        sources_sha256=sources)
    atomic_text(output/"analysis_spec.json",json.dumps(spec,indent=2)+"\n")
    assignments[assignments.patient.isin(patients)].to_csv(output/"restricted_outer_assignments.csv",index=False)
    saved["audit_selected"].reset_index().to_csv(output/"eligible_patient_audit.csv",index=False)
    pd.DataFrame(dict(patient=patients,tss=groups,original_tiles=saved["original_counts"],
        clean_tiles=saved["retained_counts"],bag_sha256=saved["bag_sha256"],mask_sha256=saved["mask_sha256"])).to_csv(
            output/"matched_cohort.csv",index=False)
    totals=np.zeros((len(patients),2));counts=np.zeros(len(patients),int)
    fold_rows,prediction_rows,inner_rows=[],[],[]
    conditions=[("original",saved["reference_original_X"]),("clean",saved["X"])]
    first_check=None
    for k,(repeat,fold,train,test) in enumerate(folds):
        fold_row=dict(repeat=repeat,fold=fold,n_train=len(train),n_test=len(test),
            n_train_sites=len(np.unique(groups[train])),n_test_sites=len(np.unique(groups[test])),
            status="fit" if len(test) else "empty_restricted_test_no_fit")
        if not len(test):
            fold_rows.append(fold_row);continue
        for inner_fold,(inner_train,inner_test) in enumerate(GroupKFold(3).split(np.zeros(len(train)),y[train],groups[train])):
            if set(groups[train][inner_train])&set(groups[train][inner_test]):
                raise ValueError("Site leakage in inner CV")
            inner_rows.extend(dict(repeat=repeat,fold=fold,inner_fold=inner_fold,patient=patients[train[i]],
                                   split="validation" if i in set(inner_test) else "training") for i in range(len(train)))
        for condition_index,(name,X) in enumerate(conditions):
            predictions,alpha,score=fit_condition(X,y,train,test,groups)
            if not np.isfinite(predictions).all():
                raise ValueError("Nonfinite sensitivity predictions")
            totals[test,condition_index]+=predictions
            fold_row[name+"_selected_alpha"]=alpha;fold_row[name+"_inner_neg_mse"]=score
            prediction_rows.extend(dict(patient=patients[i],repeat=repeat,fold=fold,condition=name,
                prediction=float(predictions[j]),target=float(y[i])) for j,i in enumerate(test))
            if first_check is None:
                from train_mil import fit_ridge
                reference=fit_ridge(X,y[:,None],train,test,"cpu",0,groups=groups)[0][:,0]
                if not np.allclose(reference,predictions,rtol=1e-10,atol=1e-10):
                    raise ValueError("Ridge helper no longer matches train_mil.fit_ridge")
                first_check=dict(fold=k,condition=name,max_abs_difference=float(np.max(np.abs(reference-predictions))))
        counts[test]+=1
        fold_rows.append(fold_row)
        print(f"[fold {k+1}/25] train={len(train)}, test={len(test)}; matched original/clean fits complete",flush=True)
    if not np.all(counts==5):
        raise ValueError("Every eligible patient must receive five OOF predictions per condition")
    predictions=totals/counts[:,None]
    oof=pd.DataFrame(dict(patient=patients,tss=groups,rna_pt=y,original_oof=predictions[:,0],clean_oof=predictions[:,1],
        prediction_count=counts,original_tiles=saved["original_counts"],clean_tiles=saved["retained_counts"]))
    oof.to_csv(output/"oof_predictions.csv",index=False)
    pd.DataFrame(prediction_rows).to_csv(output/"fold_predictions.csv",index=False)
    pd.DataFrame(fold_rows).to_csv(output/"fold_balance_and_tuning.csv",index=False)
    pd.DataFrame(inner_rows).to_csv(output/"inner_cv_assignments.csv",index=False)
    comparison=paired_site_bootstrap(y,predictions[:,0],predictions[:,1],groups,B)
    comparison.to_csv(output/"paired_comparison.csv",index=False)
    atomic_text(output/"paired_comparison.json",comparison.to_json(orient="records",indent=2)+"\n")
    atomic_text(output/"validation_checks.json",json.dumps(dict(original_helper_equivalence=first_check,
        independently_recomputed_clean_mean_samples=sampled_arithmetic,
        patient_and_site_disjoint=True,train_fold_preprocessing=True,all_patients_five_oof_predictions=True,
        exact_same_patients_both_conditions=True,original_bags_modified=False,svs_bytes_read=False),indent=2)+"\n")
    report=["# Matched-cohort artifact sensitivity", "",
        f"{len(patients)} native-grid-compatible cases across {len(np.unique(groups))} original TSS sites met the "
        "predefined eligibility rule: at least 300 original tiles with at least 90% GrandQC class1 tissue area. "
        "Class0 was excluded as unknown/unprocessed, not relabeled clean.", "",
        "Upstream execution scope: `"+saved["summary"].get("execution_scope","not_recorded")+"`. "
        "Only cases with completed cache/audit records are included; unprocessed or unavailable native "
        "geometry was not imputed and these cases are not the entire mounted-slide cohort.", "",
        "Geometry validation establishes compatibility with native dimensions, MPP and the official source grid. "
        "The released mask-generation commit is unknown, so this does not independently prove exact pixel "
        "registration. One-mask-pixel erosion guards small rounding errors, not segmentation error.", "",
        f"Among these cases, {int(saved['retained_counts'].sum())} of {int(saved['original_counts'].sum())} original "
        "tile vectors were retained. The frozen no-FBP1 RNA PT endpoint was unchanged.", "",
        comparison.to_markdown(index=False,floatfmt=".4g"), "",
        "Both original and clean pooled features were refitted on exactly the same selected patients. "
        "The original 25 outer site-fold identities were restricted to that cohort, and each training fold "
        "used the unchanged three-site-group inner CV, training-only StandardScaler, LSQR Ridge and alpha grid. "
        "Empty restricted test folds, if any, are explicitly recorded and not replaced by new splits.", "",
        "Differences are clean minus original. Positive differences in Spearman/R² favor the clean condition; "
        "negative MAE differences favor it. Site-cluster intervals are paired and conditional on the newly "
        "saved OOF predictions; the complete models were not refitted within the bootstrap.", "",
        "This is a new retrospective artifact sensitivity on a retained, selected subset. Its absolute "
        "correlation cannot be compared directly with the original full-510-patient model as evidence of "
        "improvement. Artifact filtering is not a measurement of tumor purity, benign PT fraction, or "
        "external validation. Eligibility/geometry/mask provenance and exact cohort counts are saved with this run."]
    report += ["", "Filtering also changes the number of averaged tile vectors. This paired analysis "
        "therefore describes the combined filtering/retention change and does not isolate a causal "
        "effect of artifact removal from tile-count or other selection effects."]
    atomic_text(output/"artifact_sensitivity_report.md","\n".join(report)+"\n")
    print(comparison.to_string(index=False))
    return comparison


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--clean-cache",type=Path,required=True)
    parser.add_argument("--audit",type=Path,required=True)
    parser.add_argument("--summary",type=Path,required=True)
    parser.add_argument("--eligible-column",required=True)
    parser.add_argument("--eligible-values",required=True)
    parser.add_argument("--geometry-column",required=True)
    parser.add_argument("--geometry-values",required=True)
    parser.add_argument("--original-cache",type=Path,default=ORIGINAL_CACHE)
    parser.add_argument("--output",type=Path,default=DEFAULT_OUTPUT)
    parser.add_argument("--bootstrap",type=int,default=1000)
    args=parser.parse_args()
    run(args.clean_cache,args.audit,args.summary,args.output,args.eligible_column,args.eligible_values.split(","),
        args.geometry_column,args.geometry_values.split(","),args.original_cache,args.bootstrap)


if __name__=="__main__":
    main()
