"""Probability-sampled review fields and weighted nuclear-profile measurements.

This module creates no tumor labels. A thumbnail rule defines sampling strata,
never eligibility; both strata have positive inclusion probability. Counts must
come from a separately documented human review. Fractions are 2D nuclear-profile
ratios, not DNA purity, cell-volume fractions, or unbiased 3D cell counts.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

COUNT_COLUMNS = ["tumor_nuclei", "benign_epithelial_nuclei", "other_nontumor_nuclei", "unknown_nuclei"]
POINT_CLASSES = ("tumor", "benign_proximal_tubule", "benign_kidney", "stroma_other", "necrosis", "artifact", "background", "unknown")


def stable_seed(review_id, seed=20261105):
    return int.from_bytes(hashlib.sha256(f"{seed}:{review_id}".encode()).digest()[:8], "little")


def plan_fields(width, height, mpp_x, mpp_y, thumbnail, review_id, *,
                frame_um=250., candidate_n=40, other_n=10, seed=20261105):
    """Tessellate the whole image, stratify, then SRS without replacement.

    Edge frames are clipped and retained. Random area points are uniform within
    sampled frames. Every frame in each nonempty stratum has positive pi.
    The finite-population unit is a frame, not a nucleus or a thumbnail pixel.
    """
    if (width <= 0 or height <= 0 or int(width) != width or int(height) != height
            or not all(math.isfinite(v) and v > 0 for v in (mpp_x, mpp_y, frame_um))):
        raise ValueError("Positive native dimensions and measured MPP required")
    if any(int(n) != n or n < 1 for n in (candidate_n, other_n)):
        raise ValueError("Both sampling strata require positive integer sample sizes")
    fw, fh = max(1, round(frame_um/mpp_x)), max(1, round(frame_um/mpp_y))
    thumb = np.asarray(thumbnail.convert("RGB"), dtype=float)/255
    if thumb.ndim != 3 or min(thumb.shape[:2]) < 1:
        raise ValueError("Invalid native thumbnail")
    mx, mn = thumb.max(2), thumb.min(2)
    saturation = (mx-mn)/np.maximum(mx, 1e-8)
    candidate = (thumb.mean(2) < 220/255) & (saturation > .05)
    records = []
    for y in range(0, int(height), fh):
        for x in range(0, int(width), fw):
            x1, y1 = min(x+fw, width), min(y+fh, height)
            tx0, ty0 = int(x/width*thumb.shape[1]), int(y/height*thumb.shape[0])
            tx1 = min(thumb.shape[1], max(tx0+1, math.ceil(x1/width*thumb.shape[1])))
            ty1 = min(thumb.shape[0], max(ty0+1, math.ceil(y1/height*thumb.shape[0])))
            fraction = float(candidate[ty0:ty1, tx0:tx1].mean())
            records.append(dict(frame_id=f"{review_id}_F{len(records)+1:06}",
                review_id=review_id, x=x, y=y, width=x1-x, height=y1-y,
                area_um2=(x1-x)*(y1-y)*mpp_x*mpp_y,
                stratum="candidate" if fraction >= .1 else "other",
                thumbnail_candidate_fraction=fraction))
    population = pd.DataFrame(records)
    # Separate streams prevent display-point changes from changing sampled frames.
    streams = np.random.SeedSequence(stable_seed(review_id, seed)).spawn(2)
    rng, point_rng = [np.random.default_rng(s) for s in streams]
    selected = []
    for stratum, n in (("candidate", candidate_n), ("other", other_n)):
        indices = population.index[population.stratum.eq(stratum)].to_numpy()
        if not len(indices):
            continue
        n = min(int(n), len(indices))
        population.loc[indices, "population_n"] = len(indices)
        population.loc[indices, "sample_n"] = n
        population.loc[indices, "inclusion_probability"] = n/len(indices)
        selected.extend(rng.choice(indices, n, replace=False).tolist())
    population["selected"] = population.index.isin(selected)
    sample = population.loc[population.selected].copy().reset_index(drop=True)
    sample["point_x"] = sample.x + point_rng.random(len(sample))*sample.width
    sample["point_y"] = sample.y + point_rng.random(len(sample))*sample.height
    sample["review_status"] = "not_reviewed"
    sample["reviewer_id"] = ""
    sample["reviewer_type"] = ""
    sample["reviewer_role"] = ""
    sample["nuclei_evaluable"] = ""  # true/false; unavailable != zero nuclei
    for column in COUNT_COLUMNS:
        sample[column] = np.nan
    sample["point_class"] = ""
    sample["review_notes"] = ""
    return population, sample


def field_geojson(sample):
    features = []
    for r in sample.itertuples():
        ring = [[r.x,r.y],[r.x+r.width,r.y],[r.x+r.width,r.y+r.height],
                [r.x,r.y+r.height],[r.x,r.y]]
        features.append(dict(type="Feature", id=r.frame_id,
            properties=dict(objectType="annotation", name=r.frame_id,
                purpose="sampling_frame_not_tissue_annotation", stratum=r.stratum,
                inclusion_probability=r.inclusion_probability),
            geometry=dict(type="Polygon", coordinates=[ring])))
    return dict(type="FeatureCollection", features=features)


def _accepted_bool(value):
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, str) and value.lower() in ("true", "false"):
        return value.lower() == "true"
    raise ValueError("nuclei_evaluable must explicitly be true or false")


def measure_counts(plan, reviewed):
    """Validate a COMPLETE human-reviewed sample and estimate HT ratios.

    No missing frames, altered selection metadata, fractional counts, or invented
    zeroes are accepted. No generic slide_purity field is emitted. Returning a
    measurement does not establish expert competence or independent validation.
    """
    if plan.frame_id.duplicated().any() or reviewed.frame_id.duplicated().any():
        raise ValueError("Duplicate frame IDs")
    if set(plan.frame_id) != set(reviewed.frame_id):
        raise ValueError("Review must include every planned frame exactly once")
    a = plan.set_index("frame_id").sort_index()
    b = reviewed.set_index("frame_id").sort_index()
    for col in ("review_id", "stratum", "x", "y", "width", "height", "area_um2",
                "population_n", "sample_n", "inclusion_probability", "point_x", "point_y"):
        if not a[col].equals(b[col]):
            # CSV serialization can differ by one rounding ULP, never by geometry.
            if pd.api.types.is_numeric_dtype(a[col]) and np.allclose(a[col], b[col], rtol=1e-12, atol=1e-9):
                continue
            raise ValueError(f"Sampling plan changed: {col}")
    if a.review_id.nunique() != 1:
        raise ValueError("Measure one slide at a time")
    if not b.review_status.isin(["reviewed", "validated"]).all():
        raise ValueError("Every selected frame must have explicit review status")
    if b.reviewer_id.fillna("").astype(str).str.strip().eq("").any():
        raise ValueError("Actual reviewer IDs required")
    if not b.reviewer_type.eq("human").all() or not b.reviewer_role.isin(["pathologist","expert_pathology_reviewer"]).all():
        raise ValueError("Nuclear and benign PT classifications require a qualified human pathology reviewer")
    for stratum, group in a.groupby("stratum"):
        nh, Nh = len(group), group.population_n.iloc[0]
        if (not group.population_n.eq(Nh).all() or Nh < nh or int(Nh) != Nh
                or not group.sample_n.eq(nh).all()
                or not np.allclose(group.inclusion_probability, nh/Nh)):
            raise ValueError(f"Inconsistent finite population: {stratum}")
    if not b.point_class.isin(POINT_CLASSES).all():
        raise ValueError("Every random point needs an allowed area class, including unknown")
    evaluable = b.nuclei_evaluable.map(_accepted_bool)
    counts = b[COUNT_COLUMNS].apply(pd.to_numeric, errors="raise")
    if not np.isfinite(counts.loc[evaluable].to_numpy()).all() or (counts < 0).any().any() or ((counts % 1 != 0) & counts.notna()).any().any():
        raise ValueError("All counts must be observed nonnegative integers")
    if counts.loc[~evaluable].notna().any().any():
        raise ValueError("Unassessable fields require missing counts, never invented zeroes")
    counts = counts.fillna(0)  # Only for observed-total algebra; missing fields block ratios below.
    weights = 1/a.inclusion_probability
    totals = counts.mul(weights, axis=0).sum()
    total = float(totals.sum())
    unknown = float(totals.unknown_nuclei)
    # Unknown nuclear identities remain in the denominator. Unreadable fields are
    # a different problem: no finite bound on their unobserved nuclear density.
    all_evaluable = bool(evaluable.all())
    nuclear_fraction = float(totals.tumor_nuclei/total) if total and all_evaluable else None
    area_weight = a.area_um2*weights
    known_area = area_weight[b.point_class.ne("background")].sum()
    area = {c: float(area_weight[b.point_class.eq(c)].sum()) for c in POINT_CLASSES}
    # Stratified SRS linearization variance; no pretend precision for n=1<N.
    variance = 0.
    variance_available = bool(total and all_evaluable)
    if variance_available:
        residual = counts.tumor_nuclei - nuclear_fraction*counts.sum(axis=1)
        for _, group in a.groupby("stratum"):
            n, N = len(group), float(group.population_n.iloc[0])
            if n == N:
                continue
            if n < 2:
                variance_available = False
                break
            variance += N*N*(1-n/N)*float(residual.loc[group.index].var(ddof=1))/n/total**2
    noncensus = any(len(g) < g.population_n.iloc[0] for _,g in a.groupby("stratum"))
    degenerate = variance_available and noncensus and variance <= 0
    se = math.sqrt(max(0., variance)) if variance_available and not degenerate else None
    uncertainty_status = ("degenerate_sample_variance_in_noncensus_sample" if degenerate else
                          "approximate_lower_bound_sampling_uncertainty" if se is not None else "unavailable")
    return dict(review_id=a.review_id.iloc[0], status="submitted_count_measurement_reviewer_evidence_not_checked",
        n_frames=len(a), n_unassessable_frames=int((~evaluable).sum()), reviewer_ids=sorted(b.reviewer_id.unique()),
        weighted_observed_nuclear_profile_totals=totals.to_dict(),
        tumor_nuclear_profile_fraction_lower=nuclear_fraction,
        tumor_nuclear_profile_fraction_upper=float((totals.tumor_nuclei+unknown)/total) if total and all_evaluable else None,
        unknown_nuclear_profile_fraction=float(unknown/total) if total and all_evaluable else None,
        nuclear_lower_bound_linearization_se=se,
        uncertainty_status=uncertainty_status,
        nuclear_lower_bound_approximate_95ci=[max(0.,nuclear_fraction-1.96*se),min(1.,nuclear_fraction+1.96*se)] if se is not None else None,
        area_ht_um2=area,
        tumor_point_area_fraction_lower=area["tumor"]/known_area if known_area else None,
        tumor_point_area_fraction_upper=(area["tumor"]+area["unknown"])/known_area if known_area else None,
        benign_pt_point_area_fraction_lower=area["benign_proximal_tubule"]/known_area if known_area else None,
        benign_pt_point_area_fraction_upper=(area["benign_proximal_tubule"]+area["unknown"])/known_area if known_area else None,
        area_denominator="estimated non-background image area, including necrosis/artifact/unknown; not viable nuclei",
        caveats=["Ratio of HT totals is not exactly unbiased; approximate CI may fail with sparse fields/rare tumor.",
                 "The lower-bound CI treats unknown identities as non-tumor; it is not a CI for the latent true tumor fraction.",
                 "No whole-slide nuclear fraction is emitted when any field has unassessable nuclear profiles.",
                 "2D nuclear profiles are not 3D cells or DNA purity; unknown-class bounds do not cover unreadable fields."])


def main(argv=None):
    import argparse
    from contracts import file_sha256
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan",type=Path,required=True)
    parser.add_argument("--reviewed",type=Path,required=True)
    parser.add_argument("--receipt",type=Path,required=True)
    parser.add_argument("--review-metadata",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args(argv)
    receipt = json.loads(args.receipt.read_text())
    relative = str(args.plan.resolve().relative_to(args.receipt.resolve().parent))
    if receipt["output_sha256"].get(relative) != file_sha256(args.plan):
        raise ValueError("Sampling plan no longer matches frozen packet receipt")
    result = measure_counts(pd.read_csv(args.plan),pd.read_csv(args.reviewed))
    metadata = json.loads(args.review_metadata.read_text())
    if (metadata.get("schema_version") != "nuclear_count_review_v1" or metadata.get("review_id") != result["review_id"]
            or metadata.get("status") != "reviewed" or metadata.get("reviewer_type") != "human"
            or metadata.get("reviewer_role") not in ("pathologist","expert_pathology_reviewer")
            or result["reviewer_ids"] != [metadata.get("reviewer_id")]
            or not str(metadata.get("annotation_method","")).strip()
            or any(type(metadata.get(k)) is not bool for k in ("blinded_to_rna","blinded_to_outcomes"))):
        raise ValueError("Complete human review metadata, actual blinding flags, and method required")
    evidence = metadata.get("evidence_files",[])
    reviewed_evidence_found = False
    for item in evidence:
        path = Path(item["path"])
        path = path if path.is_absolute() else args.review_metadata.parent/path
        if item["sha256"] != file_sha256(path):
            raise ValueError("Count review evidence hash mismatch")
        reviewed_evidence_found |= path.resolve() == args.reviewed.resolve()
    if not reviewed_evidence_found:
        raise ValueError("Human review metadata must include hashed reviewed count CSV evidence")
    result["status"] = "documented_human_review_measurement_not_independent_validation"
    result["review_metadata"] = metadata
    result["source_sha256"] = {str(p.resolve()):file_sha256(p) for p in (args.plan,args.reviewed,args.receipt,args.review_metadata,Path(__file__))}
    with args.output.open("x") as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
