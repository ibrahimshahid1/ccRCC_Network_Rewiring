import numpy as np
import pandas as pd
import pytest
import hashlib
import json
from PIL import Image

from annotation_sampling import COUNT_COLUMNS, main, measure_counts, plan_fields


def make_plan():
    image = Image.new("RGB",(20,10),"white")
    image.paste((130,60,160),(0,0,10,10))
    return plan_fields(2000,1000,.5,.5,image,"R001",frame_um=250,candidate_n=2,other_n=1)


def complete(plan):
    result = plan.copy()
    result["review_status"] = "reviewed"
    result["reviewer_id"] = "synthetic_test_reviewer"
    result["reviewer_type"] = "human"
    result["reviewer_role"] = "pathologist"
    result["nuclei_evaluable"] = True
    result["point_class"] = "tumor"
    for c in COUNT_COLUMNS:
        result[c] = 0
    return result


def test_both_strata_positive_probability_and_reproducible():
    population, sample = make_plan()
    assert set(sample.stratum) == {"candidate","other"}
    assert (population.inclusion_probability > 0).all()
    assert len(sample) == 3
    assert population.area_um2.sum() == 2000*1000*.5*.5
    pd.testing.assert_frame_equal(sample,make_plan()[1])
    assert ((sample.point_x >= sample.x) & (sample.point_x < sample.x+sample.width)).all()
    assert ((sample.point_y >= sample.y) & (sample.point_y < sample.y+sample.height)).all()


def test_weighted_count_ratio_is_not_mean_of_field_fractions():
    _, plan = make_plan()
    reviewed = complete(plan)
    candidate = reviewed.stratum.eq("candidate")
    reviewed.loc[candidate,"tumor_nuclei"] = 10
    reviewed.loc[~candidate,"other_nontumor_nuclei"] = 100
    reviewed.loc[~candidate,"point_class"] = "background"
    result = measure_counts(plan,reviewed)
    # Each stratum contains four frames. pi(candidate)=.5, pi(other)=.25.
    assert result["weighted_observed_nuclear_profile_totals"]["tumor_nuclei"] == 40
    assert result["weighted_observed_nuclear_profile_totals"]["other_nontumor_nuclei"] == 400
    assert result["tumor_nuclear_profile_fraction_lower"] == pytest.approx(40/440)
    assert result["nuclear_lower_bound_approximate_95ci"] is None  # n=1 < N in other stratum


def test_missing_unreadable_unknown_and_zero_are_distinct():
    _, plan = make_plan()
    reviewed = complete(plan)
    with pytest.raises(ValueError, match="every planned frame"):
        measure_counts(plan,reviewed.iloc[:-1])
    reviewed["tumor_nuclei"] = 2
    reviewed["unknown_nuclei"] = 2
    result = measure_counts(plan,reviewed)
    assert result["tumor_nuclear_profile_fraction_lower"] == .5
    assert result["tumor_nuclear_profile_fraction_upper"] == 1
    reviewed.loc[0,COUNT_COLUMNS] = np.nan
    reviewed.loc[0,"nuclei_evaluable"] = False
    result = measure_counts(plan,reviewed)
    assert result["tumor_nuclear_profile_fraction_lower"] is None
    assert result["n_unassessable_frames"] == 1
    reviewed["nuclei_evaluable"] = True
    reviewed[COUNT_COLUMNS] = 0
    assert measure_counts(plan,reviewed)["tumor_nuclear_profile_fraction_lower"] is None


def test_fractional_negative_changed_geometry_and_unreviewed_rejected():
    _, plan = make_plan()
    for column,value in [("tumor_nuclei",.5),("tumor_nuclei",-1),("x",1),("review_status","draft")]:
        reviewed = complete(plan)
        if column == "tumor_nuclei":
            reviewed[column] = reviewed[column].astype(float)
        reviewed.loc[0,column] = value
        with pytest.raises(ValueError):
            measure_counts(plan,reviewed)


def test_boundary_frames_remain_in_population():
    population, sample = plan_fields(1200,700,.5,.5,Image.new("RGB",(10,10),"white"),"R002",candidate_n=1,other_n=99)
    assert len(population) == len(sample) == 6
    assert population.area_um2.sum() == 1200*700*.5*.5
    assert (population.inclusion_probability == 1).all()
    assert (population.width < 500).any() and (population.height < 500).any()
    reviewed = complete(sample)
    reviewed["tumor_nuclei"] = 1
    assert measure_counts(sample,reviewed)["nuclear_lower_bound_linearization_se"] == 0


def test_zero_sample_variance_does_not_claim_zero_uncertainty():
    _,plan = make_plan()
    reviewed = complete(plan)
    reviewed["other_nontumor_nuclei"] = 100
    # n=1 stratum prevents variance regardless of its zero observed tumors.
    assert measure_counts(plan,reviewed)["nuclear_lower_bound_approximate_95ci"] is None
    population,plan = plan_fields(2000,1000,.5,.5,Image.new("RGB",(20,10),"white"),"R003",other_n=3)
    reviewed = complete(plan)
    reviewed["other_nontumor_nuclei"] = 100
    result = measure_counts(plan,reviewed)
    assert result["nuclear_lower_bound_approximate_95ci"] is None
    assert result["uncertainty_status"] == "degenerate_sample_variance_in_noncensus_sample"


def test_count_cli_requires_immutable_plan_and_hashed_human_evidence(tmp_path):
    _, plan = make_plan()
    reviewed = complete(plan)
    reviewed["tumor_nuclei"] = 10
    plan_path, counts_path = tmp_path/"plan.csv", tmp_path/"counts.csv"
    plan.to_csv(plan_path,index=False)
    reviewed.to_csv(counts_path,index=False)
    sha = lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    receipt = tmp_path/"receipt.json"
    receipt.write_text(json.dumps({"output_sha256":{"plan.csv":sha(plan_path)}}))
    metadata = dict(schema_version="nuclear_count_review_v1", review_id="R001", status="reviewed",
        reviewer_type="human", reviewer_role="pathologist", reviewer_id="synthetic_test_reviewer",
        annotation_method="Synthetic test; not a real pathology review", blinded_to_rna=True,
        blinded_to_outcomes=False, evidence_files=[dict(path="counts.csv",sha256=sha(counts_path))])
    meta_path = tmp_path/"review.json"
    meta_path.write_text(json.dumps(metadata))
    output = tmp_path/"measurement.json"
    args = ["--plan",str(plan_path),"--reviewed",str(counts_path),"--receipt",str(receipt),
            "--review-metadata",str(meta_path),"--output",str(output)]
    main(args)
    result = json.loads(output.read_text())
    assert result["status"] == "documented_human_review_measurement_not_independent_validation"
    assert result["review_metadata"]["blinded_to_outcomes"] is False
    with pytest.raises(FileExistsError):
        main(args)
    metadata["evidence_files"][0]["sha256"] = "0"*64
    meta_path.write_text(json.dumps(metadata))
    with pytest.raises(ValueError,match="evidence hash"):
        main(args)
    plan_path.write_text(plan_path.read_text()+"\n")
    with pytest.raises(ValueError,match="frozen packet"):
        main(args)
