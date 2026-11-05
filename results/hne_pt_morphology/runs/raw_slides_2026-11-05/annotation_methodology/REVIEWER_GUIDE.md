# Reviewer guide: exact-slide engineering pilot

**Optional future workflow.** The user subsequently chose to continue with fully automated analysis because no qualified reviewer is available. These instructions remain for a future reference study; they are not a dependency of the current automated texture sensitivity. See `AUTOMATED_METHODS.md` for the active workflow.

**All current forms are unannotated.** This packet tests a review process and sampling design; it does not contain accepted tumor or benign labels. Please establish the compartment rubric and review burden before expanding the study.

## Materials and blinding

The coordinator supplies only `review_packet_v1/reviewer/` and the matching pixel folder `data/processed/raw_slides_2026-11-05/annotation_review_v1/`. The owner-only folder, RNA, molecular purity, image predictions, outcomes, disagreement lists and provider filename notes must remain unavailable during the initial reference read. Images use opaque IDs. Embedded WSI metadata may still identify TCGA cases, so this is not complete anonymization.

The slide manifest lists 25 IDs. Seven have local full slides and 50 probability-sampled fields each. The other 18 have empty annotation templates only: do not estimate whole-slide composition from their former QC contact sheets. Full-slide files are hardlinks to checksum-verified inputs; open them read-only and save annotations separately.

## Open and record the review

1. Record the reviewer name/ID, pathology qualification, date, installed QuPath version, actual access to RNA/outcomes/model proposals, and the agreed rubric. Blank/unknown is not the same as blinded. If information was seen, record it honestly.
2. Create a local QuPath project and add `slides/Rxxx.svs`. Check the opaque image ID and native calibration against the supplied plan. Keep project files and `.qpdata` as evidence. Do not overwrite SVS files.
3. Import the corresponding `Rxxx.frames.geojson` and `Rxxx.points.geojson` as navigation guides. These are sampling geometry, not tissue labels. QuPath round-trip import must first be checked in the installed version: one known rectangle/point should land at the saved native coordinates. The pipeline's numeric tests do not establish GUI compatibility.
4. Copy the blank count form to a new `Rxxx.reviewed_counts.csv`. Keep the original `.plan.csv` and blank form unchanged. Use the full slide for morphology; field PNGs are native-resolution supporting views.

## Count the nuclear profiles

Each frame PNG includes a 25-micrometre context halo. `image_x/y`, `inner_frame_offset_x/y`, `width/height` identify the counted inner rectangle. Count only nuclear profiles whose centroid falls inside `[x,x+width) x [y,y+height)`. This half-open rule assigns shared boundaries consistently. Use slide context if the centroid is difficult to judge.

For every selected frame, record:

- `tumor_nuclei`: viable neoplastic nuclear profiles.
- `benign_epithelial_nuclei`: viable non-neoplastic epithelial profiles, not limited to PT.
- `other_nontumor_nuclei`: immune, fibrovascular and other viable non-neoplastic profiles.
- `unknown_nuclei`: evaluable nuclear profiles with uncertain identity.
- `nuclei_evaluable`: true if the field can be assessed, including an empty background field; false if counts cannot be assessed. When false, leave **all four counts missing**. When an assessable field is empty, enter observed zeroes.
- `review_status=reviewed`, actual `reviewer_id`, `reviewer_type=human`, and `reviewer_role=pathologist` or `expert_pathology_reviewer`.

Do not call every nucleus in a tumor region neoplastic. Do not count red blood cells, luminal space, debris or identifiable necrotic remnants as viable nuclear profiles. Do not replace selected fields with clearer examples. Use notes for ambiguity, artifacts and review time. If this workload is impractical, stop and document the feasibility issue before a new sampling version is created.

## Classify the area point and optional regions

At the fixed random point for each field, set exactly one `point_class`: `tumor`, `benign_proximal_tubule`, `benign_kidney`, `stroma_other`, `necrosis`, `artifact`, `background`, or `unknown`. Do not relocate the point. `point_x/y` are native coordinates; subtract `image_x/y` to find the point in the PNG. A point may lie over a lumen, so follow the agreed compartment convention rather than treating every white pixel as background.

The initial convention is anatomical compartment area: an identifiable benign PT profile includes its enclosed lumen; tumor includes viable malignant epithelial regions and intracellular clear space, excluding separately delineable stromal tracts and necrosis. Intervening non-epithelial tissue is stroma/other. Background lies outside tissue. Uncertain PT identity stays benign-kidney unspecified or unknown. Finalize or revise this convention **before** accepted labels and record any version change.

For optional tissue polygons, use the seven leaf tissue classes above excluding background. Export only these tissue polygons to `Rxxx.annotations.geojson`; exclude sampling frames/points and any unclassified parent outline. Keep all coordinates at native full resolution. Subtract nested PT from any parent benign-kidney polygon so leaf classes do not overlap. A separate reference-tissue outline plus complete partition is necessary before any whole-tissue area claim. Otherwise retain `selected_regions` scope. Never convert polygon area into nuclei fraction.

## Return evidence

Return the new count CSV, tissue GeoJSON if made, QuPath project/`.qpdata`, rubric/version, review notes and actual blinding statement. Preserve original independent reads and store adjudication as an additional record. A future second reader should receive the same unlabelled materials without the first reader's classifications. A single read is reviewed evidence, not independent-reader validation.

The coordinator hashes the actual evidence, completes the exact-slide metadata and runs ingestion. Empty fields and uncertain classes must not be filled by a language model. No annotation or measurement is automatically copied into primary H2.

## Coordinator: count ingestion

Use a new sidecar with this schema; replace blank fields only with actual review records. `status` remains `draft` until review occurs.

```json
{
  "schema_version": "nuclear_count_review_v1",
  "review_id": "",
  "status": "draft",
  "reviewer_type": null,
  "reviewer_id": "",
  "reviewer_role": "",
  "blinded_to_rna": null,
  "blinded_to_outcomes": null,
  "annotation_method": "",
  "evidence_files": []
}
```

For completed review, use status `reviewed`, a human expert role, actual boolean blinding flags, and evidence entries `{"path":"relative/or/absolute/path","sha256":"actual SHA256"}` including the reviewed count CSV. Hashes establish file identity, not truth of the labels. False blinding is preserved; it must not be represented as blinded reference evidence.

From the repository root, after review:

```bash
.venv/bin/python hne_pipeline/annotation_sampling.py \
  --plan results/hne_pt_morphology/runs/raw_slides_2026-11-05/annotation_methodology/review_packet_v1/reviewer/sampling/Rxxx.plan.csv \
  --reviewed /absolute/path/Rxxx.reviewed_counts.csv \
  --review-metadata /absolute/path/Rxxx.count_review.json \
  --receipt results/hne_pt_morphology/runs/raw_slides_2026-11-05/annotation_methodology/review_packet_v1/packet_receipt.json \
  --output /absolute/path/Rxxx.count_measurement.json
```

Dense-polygon ingestion uses the owner sidecar, with actual review fields/evidence added in a new version:

```bash
.venv/bin/python -m hne_pipeline.slide_annotations \
  --geojson /absolute/path/Rxxx.annotations.geojson \
  --metadata /absolute/path/Rxxx.area_review.json \
  --output /absolute/path/Rxxx.area_measurement.json
```

These commands reject missing/inconsistent evidence and write new result files. Nuclear count results, point-area results and polygon-area results have different denominators and must retain their explicit names. See [the methods](ANNOTATION_METHODS.md) for weighting, uncertainty and validation requirements.
