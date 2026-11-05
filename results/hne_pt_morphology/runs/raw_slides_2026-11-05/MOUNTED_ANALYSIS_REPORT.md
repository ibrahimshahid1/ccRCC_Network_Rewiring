# Mounted-slide analysis — November 5, 2026

The mounted archive contains **197 SVS files matching the frozen GDC sizes** (176.10 GB),
plus two partial downloads. These are sufficient to continue the current QC and artifact
sensitivity. Full byte-integrity verification remains incomplete. All source-drive files
were read-only and left unchanged; original labels, embeddings and completed model outputs
were preserved.

## What completed

| Check or analysis | Completed scope | Result |
|---|---|---|
| Live raw-file inventory | 197 of 510 selected slides; 15 of 18 TSS sites | Size matched; two partial files excluded |
| Native image inspection | 59 slides / 1,416 actual sampled tiles | Native MPP matched bag metadata; all 1,000 stored coordinate footprints per inspected slide were in bounds; sampled tiles read successfully |
| Preselected availability pilot | 25 of 25 slides across 15 sites completed | 18 used native drive reads; seven used verified GDC working copies; the original separate 25-slide pilot is unchanged |
| Full-file MD5 | Two original-drive files and seven fresh GDC working copies | All nine matched frozen GDC MD5; the other original-drive files remain unverified |
| Published GrandQC mask identity | 504 of 510 exact identities | Includes six uniquely identified full-stem/UUID annotation wrappers; six remain unmatched |
| Native-grid-compatible mask audit | 76 OpenSlide-anchored cases | A separate first-IFD-only case remains excluded pending crosscheck |
| Matched artifact sensitivity | 76 cases, 15 sites, 25 outer folds per condition | Original and filtered pooled Ridge models refitted on identical patients and saved site-fold identities |

## New result: artifact filtering did not clearly change PT recovery

The final original and filtered models both used the same **76 eligible cases**. Original
pooled means gave **Spearman 0.455** (conditional site-bootstrap 95% CI 0.206–0.612);
filtered pooled means gave **0.450** (0.202–0.617). The paired change was
**−0.005 [−0.025, +0.019]**. R² changed from 0.237 to 0.231; the paired R² interval also
spanned zero. This is inconclusive evidence of a difference, rather than proof that
artifacts have no effect.

The fixed rule retained **65,942 of 76,000 original tile vectors** (median 883.5, minimum 642).
It required at least 90% GrandQC tissue-class area after one-mask-pixel erosion and at least
300 retained vectors per patient. Filtering changes both composition and tile count, so
this does not isolate a causal artifact-removal effect. Both conditions used identical
patients, the original 25 site-fold identities, training-fold scaling and three-group inner
CV. First-fit predictions matched the existing Ridge implementation; three independently
recomputed clean means matched their cache. The earlier 69-case result remains in
`artifact_sensitivity/`; it was not substituted or discarded based on performance.

![Mounted-slide results](mounted_analysis_pilot_completed.png)

This is a retrospective diagnostic on a selected subset. Its absolute performance cannot
be compared with the original 510-case model as evidence of improvement or degradation.
Intervals condition on saved OOF predictions; the bootstrap does not refit the heads.

## Retained-cohort context

The existing full-cohort model's fixed OOF predictions have ρ=0.513 [0.369,0.597] on the
197 retained cases and ρ=0.455 [0.360,0.559] on the other 313. These are conditional subgroup
summaries of existing predictions, not newly held-out validation. Retention differs by site
(total-variation distance 0.154), and the PT standardized mean difference is −0.176. The
retained subset cannot simply be assumed representative. AS, GK and T7 are absent.

## QC correction implemented

In the 1,416 native sampled tiles, 38.7% triggered the simple blue/green color flag, 5.4%
the low-foreground flag and 0.3% the low-focus metric. These are heuristic triggers, not
artifact prevalence estimates. Visual spot checks show that blue/purple stained tissue
can trigger the former pen-color rule and clear cytoplasm can trigger foreground rules.
Future extraction now records all these flags but **does not filter on them by default**.
Explicit `CCRCC_APPLY_HEURISTIC_QC=1` remains an unvalidated opt-in. Original bags were not
filtered or rewritten. Software checks: **21 regression tests passed**.

GrandQC's released masks are a stronger independent artifact diagnostic, but class1 means
**tissue without detected listed artifacts**, not benign tissue or tumor. Class0/uncovered
area was treated as unknown. Native width/height, MPP and official grid compatibility were
checked before using a case. The released generation commit is unknown, so those checks
are not independent proof of exact pixel registration. Erosion guards small boundary
rounding, not segmentation error. This analysis supplies no tumor-purity estimates.

## External-read problem and completed workaround

Finder and quick first/last 1 MiB reads were responsive, but a native read of TCGA-BP-4981
timed out at 45 seconds and a sequential local copy timed out at 75 seconds after 32 MiB.
Those observations do not identify a hardware fault or prove file corruption.

A fresh GDC copy of the same slide matched the expected MD5 and passed the native tile
check in **0.8 seconds** from local storage. Six additional targeted working copies completed
the same 25-case availability pilot. All seven copies (7.16 GB) passed the frozen byte-size
and MD5 checks before reading; subsequent native checks took roughly 0.6–0.8 seconds per
case. This bypassed the external-drive read path without changing patient/slide identity.
Original-drive files were never overwritten, deleted or relabeled as checksum-verified.

The working-copy receipts and paths are in `gdc_working_copies/`. The final pilot has
25 successful native coordinate/MPP/sample-read checks across 15 sites; the combined
completed native spot checks cover 59 slides / 1,416 tiles. Full byte checks on all 197
original-drive files remain pending. A timed, per-slide worker and resumable/checksum-verified
working cache now prevent a single stalled read or dropped GDC connection from silently
completing the whole QC job. The initial incomplete local copy was never used.

`missing_original_pilot_gdc.tsv` still lists 19 original-pilot targets absent from the drive
snapshot (19.15GB). The completed 25-case availability pilot is a separate diagnostic,
selected using file/site availability without RNA/outcomes. No bulk cohort download was
performed. Full native verification should resume on a stable read path before treating
all 197 originals as verified.

## Histology notes requiring review

Six exact-identity GrandQC mask filenames carry provider notes such as `PRCC`, `CHR_RCC`
or `ONCOCYTOMA`. They are **unverified provider filename annotations**, not accepted diagnoses.
The available original clinical metadata labels the relevant records ccRCC. The discrepancy
is recorded in `provider_note_review_flags.csv` for expert reconciliation; no patient was
reclassified or removed on this basis. Keep such notes separate from initially blinded
review materials to reduce anchoring.

## Next analysis step

Establish reviewed exact-slide
malignant/benign/artifact annotations, then expand byte verification and the paired sensitivity to the remaining
readable cases. The proposed purity-controlled H2 still requires validated exact-slide
purity. Artifact masks cannot supply it. External image validation remains a separate step.

The source masks are the authors' [GrandQC TCGA masks](https://zenodo.org/records/14041578),
with [official implementation](https://github.com/cpath-ukk/grandqc). KIRC.tar was 555,100,160
bytes and matched published MD5 `a8ce1fe58e5c0b51b4884438990b9dae`; acquisition metadata and
file hashes are preserved under `data/external/grandqc/` and the run receipts. The sensitivity used precomputed masks and existing embeddings, without new segmentation-model inference or cloud processing.

Detailed outputs: `cohort_analysis/retained_cohort_report.md`,
`artifact_sensitivity_pilot_completed/artifact_sensitivity_report.md`, `grandqc_pilot_completed/`,
`native_qc_completed.csv`, `native_tile_diagnostics_completed.csv`, `regression_tests.txt`,
and `drive_io_status.json`. Tile contact sheets are under
`data/processed/raw_slides_2026-11-05/review_panels/` and the CSV records their exact paths.
