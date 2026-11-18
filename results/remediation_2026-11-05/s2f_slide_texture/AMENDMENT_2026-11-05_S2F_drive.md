# S2F amendment: load limits on the external drive, 2026-11-05 evening

Written after 9 slides had finished and a tenth had started, with no class share read and no analysis run, so this change is not informed by any result.

Reason. The drive read at about 1 to 4 MB/s under one reader (iostat, tps 1 to 4), with the process in uninterruptible wait. `results/hne_pt_morphology/runs/raw_slides_2026-11-05/drive_io_status.json` records `external_sustained_reads_unresolved` from an earlier run the same day, and states that this does not establish drive failure or file corruption. That file was not read before the specification was written, which was an oversight. The drive is USB (Toshiba DT01ACA100) and also holds the user's unrelated personal files, so sustained reading should be limited until the user has looked at it. No I/O errors appeared in the system log in the checked window.

Changes.
1. Whole-file MD5 and the test-time flip sensitivity stop after the first 9 slides (the specification said 10; the tenth read was stopped). All 9 checked slides match GDC. Later slides rely on matching size (inventory), `file_id` match with the embedding file, successful decode of every tile, and coordinates in bounds, and are reported as MD5 not checked.
2. Remaining slides are processed in a fixed random order (seed 20261105), so that an early stop does not depend on file order, which clusters by site.
3. Stop rule: stop at 100 slides in total, or 4 hours after this restart, or if a slide takes more than 15 minutes, or at any logged I/O error on the volume, whichever comes first.
4. The analyses, thresholds and decision rule are unchanged and run on the completed slides. If fewer than 60 slides complete, no decision label is computed and the result is reported as `not determined, too few slides`.
Cohort labels: the patients analysed are a random subset of those with available slides, plus the first 9 in file order.
