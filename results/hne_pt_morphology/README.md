# Frozen RNA labels for the ccRCC H&E morphology study

Created 2026-07-02T02:51:46.614631Z from artifacts/tcga_module_expr.csv, artifacts/survival_table.csv.
533 TCGA-KIRC patients. Scoring: per-sample mean of across-sample z-scored log2-TPM (modules.module_score).

These labels are FROZEN before any whole-slide image is processed. The imaging model
(foundation-model tile embeddings -> attention-MIL) is trained to predict these continuous
scores under strict patient-level CV. The study's real tests are NOT prediction accuracy:
  (ii) does the image-derived PT axis add prognostic value ORTHOGONAL to ISUP grade + stage?
  (iii) does image-space reproduce the PT<->myeloid / PT<->FAO coupling seen in RNA, and are
        the image-vs-RNA disagreement cases biologically coherent?

Columns: pt_identity_no_fbp1, myeloid_inflammation, emt, fatty_acid_oxidation, hif_target, vegf_ligand_hypoxia, os_time, os_event, age, sex_male, grade_high, stage_high.
Join to GDC diagnostic slides on the patient barcode (== case submitter_id).
