"""Stage 2 triage of every PLANNED, PARTIAL or BLOCKED inventory item, plus a recomputation of the GrandQC numbers cited in the manuscript.
    .venv/bin/python -I ccrcc_analysis/remediation/s2_triage.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, REPO, outdir, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

OUT = outdir("s2_triage")
DONE, RUN, BLOCKED, SKIP = "already done in stage 1", "runnable now", "blocked", "not worth running"
ROWS = [
    # item, inventory status, class, one line of reason, where the output or plan is
    ("#22 Primary H2 with exact-slide purity", "BLOCKED", BLOCKED, "No validated slide purity exists; reviewer annotation files hold 0 features in 25 files.", "Plan in Table 4 of report 10"),
    ("#26 Pathology review and annotation packet", "PARTIAL, BLOCKED", BLOCKED, "Needs a human reviewer; pathology_review_queue.csv is empty and marked not_reviewed.", "Plan in Table 4 of report 10"),
    ("#26 CTM texture on packet slides", "PARTIAL", DONE, "Seven slides run in stage 1, descriptive only (d02f).", "results/remediation_2026-11-05/d02f_ctm_audit"),
    ("#26 CTM texture on all available slides, at embedded tile coordinates", "PARTIAL", BLOCKED, "Run was started because 197 slides were on the attached drive and this can change the benign-tissue caveat on H1; the drive left the system after 9 slides, so 16 slides are descriptive with no decision label.", "results/remediation_2026-11-05/s2f_slide_texture; plan in Table 4 of report 10"),
    ("#29 IMmotion151, IMmotion150, JAVELIN treated-cohort interaction", "BLOCKED", BLOCKED, "Controlled access; the data access request is an unsent draft and an application is out of scope.", "Plan in Table 4 of report 10"),
    ("E1 Differentiation-amplitude control", "PLANNED", DONE, "Leave-axis-out amplitude (D15) and global score covariate (D14) answer the claim; rank rescoring would not change it.", "results/remediation_2026-11-05/d15_module_axes"),
    ("E2 Deconvolution with a single-cell reference", "PLANNED", DONE, "NNLS failed its held-out-donor gate (benign PT Spearman 0.739); see the next row for BayesPrism.", "results/remediation_2026-11-05/d02e_nnls"),
    ("E2 BayesPrism with the same reference", "PLANNED", SKIP, "Same 7 tumors and 3 donors, and no held-out validation beyond the gate NNLS failed, so no result could be trusted over the bound and index evidence.", ""),
    ("E2 and E4 axes within malignant cells", "PLANNED", RUN, "Bulk PT-FAO could arise between samples from composition; within-cell data can test this.", "results/remediation_2026-11-05/s2e_extra"),
    ("E3 Discrete state stability", "PLANNED", SKIP, "The paper claims no discrete states after D16, so no result can change a claim.", ""),
    ("E4 Protein-level FAO and myeloid", "PLANNED", RUN, "The PT-FAO claim is RNA only; CPTAC proteomics is in hand.", "results/remediation_2026-11-05/s2e_extra"),
    ("E4 FAO coordination by exact test, malignant versus normal", "PLANNED", SKIP, "A network-type contrast at 7 versus 3; contrasts of this kind are closed by D01 and D19.", ""),
    ("E5 PT to treatment-axis mapping", "PARTIAL", DONE, "Rerun on the corrected CPTAC scale in D30; intervals added here in S2C.", "results/remediation_2026-11-05/d30_rerun"),
    ("E6 Treated-cohort predictive test", "PLANNED", BLOCKED, "Same access blocker as #29; a treatment interaction also needs the randomized arms.", "Plan in Table 4 of report 10"),
    ("E7 Drug-vulnerability layer", "PLANNED", SKIP, "A hypothesis layer from cell lines; no claim in the paper depends on it.", ""),
    ("E8 Network added-value test", "PLANNED", SKIP, "Instruction not to add network contrasts; LIONESS gain, D08 and D19 already settle the claim.", ""),
    ("E9 Pre-registration wrapper", "PLANNED", SKIP, "Not an analysis; prospective registration is impossible for completed work, and dated specifications are used instead.", ""),
    ("Third-cohort RNA replication", "new in this stage", RUN, "CPTAC has 21 deaths and its interval includes 1.", "results/remediation_2026-11-05/s2a_third_cohort"),
    ("Braun 2020 as a fallback cohort", "new in this stage", SKIP, "E-MTAB-1980 was retrieved and passed its gate; the specification opens no further cohort, and treated metastatic patients ask a different question.", ""),
    ("Site heterogeneity", "new in this stage", RUN, "Both main claims pool over sites without a measure of between-site variation.", "results/remediation_2026-11-05/s2b_site_heterogeneity"),
    ("PT with module axes, intervals and families", "new in this stage", RUN, "The manuscript gives several axis correlations as point estimates only.", "results/remediation_2026-11-05/s2c_module_axes"),
    ("Phenotype flag and TCGA-CW-5591 swap", "new in this stage", RUN, "Both were flagged in stage 1 without a full sensitivity analysis.", "results/remediation_2026-11-05/s2d_flag_swap"),
    ("Grade and stage at four levels", "new in this stage", RUN, "Binary covariates could leave residual confounding behind the adjusted HR.", "results/remediation_2026-11-05/s2e_extra"),
    ("Curated TCGA endpoints (CDR)", "new in this stage", RUN, "The OS association could reflect non-cancer death or follow-up errors.", "results/remediation_2026-11-05/s2e_extra"),
    ("D05 Re-embedding about 20 slides to confirm encoder identity", "BLOCKED in stage 1", BLOCKED, "Encoder weights are about 1.2 GB, over the 200 MB download limit.", "Plan in Table 4 of report 10"),
    ("D06 Image cohort outside the encoder's pretraining corpus", "BLOCKED in stage 1", BLOCKED, "No such slides are local, and each diagnostic slide file is commonly over 200 MB.", "Plan in Table 4 of report 10"),
    ("CPTAC tumor purity for partial correlations", "new in this stage", BLOCKED, "cell.com returned 403, PMC article files returned a 1817-byte HTML page, Europe PMC returned a 190-byte zip with an empty file.", "data/external/clark2019_supp_2026-11-05/RECEIPT.csv"),
    ("MSigDB gene sets", "BLOCKED in stage 1", BLOCKED, "The download redirects to a login and no email may be sent; PanglaoDB is the named substitute.", "results/remediation_2026-11-05/d14_pt_definitions"),
    ("#24 GrandQC numbers cited in the manuscript", "COMPLETED_UNVERIFIED", RUN, "Recomputed from saved predictions because the manuscript cites them.", "results/remediation_2026-11-05/s2_triage/grandqc_verification.csv"),
    ("#8 Coordination timing", "COMPLETED_UNVERIFIED", SKIP, "Not in the manuscript; an inconclusive negative at 11 units cannot change a claim.", ""),
    ("#9 Tumor to myeloid ligand-receptor", "COMPLETED_UNVERIFIED", SKIP, "Not in the manuscript; n = 7.", ""),
    ("#25 Retained-cohort availability", "COMPLETED_UNVERIFIED", SKIP, "Not in the manuscript as a result; its availability table is used as input to S2F.", ""),
]


def grandqc():
    path = REPO / "results" / "hne_pt_morphology" / "runs" / "raw_slides_2026-11-05" / "artifact_sensitivity_pilot_completed"
    oof = pd.read_csv(path / "oof_predictions.csv")
    saved = pd.read_csv(path / "paired_comparison.csv")
    original = float(stats.spearmanr(oof.rna_pt, oof.original_oof).statistic)
    clean = float(stats.spearmanr(oof.rna_pt, oof.clean_oof).statistic)
    get = lambda c: float(saved[(saved.condition == c) & (saved.metric == "spearman")].estimate.iloc[0])
    return pd.DataFrame([dict(metric="spearman original", recomputed=original, saved=get("original"), n=len(oof)), dict(metric="spearman clean", recomputed=clean, saved=get("clean"), n=len(oof)), dict(metric="difference clean minus original", recomputed=clean - original, saved=get("clean") - get("original"), n=len(oof))])


def main():
    table = pd.DataFrame(ROWS, columns=["item", "inventory_status", "class", "reason", "output_or_plan"])
    table.to_csv(OUT / "triage.csv", index=False)
    check = grandqc()
    check.to_csv(OUT / "grandqc_verification.csv", index=False)
    write_readme(OUT, ".venv/bin/python -I ccrcc_analysis/remediation/s2_triage.py", "none (deterministic)",
                 [REPO / "research_review" / "02_analysis_inventory.md", REPO / "RESEARCH_EXTENSIONS.md"],
                 purpose="Stage 2 triage table: each item classified as already done in stage 1, runnable now, blocked, or not worth running.")
    print(table["class"].value_counts().to_dict())
    print(check.round(4).to_string())


if __name__ == "__main__":
    main()
