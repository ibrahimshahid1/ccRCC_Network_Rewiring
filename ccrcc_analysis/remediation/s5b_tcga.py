"""S5-B, TCGA part: join to the published Ricketts 2018 Table S1, rerun the PT model on the listed ccRCC cases, and tabulate the 30 flagged barcodes.
Spec: results/remediation_2026-11-06/s5_population_controls/SPEC_2026-11-06_S5.md. The table is parsed as data with no macro or formula execution.
    OMP_NUM_THREADS=2 .venv/bin/python -I ccrcc_analysis/remediation/s5b_tcga.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s5_common as S  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import nephron_index as NI  # noqa: E402
from common import ART, OUT_ROOT, REPO, sha256  # noqa: E402
from s2d_flag_swap import cox_set  # noqa: E402

OUT = S.subdir("s5b_tcga")
TABLE = REPO / "data" / "external" / "tcga_ccrcc_list_2026-11-06" / "ricketts_opendata_NIHMS958988-supplement-2.xlsx"
TABLE_SHA256 = "972d2d8fe2a064874d18087296a1688eb29c73b1781ca81e22c5b4a"
FIELD = "PanKidney Pathology"
ALL = "all tumors (the two standardizations coincide)"
FORMS = {"adjusted, with purity (483-patient form)": S.COV5, "no purity (518-patient form)": S.COV4}
SWAP = "TCGA-CW-5591"


def load_list(path=TABLE):
    table = pd.read_excel(path, sheet_name=0, header=0)
    table = table[table["bcr_patient_barcode"].astype(str).str.startswith("TCGA")].copy()
    if table["bcr_patient_barcode"].duplicated().any():
        raise SystemExit("Duplicate barcodes in Table S1.")
    return table.set_index("bcr_patient_barcode")


def main():
    S.check_spec()
    S.check_disk()
    if not sha256(TABLE).startswith(TABLE_SHA256):
        raise SystemExit("Table S1 changed.")
    published = load_list()
    counts = published[FIELD].value_counts().to_dict()
    if counts.get(S.LISTED_PATHOLOGY) != 488 or len(published) != 843:
        raise SystemExit(f"Table S1 does not hold 488 ccRCC of 843: {counts}")
    tumor = NI.load_cohort("TCGA")["tumor_log"].astype(float)
    surv = pd.read_csv(ART / "survival_full_table.csv", index_col=0)
    flag_table = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", index_col=0)
    flag = flag_table.flag_non_ccrcc_phenotype.astype(bool)
    flagged = flag[flag].index.tolist()
    status = S.published_status(tumor.index, published[FIELD])
    listed = pd.Index(S.listed_cases(status))
    join = dict(table_rows=len(published), table_counts=counts, our_tumors=len(tumor), our_status_counts=status.value_counts().to_dict(), listed_ccrcc_in_our_533=len(listed), published_ccrcc_not_in_our_533=sorted(set(published.index[published[FIELD] == S.LISTED_PATHOLOGY]) - set(tumor.index)), table_sha256=sha256(TABLE),
                reading="Table S1 lists the 843 approved tumors, so a KIRC case absent from it was not approved by that study's review, or was not submitted; the table does not state a reason for an absence.")
    S.write_json(OUT / "join_counts.json", join)

    rows = []
    for form, covariates in FORMS.items():
        frame = surv.reindex(tumor.index)[covariates + ["os_time", "os_event"]].copy()
        frame["pt"] = S.score_all_tumor(tumor, S.PT, tumor.index)
        reference = cox_set(frame, "pt", covariates)
        rows.append(dict(form=form, set="all tumors", standardization=ALL, null=1.0, **reference, read_vs_all_tumor="reference", reference_estimate=reference["estimate"], reference_lo=reference["lo"], reference_hi=reference["hi"]))
        for standardization, scorer in S.SCORERS.items():
            part = surv.reindex(listed)[covariates + ["os_time", "os_event"]].copy()
            part["pt"] = scorer(tumor, S.PT, listed)
            value = cox_set(part, "pt", covariates)
            read = S.robustness_read(value["estimate"], value["lo"], value["hi"], reference["lo"], reference["hi"], 1.0)
            rows.append(dict(form=form, set="Ricketts 2018 ccRCC list", standardization=standardization, null=1.0, **value, read_vs_all_tumor=read["read"], inside_reference_interval=read["inside_reference_interval"], null_status_changed=read["null_status_changed"], reference_estimate=reference["estimate"], reference_lo=reference["lo"], reference_hi=reference["hi"]))
    results = pd.DataFrame(rows)
    results["status"] = "post hoc; the estimate on all tumors stays on record"
    results.to_csv(OUT / "tcga_results.csv", index=False)
    s2d = pd.read_csv(OUT_ROOT / "s2d_flag_swap" / "sensitivity_results.csv")
    expected = {"adjusted, with purity (483-patient form)": "TCGA PT HR, M3 covariates", "no purity (518-patient form)": "TCGA PT HR, no purity"}
    checks = []
    for form, name in expected.items():
        saved = s2d[(s2d.result == name) & (s2d.set == "A all tumors")].iloc[0]
        mine = results[(results.form == form) & (results.set == "all tumors")].iloc[0]
        for column in ("estimate", "lo", "hi"):
            difference = abs(float(mine[column]) - float(saved[column]))
            if difference > 1e-9:
                raise SystemExit(f"Reproduction gate failed: {form} {column}: {mine[column]} against {saved[column]}")
            checks.append(dict(check=f"{form}, {column}", difference=difference))
    pd.DataFrame(checks).to_csv(OUT / "reproduction_gates.csv", index=False)

    # The 30 flagged barcodes against the list.
    flagged_status = pd.DataFrame(dict(patient=flagged, published_status=[status[p] for p in flagged], additional_pathology=[published.loc[p, "Additional Pathology Data"] if p in published.index else "" for p in flagged], mean_all_tumor_pt=[float(flag_table.loc[p, "pt"]) for p in flagged], os_event=[surv.loc[p, "os_event"] if p in surv.index else np.nan for p in flagged], in_483_form=[bool(p in surv.index and surv.loc[p, S.COV5 + ["os_time", "os_event"]].notna().all()) for p in flagged], possible_swap=[p == SWAP for p in flagged]))
    flagged_status.to_csv(OUT / "flagged_30_against_list.csv", index=False)
    cross = pd.crosstab(status.rename("published_status"), flag.reindex(status.index).fillna(False).astype(bool).map({True: "flagged", False: "unflagged"}).rename("phenotype_flag"))
    cross.to_csv(OUT / "status_by_flag.csv")
    S.write_json(OUT / "run_summary.json", dict(max_rss_gb=round(S.max_rss_gb(), 3), flagged=len(flagged), flagged_status=flagged_status.published_status.value_counts().to_dict()))
    pd.set_option("display.width", 220, "display.max_columns", 30, "display.max_colwidth", 44)
    print(join); print(results[["form", "set", "standardization", "n", "events", "estimate", "lo", "hi", "read_vs_all_tumor", "inside_reference_interval", "null_status_changed"]].round(3).to_string()); print(flagged_status.round(3).to_string()); print(cross.to_string()); print("rss", round(S.max_rss_gb(), 2))


if __name__ == "__main__":
    main()
