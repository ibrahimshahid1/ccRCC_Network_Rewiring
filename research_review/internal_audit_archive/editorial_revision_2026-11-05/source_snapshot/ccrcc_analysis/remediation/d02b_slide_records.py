"""D02(b): parse GDC slide records, match to the RNA vial and portion, analyze (exploratory).
    .venv/bin/python -I ccrcc_analysis/remediation/d02b_slide_records.py results/remediation_2026-11-05/d02b_gdc_slides_raw/gdc_cases_response.json
"""
import json
import re
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, ART, XPS, outdir, sha256, upsert_claims, write_readme  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402

warnings.filterwarnings("ignore")
SEED = 20261105
OUT = outdir("d02b_slide_records")
SCRIPT = Path(__file__)
FIELDS = ["percent_normal_cells", "percent_tumor_cells", "percent_tumor_nuclei", "percent_necrosis", "percent_stromal_cells",
          "percent_lymphocyte_infiltration", "percent_monocyte_infiltration", "percent_neutrophil_infiltration"]
COV = ["age", "sex_male", "grade_high", "stage_high", "purity_absolute"]


def parse(path):
    data = json.loads(Path(path).read_text())["data"]["hits"]
    rows = []
    for case in data:
        for sample in case.get("samples", []) or []:
            if sample.get("sample_type") != "Primary Tumor":
                continue
            rna_aliquots = []
            for portion in sample.get("portions", []) or []:
                for analyte in portion.get("analytes", []) or []:
                    if analyte.get("analyte_type") == "RNA":
                        rna_aliquots += [a["submitter_id"] for a in analyte.get("aliquots", []) or []]
            rna_portions = sorted({re.match(r".*-(\d\d)R-", a).group(1) for a in rna_aliquots if re.match(r".*-(\d\d)R-", a)})
            for portion in sample.get("portions", []) or []:
                record = portion.get("submitter_id", "")
                for slide in portion.get("slides", []) or []:
                    code = slide.get("submitter_id", "")
                    match = re.match(r".*-(\d\d)-([TBM]S)(\w*)$", code)
                    row = dict(patient=case["submitter_id"], sample=sample["submitter_id"], portion_record=record,
                               portion_record_number=record.split("-")[-1], slide=code,
                               slide_barcode_portion=match.group(1) if match else None,
                               slide_kind=match.group(2) if match else None,
                               section_location=slide.get("section_location"),
                               rna_portions=",".join(rna_portions), rna_aliquots=";".join(rna_aliquots))
                    for field in FIELDS:
                        row[field] = slide.get(field)
                    rows.append(row)
    return pd.DataFrame(rows)


def boot(fn, n, B=1000, seed=SEED):
    rng = np.random.default_rng(seed)
    values = [fn(rng.integers(0, n, n)) for _ in range(B)]
    values = np.asarray(values, float)
    values = values[np.isfinite(values)]
    return float(np.percentile(values, 2.5)), float(np.percentile(values, 97.5))


def spearman_row(frame, x, y, label, rows):
    d = frame[[x, y]].dropna()
    if len(d) < 10 or d[x].nunique() < 2:
        rows.append(dict(analysis=label, x=x, y=y, n=len(d), estimate=np.nan))
        return
    a, b = d[x].to_numpy(float), d[y].to_numpy(float)
    lo, hi = boot(lambda i: stats.spearmanr(a[i], b[i]).statistic, len(a))
    rows.append(dict(analysis=label, x=x, y=y, n=len(d), estimate=float(stats.spearmanr(a, b).statistic), ci_lo=lo, ci_hi=hi))


def main():
    raw_path = sys.argv[1]
    slides = parse(raw_path)
    samples = pd.read_csv(ART / "samples.csv")
    rna_samples = set(samples.loc[samples.sample_type == "tumor", "barcode"])
    slides["sample_in_rna"] = slides["sample"].isin(rna_samples)
    slides = slides[slides.sample_in_rna].copy()
    def portion_match(row):
        wanted = row.rna_portions.split(",") if row.rna_portions else []
        return row.slide_barcode_portion in wanted, row.portion_record_number in wanted
    matches = slides.apply(portion_match, axis=1, result_type="expand")
    slides["barcode_portion_match"], slides["record_portion_match"] = matches[0], matches[1]
    slides["portion_match"] = slides.barcode_portion_match | slides.record_portion_match
    slides.to_csv(OUT / "slide_records_rna_samples.csv", index=False)

    tumor_table = pd.read_csv(OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", index_col=0)
    counts = dict(slide_rows=len(slides), patients_with_slides=int(slides.patient.nunique()),
                  portion_matched_rows=int(slides.portion_match.sum()), patients_portion_matched=int(slides[slides.portion_match].patient.nunique()),
                  sections=slides.section_location.value_counts(dropna=False).to_dict())
    zero_rows = []
    for field in FIELDS:
        v = pd.to_numeric(slides[field], errors="coerce")
        zero_rows.append(dict(field=field, present=int(v.notna().sum()), zero_share=float((v[v.notna()] == 0).mean()) if v.notna().any() else np.nan,
                              distinct_values=int(v.nunique()), p50=float(v.median()) if v.notna().any() else np.nan,
                              p90=float(v.quantile(.9)) if v.notna().any() else np.nan, max=float(v.max()) if v.notna().any() else np.nan))
    zeros = pd.DataFrame(zero_rows)
    zeros.to_csv(OUT / "field_distribution.csv", index=False)

    # Per patient, one TOP and one BOTTOM slide from the RNA portion. Vial-level fallback is kept separate.
    wide = {}
    for location in ("TOP", "BOTTOM"):
        part = slides[slides.portion_match & (slides.section_location == location)].drop_duplicates("patient").set_index("patient")
        for field in FIELDS[:5]:
            wide[f"{location.lower()}_{field}"] = pd.to_numeric(part[field], errors="coerce")
    wide = pd.DataFrame(wide)
    vial_mean = slides.assign(**{f: pd.to_numeric(slides[f], errors="coerce") for f in FIELDS}).groupby("patient")[FIELDS[:5]].mean().add_prefix("vial_mean_")
    joined = tumor_table.join(wide, how="left").join(vial_mean, how="left")
    joined["any_normal_rna_portion"] = (joined[["top_percent_normal_cells", "bottom_percent_normal_cells"]].max(axis=1) > 0).where(
        joined[["top_percent_normal_cells", "bottom_percent_normal_cells"]].notna().any(axis=1))
    joined["log_f_cons"] = np.log10(joined.f_cons + 1e-4)
    joined.to_csv(OUT / "patient_slide_table.csv")

    rows = []
    # TOP versus BOTTOM concordance.
    spearman_row(joined, "top_percent_normal_cells", "bottom_percent_normal_cells", "TOP vs BOTTOM percent normal", rows)
    spearman_row(joined, "top_percent_tumor_nuclei", "bottom_percent_tumor_nuclei", "TOP vs BOTTOM percent tumor nuclei", rows)
    for location in ("top", "bottom"):
        for field in ("percent_normal_cells", "percent_tumor_nuclei", "percent_tumor_cells", "percent_stromal_cells", "percent_necrosis"):
            column = f"{location}_{field}"
            spearman_row(joined, column, "I_log", "Index vs slide field", rows)
            spearman_row(joined, column, "log_f_cons", "Consensus f vs slide field", rows)
            spearman_row(joined, column, "pt", "PT vs slide field", rows)
            spearman_row(joined, column, "fao", "FAO vs slide field", rows)
            spearman_row(joined, column, "myeloid", "Myeloid vs slide field", rows)
        nonzero = joined[joined[f"{location}_percent_normal_cells"] > 0]
        spearman_row(nonzero, f"{location}_percent_normal_cells", "I_log", "Index vs percent normal, nonzero slides", rows)
        spearman_row(nonzero, f"{location}_percent_normal_cells", "pt", "PT vs percent normal, nonzero slides", rows)
    table = pd.DataFrame(rows)

    # Two-part summaries.
    two = []
    for location in ("top", "bottom"):
        col = f"{location}_percent_normal_cells"
        d = joined.dropna(subset=[col])
        pos = d[col] > 0
        for score in ("I_log", "log_f_cons", "pt"):
            sd = joined[score].std()
            diff = (d.loc[pos, score].mean() - d.loc[~pos, score].mean()) / sd
            values, flags = d[score].to_numpy(float), pos.to_numpy()
            lo, hi = boot(lambda i: (values[i][flags[i]].mean() - values[i][~flags[i]].mean()) / sd, len(d))
            auc = roc_auc_score(flags, values)
            two.append(dict(section=location.upper(), score=score, n=len(d), nonzero=int(pos.sum()), diff_sd_units=float(diff), ci_lo=lo, ci_hi=hi, auc_nonzero_vs_zero=float(auc)))
    two = pd.DataFrame(two)
    two.to_csv(OUT / "two_part_percent_normal.csv", index=False)

    # Cox: PT with and without the matched slide composition, in identical patients.
    cox_rows = []
    extra_sets = {"percent normal TOP": ["top_percent_normal_cells"], "percent normal BOTTOM": ["bottom_percent_normal_cells"],
                  "percent normal TOP+BOTTOM": ["top_percent_normal_cells", "bottom_percent_normal_cells"],
                  "tumor nuclei TOP+BOTTOM": ["top_percent_tumor_nuclei", "bottom_percent_tumor_nuclei"],
                  "normal, tumor nuclei, stroma, necrosis TOP+BOTTOM": [f"{loc}_{f}" for loc in ("top", "bottom") for f in ("percent_normal_cells", "percent_tumor_nuclei", "percent_stromal_cells", "percent_necrosis")]}
    for label, extra in extra_sets.items():
        d = joined[["pt"] + COV + extra + ["os_time", "os_event"]].dropna()
        d = d[d.os_time > 0].copy()
        d["pt"] = (d.pt - d.pt.mean()) / d.pt.std(ddof=0)
        for column in extra:
            d[column] = (d[column] - d[column].mean()) / (d[column].std(ddof=0) + 1e-9)
        base = CoxPHFitter().fit(d[["pt"] + COV + ["os_time", "os_event"]], "os_time", "os_event")
        full = CoxPHFitter().fit(d, "os_time", "os_event")
        rb, rf = base.summary.loc["pt"], full.summary.loc["pt"]
        cox_rows.append(dict(model=label, n=len(d), events=int(d.os_event.sum()), hr_base=float(np.exp(rb["coef"])), hr_base_lo=float(np.exp(rb["coef lower 95%"])),
                             hr_base_hi=float(np.exp(rb["coef upper 95%"])), hr_adjusted=float(np.exp(rf["coef"])), hr_adj_lo=float(np.exp(rf["coef lower 95%"])),
                             hr_adj_hi=float(np.exp(rf["coef upper 95%"])), attenuation=float(1 - rf["coef"] / rb["coef"])))
    cox = pd.DataFrame(cox_rows)
    cox.to_csv(OUT / "cox_pt_given_composition.csv", index=False)

    # Image OOF versus the frozen-section record: different blocks.
    image = pd.read_csv(XPS / "oof_abmil.csv", index_col=0)
    joined2 = joined.join(image[["img_pt_identity_no_fbp1"]], how="inner")
    img_rows = []
    for location in ("top", "bottom"):
        for field in ("percent_normal_cells", "percent_tumor_nuclei"):
            spearman_row(joined2, f"{location}_{field}", "img_pt_identity_no_fbp1", "Image PT vs frozen-section slide field", img_rows)
    table = pd.concat([table, pd.DataFrame(img_rows)], ignore_index=True)
    table.to_csv(OUT / "spearman_slide_fields.csv", index=False)
    (OUT / "counts.json").write_text(json.dumps(counts, indent=1, default=str))
    write_readme(OUT, ".venv/bin/python -I ccrcc_analysis/remediation/d02b_slide_records.py results/remediation_2026-11-05/d02b_gdc_slides_raw/gdc_cases_response.json", SEED,
                 [raw_path, OUT_ROOT / "d02a_nephron_index" / "tumor_table_TCGA.csv", ART / "samples.csv"],
                 purpose="Exploratory (coordinator probe disclosed). Pathologist composition from frozen sections flanking the RNA tissue, matched by vial and RNA portion.",
                 notes="Source: POST https://api.gdc.cancer.gov/cases, body and SHA-256 in d02b_gdc_slides_raw/gdc_query_receipt.json. Frozen TOP and BOTTOM sections flank the RNA tissue; the image model uses a separate FFPE DX block.")
    pd.set_option("display.width", 220, "display.max_rows", 200)
    print(json.dumps(counts, indent=1, default=str))
    print(zeros.round(3).to_string())
    print(table.dropna(subset=["estimate"]).round(3).to_string())
    print(two.round(3).to_string())
    print(cox.round(3).to_string())


if __name__ == "__main__":
    main()
