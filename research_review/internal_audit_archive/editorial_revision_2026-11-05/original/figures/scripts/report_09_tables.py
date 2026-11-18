"""Writes LaTeX table bodies for report 09 from output files, so the numbers cannot drift from the outputs."""
from pathlib import Path
import pandas as pd
from report_09_common import OUT, ROOT

TABLES = ROOT / "research_review" / "figures" / "report_09"
g = pd.read_csv(OUT / "d02_verdict" / "pt_gene_evidence_table.csv", index_col=0)
order = g.sort_values("ratio_benign_median", ascending=False).index
lines = []
def fmt(x):
    return f"{x:.2f}" if x >= 0.1 else (f"{x:.3f}" if x >= 0.001 else f"{x:.4f}")
for gene in order:
    r = g.loc[gene]
    lines.append(f"{gene} & {fmt(r.ratio_benign_median)} & {int(r.patients_over_3fold_ambient)} & {fmt(r.TCGA_tumor_over_cortical)} & {fmt(r.CPTAC_tumor_over_cortical)} & {r.TCGA_median_share_attributable:.3f}; {r.TCGA_p90_share_attributable:.2f} & {r.CPTAC_median_share_attributable:.3f}; {r.CPTAC_p90_share_attributable:.2f} \\\\")
(TABLES / "table_pt_genes.tex").write_text("\n".join(lines) + "\n")
m = pd.read_csv(OUT / "misc_verification" / "d13_multiplicity_families.csv")
rows = []
for _, r in m.iterrows():
    tests = "not run by the runner" if pd.isna(r.tests_run) else f"{int(r.tests_run)}"
    if r.family.startswith("Remediation"):
        tests = "decision table"
    note = str(r.note) if pd.notna(r.note) else ""
    rows.append(f"{r.family} & {tests} & {r.correction_in_code} & {note} \\\\".replace("H&E", "H\\&E").replace("_", "\\_"))
(TABLES / "table_multiplicity.tex").write_text("\n".join(rows) + "\n")
print((TABLES / "table_pt_genes.tex").read_text())
print((TABLES / "table_multiplicity.tex").read_text())
