"""S4: machine-readable reproducibility manifest. Hashes inputs, code and outputs, parses every output README, and verifies every download receipt.
Reads data directories and writes only to results/remediation_2026-11-05/s4_manifest/.
    OMP_NUM_THREADS=1 .venv/bin/python -I ccrcc_analysis/remediation/s4f_manifest.py [--skip-large]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata as metadata
import json
import platform
import re
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT_ROOT, REPO, XPS, outdir, sha256, write_readme  # noqa: E402
import pandas as pd  # noqa: E402

OUT = outdir("s4_manifest")
SNAPSHOT = OUT_ROOT / "s4_adjudication" / "code_snapshot_before_stage4.csv"
LARGE = {"data/processed/raw_slides_2026-11-05", "data/external/grandqc"}
PACKAGES = ["numpy", "scipy", "pandas", "scikit-learn", "statsmodels", "lifelines", "h5py", "matplotlib", "torch", "openslide-python", "pytest"]
CODE_ROOTS = ["ccrcc_analysis/remediation", "ccrcc_analysis/tests", "research_review/figures/scripts", "hne_pipeline", "tests"]
# (group, name, version, source, path)
DATASETS = [
    ("RNA", "TCGA-KIRC STAR TPM, clinical matrix, GDC clinical, WXS somatic calls, GENCODE probe map", "No release number recorded locally; file hashes define the version", "UCSC Xena GDC hub, per PROVENANCE.md", "ccrcc_data/tcga_kirc"),
    ("RNA and protein", "CPTAC-3 ccRCC transcriptomics, proteomics, phosphoproteomics, clinical", "Clark et al. 2019 tables; file hashes define the version", "Local tables from earlier project work; source recorded in PROVENANCE.md", "ccrcc_data/cptac_ccrcc"),
    ("Single cell", "GSE159115 raw matrices and annotations", "GEO series GSE159115", "NCBI GEO", "ccrcc_data/scrna/GSE159115"),
    ("Images", "510 Phikon-v2 embedding bags, 1000 tiles by 1024 dimensions", "Extraction on the XPS 15, 2026-11-04; encoder revision not recorded", "data/imports archive, SHA-256 in import_summary.json", "data/embeddings/"),
    ("Images", "Tile coordinates", "Same run", "data/imports archive", "data/tiles/"),
    ("Images", "Raw SVS working copies", "GDC file ids in gdc_slide_manifest.csv", "NCI GDC, open access", "data/processed/raw_slides_2026-11-05"),
    ("Image labels", "Frozen labels and slide manifest", "Frozen at 2026-11-04, not overwritten", "This repository", "results/hne_pt_morphology/pt_morphology_labels.csv"),
    ("Image labels", "GDC slide manifest", "Same run", "NCI GDC", "results/hne_pt_morphology/gdc_slide_manifest.csv"),
    ("Image run", "Saved MIL and ridge predictions and fold assignments", "Run xps_2026-11-04_v1", "XPS 15 archive, imported 2026-11-05", "results/hne_pt_morphology/runs/xps_2026-11-04_v1"),
    ("Purity", "ABSOLUTE master calls and Aran 2015 CPE", "Files with provenance JSON", "See provenance files beside the tables", "data/external/purity"),
    ("Texture", "Renal tissue ResNet-18 checkpoint", "Receipt JSON beside the file", "See the receipt", "data/external/renal_texture_models"),
    ("Masks", "GrandQC KIRC masks", "Zenodo record 14041578", "Zenodo", "data/external/grandqc"),
]


def directory_digest(path):
    """SHA-256 of the sorted lines 'relative path, file SHA-256', with file count and bytes. Follows a top-level symlink."""
    root = Path(path)
    if root.is_file():
        return dict(files=1, bytes=root.stat().st_size, digest=sha256(root))
    lines, total = [], 0
    for item in sorted(root.resolve().rglob("*")):
        if item.is_file() and item.name != ".DS_Store" and "__pycache__" not in item.parts:
            lines.append(f"{item.relative_to(root.resolve())} {sha256(item)}\n")
            total += item.stat().st_size
    return dict(files=len(lines), bytes=total, digest=hashlib.sha256("".join(lines).encode()).hexdigest())


def inputs(skip_large):
    rows = []
    for group, name, version, source, relative in DATASETS:
        path = REPO / relative
        if not path.exists():
            rows.append(dict(group=group, dataset=name, version=version, source=source, path=relative, files=0, bytes=0, digest="not present"))
            continue
        if skip_large and relative in LARGE:
            rows.append(dict(group=group, dataset=name, version=version, source=source, path=relative, files=-1, bytes=-1, digest="skipped"))
            continue
        rows.append(dict(group=group, dataset=name, version=version, source=source, path=relative, **directory_digest(path)))
        print(relative, rows[-1]["files"], rows[-1]["bytes"], flush=True)
    return pd.DataFrame(rows)


def receipts():
    rows = []
    for receipt in sorted((REPO / "data" / "external").glob("*/RECEIPT.csv")):
        with open(receipt, newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                target = receipt.parent / row["file"]
                actual = sha256(target) if target.is_file() else ""
                rows.append(dict(directory=receipt.parent.name, file=row["file"], source_url=row.get("source_url", ""), sha256=row.get("sha256", ""), bytes=row.get("bytes", ""), retrieved_utc=row.get("retrieved_utc", ""), http_status=row.get("http_status", ""), hash_verified=actual == row.get("sha256", "") and bool(actual), present=target.is_file()))
    return pd.DataFrame(rows)


def code_hashes():
    before = pd.read_csv(SNAPSHOT).set_index("path")
    rows, seen = [], set()
    for base in CODE_ROOTS + ["ccrcc_analysis"]:
        root = REPO / base
        if not root.exists():
            continue
        paths = root.glob("*.py") if base == "ccrcc_analysis" else root.rglob("*")
        for item in sorted(paths):
            relative = str(item.relative_to(REPO))
            if item.is_file() and item.suffix in (".py", ".R", ".sh", ".tex") and "__pycache__" not in item.parts and relative not in seen:
                seen.add(relative)
                value = sha256(item)
                prior = before.sha256.get(relative, "")
                rows.append(dict(path=relative, sha256=value, bytes=item.stat().st_size, mtime=time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(item.stat().st_mtime)), state=("new in stage 4" if item.stat().st_mtime > SNAPSHOT.stat().st_mtime else "outside the snapshot, older than it") if not prior else ("changed in stage 4" if prior != value else "unchanged in stage 4")))
    return pd.DataFrame(rows)


def outputs():
    rows = []
    for root in (OUT_ROOT, REPO / "research_review" / "figures"):
        for item in sorted(root.rglob("*")):
            if item.is_file() and item.name != ".DS_Store" and "__pycache__" not in item.parts and OUT not in item.parents:
                rows.append(dict(path=str(item.relative_to(REPO)), bytes=item.stat().st_size, sha256=sha256(item), mtime=time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(item.stat().st_mtime))))
    return pd.DataFrame(rows)


def parse_readme(path):
    text = path.read_text(encoding="utf-8")
    field = lambda name: (re.search(rf"^{name}: (.*)$", text, re.M) or [None, ""])[1]  # noqa: E731
    command = field("Command").strip("`")
    hashes = re.findall(r"^- `([^`]+)`: ([0-9a-f]{64}|directory or unavailable)$", text.split("## Input SHA-256")[-1].split("## Code SHA-256")[0].split("## Notes")[0], re.M)
    code = re.findall(r"^- `([^`]+)`: ([0-9a-f]{64})$", text.split("## Code SHA-256")[-1].split("## Notes")[0], re.M) if "## Code SHA-256" in text else []
    return dict(directory=str(path.parent.relative_to(OUT_ROOT)), date=field("Date"), command=command, seed=field("Seed"), python=field("Python"), inputs=hashes, code=code)


def analyses():
    rows, input_rows = [], []
    for readme in sorted(OUT_ROOT.rglob("README.md")):
        if OUT in readme.parents:
            continue
        parsed = parse_readme(readme)
        rows.append({k: v for k, v in parsed.items() if k not in ("inputs", "code")} | dict(n_inputs=len(parsed["inputs"]), readme_has_code_hash=bool(parsed["code"])))
        for shown, value in parsed["inputs"]:
            input_rows.append(dict(directory=parsed["directory"], input=shown, sha256=value))
    return pd.DataFrame(rows), pd.DataFrame(input_rows)


def script_after_output(analysis):
    """Stage 1 to 3 directories whose named script was modified after their last output, from the snapshot taken before any stage 4 edit."""
    before = pd.read_csv(SNAPSHOT)
    before["time"] = [time.mktime(time.strptime(value, "%Y-%m-%d %H:%M:%S")) for value in before.mtime]  # local time, as written
    rows = []
    for row in analysis.itertuples():
        if row.directory.startswith("s4_"):
            continue
        scripts = re.findall(r"ccrcc_analysis/(?:remediation/)?[a-z0-9_]+\.py", row.command) + [f"ccrcc_analysis/remediation/{name}" for name in re.findall(r"(?:^|; )([a-z0-9_]+\.py)", row.command)]
        directory = OUT_ROOT / row.directory
        files = [p for p in directory.iterdir() if p.is_file() and p.name not in ("README.md", ".DS_Store")] if directory.is_dir() else []
        if not scripts or not files:
            continue
        newest_output = max(p.stat().st_mtime for p in files)
        for script in sorted(set(scripts)):
            match = before[before.path == script]
            if len(match) and match.time.iloc[0] > newest_output:
                rows.append(dict(directory=row.directory, script=script, script_mtime=match.mtime.iloc[0], newest_output=time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(newest_output)), minutes_after=round((match.time.iloc[0] - newest_output) / 60, 1)))
    return pd.DataFrame(rows, columns=["directory", "script", "script_mtime", "newest_output", "minutes_after"])


STAGE1_OUTPUT = {"d01_leave_self_out": "d01_scrna_reference", "d02_sc_tables": "d02_scrna_tables", "d02a_select_nephron_genes": "d02a_nephron_index", "d02a_validate_index": "d02a_nephron_index", "d02a_conditional": "d02a_nephron_index", "d02c_scrna_pt": "d02c_scrna_pt", "d02b_fetch_gdc": "d02b_gdc_slides_raw", "d02b_slide_records": "d02b_slide_records", "d02e_nnls": "d02e_nnls", "automated_renal_audit": "d02f_ctm_audit", "d02f_ctm_summary": "d02f_ctm_audit", "d02_decision": "d02_verdict", "d04_h2_nested": "d04_h2_nested", "d04_site_cluster_dc": "d04_h2_nested", "d10_unconditional_h2": "d04_h2_nested", "d02_index_sensitivity": "d02_verdict", "d02_flag_summary": "d02_verdict", "d07_cptac": "d07_cptac", "module_axes": "d15_module_axes", "cptac_external": "d30_rerun", "therapeutic_axes": "d30_rerun", "published_signature_alignment": "d30_rerun", "pt_state_classifier": "d17_regenerated", "classifier_states": "d17_regenerated", "scrna_patient_level": "d01_scrna_reference", "scrna_panel_split": "d01_scrna_reference", "d09_d11_ridge": "d09_d11_ridge", "mil_refits": "d09_d11_mil_refits", "mil_summary": "d09_d11_mil_refits", "d12_coupling": "d12_coupling", "d14_pt_definitions": "d14_pt_definitions", "d14_random_sets": "d14_pt_definitions", "d18_buttner": "d18_buttner", "d19_d20_d16": "d19_module_coordination", "d08_network": "d08_network", "misc_verification": "misc_verification", "d23_manifest": "d23_run_manifest", "d22_mutation_checks": "d22_tests", "analyze_contrast": "d08_network", "write_rerun_readmes": "d30_rerun", "build_claims": "registry", "check_report_numbers": "standard output"}
LATER_RUNS = [
    ("Stage 2", "ccrcc_analysis/remediation/fetch_public_table.py, one call per receipt row", "data/external"), ("Stage 2", "ccrcc_analysis/remediation/s2_triage.py", "s2_triage"), ("Stage 2", "ccrcc_analysis/remediation/s2a_third_cohort.py", "s2a_third_cohort"), ("Stage 2", "Rscript ccrcc_analysis/remediation/s2a_r_crosscheck.R", "s2a_third_cohort"),
    ("Stage 2", "ccrcc_analysis/remediation/s2b_site_heterogeneity.py", "s2b_site_heterogeneity"), ("Stage 2", "ccrcc_analysis/remediation/s2b_post_hoc.py", "s2b_site_heterogeneity"), ("Stage 2", "ccrcc_analysis/remediation/s2c_module_axes.py", "s2c_module_axes"), ("Stage 2", "ccrcc_analysis/remediation/s2d_flag_swap.py", "s2d_flag_swap"), ("Stage 2", "ccrcc_analysis/remediation/s2e_extra.py", "s2e_extra"),
    ("Stage 2", "ccrcc_analysis/remediation/s2f_slide_texture.py --device mps, needs /Volumes/DATA", "s2f_slide_texture"), ("Stage 2", "ccrcc_analysis/remediation/s2f_analysis.py", "s2f_slide_texture"), ("Stage 2", "ccrcc_analysis/remediation/s2_mutation_checks.py", "s2_tests"), ("Stage 2", "ccrcc_analysis/remediation/build_claims.py", "registry"),
    ("Stage 3", "ccrcc_analysis/remediation/s3_gene_sets.py", "hypoxia"), ("Stage 3", "ccrcc_analysis/remediation/s3_fetch_cbio.py", "data/external"), ("Stage 3", "ccrcc_analysis/remediation/s3a_axes.py", "hypoxia/a_axes"), ("Stage 3", "ccrcc_analysis/remediation/s3b_immune.py", "hypoxia/c_immune"), ("Stage 3", "ccrcc_analysis/remediation/s3c_morphology.py", "hypoxia/d_morphology"), ("Stage 3", "ccrcc_analysis/remediation/s3d_pseudohypoxia.py", "hypoxia/e_pseudohypoxia"), ("Stage 3", "ccrcc_analysis/remediation/s3e_survival.py --workers 4", "hypoxia/g_survival"), ("Stage 3", "ccrcc_analysis/remediation/s3f_flag_labels.py", "hypoxia/f_flag_labels"),
    ("Stage 3", "ccrcc_analysis/remediation/s3p_post_hoc.py", "hypoxia/p_post_hoc"), ("Stage 3", "ccrcc_analysis/remediation/s3q_post_hoc2.py", "hypoxia/p_post_hoc"), ("Stage 3", "ccrcc_analysis/remediation/s3h_tile_clusters.py", "hypoxia/h_tile_clusters"), ("Stage 3", "ccrcc_analysis/remediation/s3_crosscheck.py", "hypoxia"), ("Stage 3", "ccrcc_analysis/remediation/s3_power_plan.py", "hypoxia"), ("Stage 3", "ccrcc_analysis/remediation/s3g_decide.py", "hypoxia"), ("Stage 3", "ccrcc_analysis/remediation/s3_mutation_checks.py", "hypoxia/tests"), ("Stage 3", "ccrcc_analysis/remediation/build_claims.py", "registry"),
    ("Independent check", "results/remediation_2026-11-05/independent_check/code/, scripts ic_*.py", "independent_check"),
    ("Stage 4", "ccrcc_analysis/remediation/s4a_meta_recompute.py", "s4_adjudication"), ("Stage 4", "ccrcc_analysis/remediation/s4b_replay_immune.py", "s4_adjudication/c_immune_replay"), ("Stage 4", "ccrcc_analysis/remediation/s4d_sensitivities.py", "s4_adjudication"), ("Stage 4", "ccrcc_analysis/remediation/s4c_gate_calibration.py --workers 4", "s4_adjudication/p11_gate_calibration"), ("Stage 4", "ccrcc_analysis/remediation/s4e_verdict_qualified.py", "s4_adjudication"), ("Stage 4", "ccrcc_analysis/remediation/s4_mutation_checks.py", "s4_adjudication/tests"), ("Stage 4", "ccrcc_analysis/remediation/s4f_manifest.py", "s4_manifest"), ("Stage 4", "ccrcc_analysis/remediation/build_claims.py", "registry"),
]


def run_order():
    rows = []
    order_file = OUT_ROOT / "d23_run_manifest" / "remediation_run_order.txt"
    for line in order_file.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        tokens = re.findall(r"([a-z0-9_]+)(?:\.py)?", line.split("#")[0].split(" --")[0])
        stem = next((key for key in STAGE1_OUTPUT if key in tokens), "")
        rows.append(dict(stage="Stage 1", command=line.split("#")[0].strip(), output=STAGE1_OUTPUT.get(stem, "see README")))
    rows += [dict(stage=stage, command=command, output=output) for stage, command, output in LATER_RUNS]
    table = pd.DataFrame(rows)
    table.insert(0, "order", range(1, len(table) + 1))
    return table


def environment():
    versions = {name: metadata.version(name) for name in PACKAGES}
    frozen = subprocess.run([sys.executable, "-m", "pip", "freeze"], capture_output=True, text=True)
    text = frozen.stdout if frozen.returncode == 0 else ""
    if not text:
        text = "\n".join(sorted(f"{d.metadata['Name']}=={d.version}" for d in metadata.distributions())) + "\n"
    (OUT / "environment_freeze.txt").write_text(text)
    git = lambda *args: subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True).stdout.strip()  # noqa: E731
    status = git("status", "--short").splitlines()
    info = dict(python=sys.version.split()[0], platform=platform.platform(), machine="Apple M3 Pro, 11 cores, 18 GB", packages=versions, git_head=git("rev-parse", "HEAD"), git_branch=git("rev-parse", "--abbrev-ref", "HEAD"), git_commit_subject=git("log", "-1", "--format=%s"), modified_tracked=[s[3:] for s in status if not s.startswith("??")], untracked=[s[3:] for s in status if s.startswith("??")], diffstat=git("diff", "--stat").splitlines()[-1] if git("diff", "--stat") else "")
    (OUT / "environment.json").write_text(json.dumps(info, indent=1))
    return info


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-large", action="store_true", help="Skip hashing the slide copies and GrandQC, for a quick refresh.")
    args = parser.parse_args()
    started = time.time()
    info = environment()
    code = code_hashes()
    code.to_csv(OUT / "code_hashes.csv", index=False)
    analysis, analysis_inputs = analyses()
    analysis.to_csv(OUT / "analysis_manifest.csv", index=False)
    order = run_order()
    seeds = analysis.set_index("directory").seed.to_dict()
    counts = analysis.set_index("directory").n_inputs.to_dict()
    order["seed"] = [seeds.get(o, "") for o in order.output]
    order["n_inputs"] = [counts.get(o, "") for o in order.output]
    order.to_csv(OUT / "run_order.csv", index=False)
    analysis_inputs.to_csv(OUT / "analysis_inputs.csv", index=False)
    late = script_after_output(analysis)
    late.to_csv(OUT / "script_after_output.csv", index=False)
    receipt = receipts()
    receipt.to_csv(OUT / "download_receipts.csv", index=False)
    produced = outputs()
    produced.to_csv(OUT / "output_inventory.csv", index=False)
    print("code, analyses, receipts, outputs", len(code), len(analysis), len(receipt), len(produced), round(time.time() - started), flush=True)
    data_inputs = inputs(args.skip_large)
    data_inputs.to_csv(OUT / "input_inventory.csv", index=False)
    new_data = receipt[receipt.retrieved_utc.astype(str).str.startswith("2026-11")]
    numbers = [("run_steps", "Steps in the run order", len(order), "step"), ("run_steps_stage1", "Run order steps, stage 1", int((order.stage == "Stage 1").sum()), "step"), ("run_steps_stage2", "Run order steps, stage 2", int((order.stage == "Stage 2").sum()), "step"), ("run_steps_stage3", "Run order steps, stage 3", int((order.stage == "Stage 3").sum()), "step"), ("run_steps_stage4", "Run order steps, stage 4", int((order.stage == "Stage 4").sum()), "step"), ("code_files", "Source files hashed", len(code), "file"), ("code_changed", "Source files changed in stage 4", int((code.state == "changed in stage 4").sum()), "file"), ("code_new", "Source files new in stage 4", int((code.state == "new in stage 4").sum()), "file"),
               ("output_files", "Output and figure files hashed", len(produced), "file"), ("output_gb", "Output and figure bytes, GB", float(produced.bytes.sum()) / 1e9, "GB"),
               ("analysis_dirs", "Output directories with a README", len(analysis), "directory"), ("analysis_input_rows", "Input hash rows across READMEs", len(analysis_inputs), "row"),
               ("receipt_files", "Files with a download receipt", len(receipt), "file"), ("receipt_dirs", "Directories with a download receipt", int(receipt.directory.nunique()), "directory"), ("receipt_verified", "Receipted files whose hash matches today", int(receipt.hash_verified.sum()), "file"), ("receipt_gb", "Receipted bytes, GB", float(pd.to_numeric(new_data.bytes, errors="coerce").sum()) / 1e9, "GB"), ("receipt_largest_mb", "Largest receipted file, MB", float(pd.to_numeric(receipt.bytes, errors="coerce").max()) / 1e6, "MB"),
               ("late_scripts", "Directories whose named script is newer than its last output", int(late.directory.nunique()), "directory"), ("readme_with_code_hash", "READMEs with a code hash, before the stage 4 outputs", int(analysis[~analysis.directory.str.startswith("s4_")].readme_has_code_hash.sum()), "directory"),
               ("modified_tracked", "Tracked files modified, uncommitted", len(info["modified_tracked"]), "file"), ("untracked_paths", "Untracked top-level paths", len(info["untracked"]), "path"), ("input_gb", "Input dataset bytes, GB", float(data_inputs[data_inputs.bytes > 0].bytes.sum()) / 1e9, "GB")]
    check = pd.read_csv(OUT_ROOT / "independent_check" / "comparisons.csv")
    match = check.match.astype(str)
    numbers += [("check_comparisons", "Independent check: comparisons", len(check), "comparison"), ("check_exact", "Independent check: exact", int((match == "exact").sum()), "comparison"), ("check_exact_point", "Independent check: exact point estimate with a qualified interval or definition", int((match.str.startswith("exact") & (match != "exact")).sum()), "comparison"), ("check_close", "Independent check: close", int(match.str.startswith("close").sum()), "comparison"), ("check_rounding", "Independent check: within rounding", int((match == "within rounding").sum()), "comparison"), ("check_pass", "Independent check: passed as documented", int(match.str.startswith("pass").sum()), "comparison"), ("encoder_weights_gb", "Encoder weights, GB, as stated in the stage 1 blocker; hub file size not read in this stage", 1.2, "GB"), ("gate_ref_tolerance", "Tolerance the gate reference sets were found at, specified", 0.03, "threshold"), ("reported_tolerance", "Tolerance reported for gate reference sets, misleading column", 0.05, "threshold"), ("late_minutes", "Minutes by which s3b_immune.py is newer than its outputs", float(late.minutes_after.max()) if len(late) else 0.0, "minute"), ("null_mean_unrounded", "All-patient ridge null mean", -0.05748397977874037, "Spearman"), ("mil_repro_mean", "MIL refit mean absolute difference", 0.0, "value")]
    for row in data_inputs.itertuples():
        if row.bytes > 0:
            key = re.sub(r"[^a-z0-9]+", "_", row.path.lower()).strip("_")
            numbers.append((f"input_{key}_gb", f"Bytes, GB, {row.path}", float(row.bytes) / 1e9, "GB"))
    pd.DataFrame(numbers, columns=["key", "description", "value", "unit"]).to_csv(OUT / "manifest_numbers.csv", index=False)
    write_readme(OUT, ".venv/bin/python -I ccrcc_analysis/remediation/s4f_manifest.py", "no randomness", [SNAPSHOT, XPS / "import_summary.json"], purpose="Machine-readable manifest behind report 13: inputs, code hashes, download receipts, outputs, README commands, environment.")
    print(json.dumps({k: v for k, v, *_ in [(n[0], n[2]) for n in numbers]}, indent=0)[:1600])
    print("total", round(time.time() - started))


if __name__ == "__main__":
    main()
