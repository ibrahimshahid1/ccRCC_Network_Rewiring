"""Published purity estimates matched to the selected RNA specimen, with provenance.

ABSOLUTE legacy calls often lack a vial-level DNA barcode. Retain their published
primary-sample estimate, flag that resolution, and expose a strict-vial sensitivity.
Neither estimate is a benign proximal-tubule fraction.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
from pathlib import Path
import pandas as pd
import numpy as np
import requests
import io
import zipfile

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "external" / "purity"
ABSOLUTE_URL = "https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5"
CPE_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4671203/supplementaryFiles"


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def provenance(path, url):
    path = Path(path)
    sidecar = path.with_suffix(path.suffix + ".provenance.json")
    sha = digest(path)
    if sidecar.exists():
        record = json.loads(sidecar.read_text())
        if record["sha256"] != sha:
            raise ValueError(f"Immutable purity source changed: {path}")
        return record
    record = dict(url=url, filename=path.name, sha256=sha, bytes=path.stat().st_size,
                  retrieved_utc=dt.datetime.fromtimestamp(path.stat().st_mtime, dt.timezone.utc).isoformat())
    sidecar.write_text(json.dumps(record, indent=2) + "\n")
    return record


def selected_rna_samples(path=ROOT / "ccrcc_analysis/artifacts/samples.csv"):
    samples = pd.read_csv(path)
    selected = samples.loc[samples.sample_type.eq("tumor"), ["barcode", "bc15"]].copy()
    selected["patient"] = selected.barcode.str[:12]
    if selected.patient.duplicated().any() or selected.barcode.duplicated().any():
        raise ValueError("Ambiguous RNA specimen selection; do not silently take the first")
    return selected.set_index("patient").rename(columns={"barcode": "rna_barcode", "bc15": "rna_sample_type_barcode"})


def match_absolute(selected, raw):
    if not {"array", "sample", "call status", "purity"} <= set(raw):
        raise ValueError("Unexpected ABSOLUTE schema")
    records = []
    for patient, rna in selected.iterrows():
        candidates = raw.loc[raw.array.eq(rna.rna_sample_type_barcode)]
        record = dict(patient=patient, purity_absolute=np.nan, purity_absolute_strict_vial=np.nan,
                      purity_call=None, absolute_source_sample=None, absolute_match="unmatched")
        if len(candidates) > 1:
            record["absolute_match"] = "ambiguous_duplicate"
        elif len(candidates) == 1:
            row = candidates.iloc[0]
            record.update(purity_call=row["call status"], absolute_source_sample=row["sample"])
            value = pd.to_numeric(row["purity"], errors="coerce")
            status = str(row["call status"])
            if status not in {"called", "legacy_call", "legacy_maf_call", "maf_call", "snp_call"} or not np.isfinite(value):
                record["absolute_match"] = "noncalled_or_missing"
            else:
                if not 0 <= value <= 1:
                    raise ValueError(f"Out-of-range ABSOLUTE for {patient}")
                source = str(row["sample"])
                if source.startswith("TCGA-"):
                    if source[:16] == rna.rna_barcode[:16]:
                        record.update(purity_absolute=value, purity_absolute_strict_vial=value,
                                      absolute_match="exact_vial")
                    else:
                        record["absolute_match"] = "vial_mismatch"
                else:
                    record.update(purity_absolute=value, absolute_match="primary_sample_type_only")
        records.append(record)
    return pd.DataFrame(records).set_index("patient")


def build_table(output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    path = RAW / "absolute/TCGA_mastercalls.abs_tables_JSedit.fixed.txt"
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        response = requests.get(ABSOLUTE_URL, timeout=60)
        response.raise_for_status()
        path.write_bytes(response.content)
    selected = selected_rna_samples()
    sources = {"absolute": provenance(path, ABSOLUTE_URL)}
    table = selected.join(match_absolute(selected, pd.read_csv(path, sep="\t")), validate="one_to_one")
    cpe = RAW / "aran/ncomms9971-s2.xlsx"
    if not cpe.exists():
        response = requests.get(CPE_URL, timeout=60)
        response.raise_for_status()
        with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
            cpe.parent.mkdir(parents=True, exist_ok=True)
            cpe.write_bytes(archive.read("ncomms9971-s2.xlsx"))
    if cpe.exists():
        sources["aran_cpe"] = provenance(cpe, CPE_URL)
        # Supplement has a title, description and blank row before its headings.
        raw = pd.read_excel(cpe, header=3)
        raw.columns = [str(c).strip() for c in raw.columns]
        sample_column = raw.columns[0]
        if sample_column != "Sample ID" or not {"CPE", "IHC", "ESTIMATE", "LUMP", "ABSOLUTE"} <= set(raw):
            raise ValueError("Unexpected Aran supplementary table schema")
        raw = raw.rename(columns={sample_column: "barcode"})
        counts = raw.barcode.value_counts()
        for source, target in [("CPE", "purity_cpe"), ("IHC", "purity_aran_he"),
                               ("ESTIMATE", "purity_estimate"), ("LUMP", "purity_lump"),
                               ("ABSOLUTE", "purity_aran_absolute")]:
            if source not in raw:
                continue
            unique = raw.loc[raw.barcode.map(counts).eq(1)].set_index("barcode")
            table[target] = pd.to_numeric(table.rna_barcode.map(unique[source]), errors="coerce")
            if not table[target].dropna().between(0, 1).all():
                raise ValueError(f"Out-of-range {source} purity")
        table["aran_match"] = table.rna_barcode.map(counts).map(
            lambda n: "unmatched" if pd.isna(n) else "exact_vial" if n == 1 else "ambiguous_duplicate")
    table.to_csv(output / "published_purity.csv")
    (output / "purity_sources.json").write_text(json.dumps(sources, indent=2) + "\n")
    print('Purity coverage:', table.filter(regex='^purity_').notna().sum().to_dict())
    print('ABSOLUTE match resolution:', table.absolute_match.value_counts().to_dict())
    return table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/hne_pt_morphology/inputs_v2")
    args = parser.parse_args()
    build_table(args.output)


if __name__ == "__main__":
    main()
