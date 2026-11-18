"""Inventory a mounted raw-slide folder without writing to it or inferring integrity."""
from __future__ import annotations
import argparse
import datetime as dt
import json
from pathlib import Path
import pandas as pd
import config as C
from contracts import file_sha256


def inventory(root,output):
    root,output=Path(root).resolve(),Path(output)
    if not root.is_dir():raise FileNotFoundError(root)
    if output.exists() and any(output.iterdir()):
        raise FileExistsError("Use a new inventory directory to preserve previous snapshots")
    output.mkdir(parents=True,exist_ok=True)
    selected=pd.read_csv(C.MANIFEST_CSV)
    expected=pd.read_csv(C.FROZEN_MANIFEST,sep="\t")
    table=selected.merge(expected[["id","md5sum","size"]],left_on="file_id",right_on="id",validate="one_to_one")
    files={};partials=[]
    for path in root.rglob("*"):
        if not path.is_file() or path.name.startswith("._"):continue
        if path.suffix.lower()==".svs":files.setdefault(path.name,[]).append(path)
        elif path.name.endswith(".partial"):
            partials.append(dict(path=str(path),bytes=path.stat().st_size))
    rows=[]
    for r in table.itertuples():
        paths=files.get(r.file_name,[])
        path=paths[0] if len(paths)==1 else None
        size=path.stat().st_size if path else None
        status=("missing" if not paths else "duplicate_paths" if len(paths)>1 else
                "size_match" if size==r.size else "size_mismatch")
        rows.append(dict(patient=r.patient,file_id=r.file_id,file_name=r.file_name,
            tss=r.patient[5:7],expected_bytes=r.size,expected_md5=r.md5sum,
            raw_path=str(path) if path else "",actual_bytes=size,availability_status=status,
            checksum_status="not_checked",usable_raw=status=="size_match"))
    frame=pd.DataFrame(rows)
    frame.to_csv(output/"raw_inventory.csv",index=False)
    summary=dict(created_utc=dt.datetime.now(dt.timezone.utc).isoformat(),slide_root=str(root),
        manifest_sha256=file_sha256(C.MANIFEST_CSV),status_counts=frame.availability_status.value_counts().to_dict(),
        size_matched_bytes=int(frame.loc[frame.usable_raw,"expected_bytes"].sum()),
        partial_files=partials,unknown_svs=[str(p) for name,ps in files.items() if name not in set(table.file_name) for p in ps],
        notes="Size matching is not MD5 verification; no source files modified")
    (output/"inventory_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))
    return frame


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args();inventory(args.root,args.output)


if __name__=="__main__":main()
