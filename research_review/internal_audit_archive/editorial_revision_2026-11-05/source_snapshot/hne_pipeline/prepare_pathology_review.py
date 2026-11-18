"""Create a label-free exact-slide review queue; never overwrite annotations."""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import config as C


def prepare(output, pilot=25, seed=20261105):
    output = Path(output)
    if output.exists():
        raise FileExistsError("Review queue already exists; refusing to replace possible annotations")
    manifest = pd.read_csv(C.MANIFEST_CSV)
    if manifest.patient.duplicated().any():
        raise ValueError("Expected one selected slide per patient")
    queue = manifest[["patient","file_id","file_name"]].copy()
    queue["tss"] = queue.patient.str[5:7]
    queue["qc_thumbnail"] = queue.patient.map(lambda p:f"data/tiles/{p}_qc.png")
    if not queue.tss.nunique() <= pilot <= len(queue):
        raise ValueError("Pilot must cover every site and cannot exceed the cohort")
    first = queue.groupby("tss",sort=True).sample(n=1,random_state=seed).index.tolist()
    rest = [i for i in queue.index if i not in first]
    first += np.random.default_rng(seed).choice(rest,pilot-len(first),replace=False).tolist()
    queue["pilot_review"] = queue.index.isin(first)
    for column in ["slide_purity","benign_pt_fraction","slide_purity_method","reviewer_id",
                   "reviewer_blinded_to_rna_outcomes","slide_purity_validation_evidence"]:
        queue[column] = np.nan
    queue["slide_purity_file_id"] = queue.file_id
    queue["slide_purity_review_status"] = "not_reviewed"
    output.parent.mkdir(parents=True,exist_ok=True)
    with output.open("x") as stream:
        queue.to_csv(stream,index=False)
    return queue


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--pilot",type=int,default=25)
    args=parser.parse_args()
    queue=prepare(args.output,args.pilot)
    print(f"{len(queue)} exact slides; {queue.pilot_review.sum()} pilot slides; no RNA/outcome fields")


if __name__ == "__main__":
    main()
