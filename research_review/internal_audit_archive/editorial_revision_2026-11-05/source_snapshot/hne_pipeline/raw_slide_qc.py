"""Read-only QC of retained SVS at original embedding coordinates; never infer purity."""
from __future__ import annotations
import argparse
import hashlib
import json
import time
from pathlib import Path
import zlib
import h5py
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw
import openslide
import config as C
from contracts import atomic_text, file_sha256, verify_labels
from wsi_tiling import tile_qc


def checksum(plan, output):
    """Verify all pilot bytes and save progress per file, with safe resumability."""
    output = Path(output)
    rows = []
    if output.exists():
        rows = pd.read_csv(output).to_dict("records")
    done = {str(row["file_id"]):row for row in rows}
    for r in pd.read_csv(plan).query("availability_pilot").itertuples():
        path=Path(r.raw_path); stat=path.stat()
        old=done.get(r.file_id)
        if old and old.get("actual_md5")==r.expected_md5 and old.get("mtime_ns")==stat.st_mtime_ns and old.get("bytes")==stat.st_size:
            continue
        digest=hashlib.md5();start=time.monotonic()
        with path.open("rb") as stream:
            for chunk in iter(lambda:stream.read(4<<20),b""):
                digest.update(chunk)
        value=digest.hexdigest()
        if path.stat().st_mtime_ns!=stat.st_mtime_ns:
            raise ValueError("Source changed during checksum")
        record=dict(patient=r.patient,file_id=r.file_id,raw_path=r.raw_path,
            expected_md5=r.expected_md5,actual_md5=value,bytes=stat.st_size,mtime_ns=stat.st_mtime_ns,
            status="verified" if value==r.expected_md5 else "md5_mismatch",seconds=time.monotonic()-start)
        done[r.file_id]=record
        rows=list(done.values())
        atomic_text(output,pd.DataFrame(rows).to_csv(index=False))
        print(f"[md5] {len(rows)}/25 {r.patient} {record['status']} {record['seconds']:.1f}s",flush=True)
    return rows


def inspect(r, images, n_tiles=24):
    path=Path(r.raw_path)
    with h5py.File(C.EMB_DIR/f"{r.patient}.h5","r") as bag:
        coords=bag["coords"][:];attrs=dict(bag.attrs)
    if attrs["file_id"]!=r.file_id or attrs["file_name"]!=r.file_name:
        raise ValueError("Embedding/slide UUID mismatch")
    tile_l0=int(attrs["tile_l0"])
    slide=openslide.OpenSlide(str(path))
    try:
        width,height=slide.dimensions
        mpp=float(slide.properties["openslide.mpp-x"])
        mppy=float(slide.properties.get("openslide.mpp-y",mpp))
        if not np.isclose(mpp,float(attrs["mpp"]),rtol=0,atol=1e-5):
            raise ValueError("Native MPP differs from embedding metadata")
        inbounds=((coords>=0).all(1)&(coords[:,0]+tile_l0<=width)&(coords[:,1]+tile_l0<=height))
        if not inbounds.all():
            raise ValueError("Saved tile footprints exceed actual slide bounds")
        rng=np.random.default_rng(20261105^zlib.crc32(r.file_name.encode()))
        indices=np.sort(rng.choice(len(coords),min(n_tiles,len(coords)),replace=False))
        thumbnail_source="pyramid_thumbnail"
        thumbnail=None
        if "thumbnail" in slide.associated_images:
            candidate=slide.associated_images["thumbnail"].convert("RGB")
            if abs((candidate.width/candidate.height)/(width/height)-1)<.02:
                thumbnail=candidate
                thumbnail_source="native_associated_thumbnail"
        if thumbnail is None:
            thumbnail=slide.get_thumbnail((1100,900)).convert("RGB")
        draw=ImageDraw.Draw(thumbnail)
        sx,sy=thumbnail.width/width,thumbnail.height/height
        for x,y in coords:
            draw.rectangle((int(x*sx),int(y*sy),int((x+tile_l0)*sx),int((y+tile_l0)*sy)),outline="#e95545",width=1)
        images.mkdir(exist_ok=True,parents=True)
        thumb_path=images/f"{r.patient}_overlay.jpg";thumbnail.save(thumb_path,quality=88)
        sheet=Image.new("RGB",(6*180,4*212+42),"white");pen=ImageDraw.Draw(sheet)
        pen.text((8,8),f"{r.patient}  saved tile samples; color/focus flags are unvalidated",fill="black")
        tiles=[]
        for j,index in enumerate(indices):
            x,y=coords[index]
            tile=slide.read_region((int(x),int(y)),0,(tile_l0,tile_l0)).convert("RGB").resize((224,224),Image.Resampling.BICUBIC)
            _,metrics=tile_qc(np.asarray(tile))
            record=dict(patient=r.patient,file_id=r.file_id,tile_index=int(index),x=int(x),y=int(y),**metrics)
            record.update(low_foreground=metrics['tissue_fraction']<C.MIN_TISSUE_FRACTION,
                          blue_green_flag=metrics['ink_fraction']>C.MAX_INK_FRACTION,
                          low_focus_metric=metrics['focus_variance']<C.MIN_FOCUS_VARIANCE)
            tiles.append(record)
            tx,ty=(j%6)*180,(j//6)*212+42
            sheet.paste(tile.resize((176,176)),(tx,ty))
            pen.text((tx+2,ty+177),f"#{index} T={metrics['tissue_fraction']:.2f} B={metrics['ink_fraction']:.2f}",fill="black")
            pen.text((tx+2,ty+191),f"L={metrics['focus_variance']:.1f}",fill="black")
        sheet_path=images/f"{r.patient}_tiles.jpg";sheet.save(sheet_path,quality=90)
        table=pd.DataFrame(tiles)
        row=dict(patient=r.patient,file_id=r.file_id,tss=r.tss,availability_pilot=r.availability_pilot,
            raw_path=str(path),width=width,height=height,mpp_x=mpp,mpp_y=mppy,tile_l0=tile_l0,
            n_saved_tiles=len(coords),all_coordinates_in_bounds=True,n_sampled_tiles=len(tiles),
            low_foreground_fraction=float(table.low_foreground.mean()),
            blue_green_flag_fraction=float(table.blue_green_flag.mean()),
            low_focus_metric_fraction=float(table.low_focus_metric.mean()),
            median_foreground=float(table.tissue_fraction.median()),median_focus=float(table.focus_variance.median()),
            native_level_count=slide.level_count,thumbnail_source=thumbnail_source,
            overlay_path=str(thumb_path.resolve()),
            tile_sheet_path=str(sheet_path.resolve()),status="sampled_reads_passed")
        return row,tiles
    finally:
        slide.close()


def run(plan,output,images,n_tiles=24):
    verify_labels(C.LABELS_CSV)
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    table=pd.read_csv(plan);rows=[];tiles=[]
    if table.patient.duplicated().any() or table.file_id.duplicated().any():
        raise ValueError("QC plan must have unique patients and slide UUIDs")
    # Existing outputs support interruption, but source/parameters must match.
    spec=dict(plan_sha256=file_sha256(plan),n_sampled_tiles=n_tiles,openslide=openslide.__version__,
        native_library=openslide.__library_version__,purpose="diagnostic image QC; no exclusions or purity estimates")
    spec_path=output/"qc_execution.json"
    if spec_path.exists() and json.loads(spec_path.read_text())!=spec:
        raise ValueError("QC plan/parameters changed; choose a new output directory")
    atomic_text(spec_path,json.dumps(spec,indent=2)+'\n')
    if (output/"slide_qc.csv").exists():
        rows=pd.read_csv(output/"slide_qc.csv").to_dict("records")
        tiles=pd.read_csv(output/"tile_diagnostics.csv").to_dict("records")
    done={row["patient"] for row in rows if row["status"]=="sampled_reads_passed"}
    for r in table.itertuples():
        if r.patient in done:continue
        start=time.monotonic()
        try:
            row,observations=inspect(r,Path(images),n_tiles)
            tiles.extend(observations)
        except Exception as exc:
            row=dict(patient=r.patient,file_id=r.file_id,tss=r.tss,status="read_failed",error=str(exc))
        row["seconds"]=time.monotonic()-start
        rows=[item for item in rows if item["patient"]!=r.patient]+[row]
        atomic_text(output/"slide_qc.csv",pd.DataFrame(rows).to_csv(index=False))
        atomic_text(output/"tile_diagnostics.csv",pd.DataFrame(tiles).to_csv(index=False))
        print(f"[qc] {len(rows)}/{len(table)} {r.patient} {row['status']} {row['seconds']:.1f}s",flush=True)
    complete={r['patient'] for r in rows if r['status']=='sampled_reads_passed'}
    return 0 if set(table.patient)<=complete else 1


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--images",type=Path)
    parser.add_argument("--checksums-only",action="store_true")
    args=parser.parse_args()
    if args.checksums_only:
        rows=checksum(args.plan,args.output/"pilot_checksums.csv")
        return 0 if all(row["status"]=="verified" for row in rows) else 1
    else:
        if args.images is None:parser.error("--images is required for image QC")
        return run(args.plan,args.output,args.images)


if __name__=="__main__":raise SystemExit(main())
