"""GrandQC artifact-mask audit of saved tile coordinates; never edits original bags.

Published masks are artifact/tissue labels, NOT tumor/benign segmentation or purity.
Only exact slide identity plus native-geometry-compatible cases enter the sensitivity.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import struct
import tarfile
import tempfile
import time

import h5py
import numpy as np
import pandas as pd
from PIL import Image
from scipy.ndimage import minimum_filter

import config as C
from contracts import atomic_text, file_sha256

URL = "https://zenodo.org/api/records/14041578/files/KIRC.tar/content"
RECORD = "https://zenodo.org/records/14041578"
MD5 = "a8ce1fe58e5c0b51b4884438990b9dae"
MASK_MPP = 1.5
MODEL_PIXELS = 512
CLASSES = {0:"unknown_or_unprocessed",1:"tissue_without_detected_artifact",2:"fold",
           3:"dark_spot_or_foreign_object",4:"pen",5:"edge_or_air_bubble",6:"out_of_focus",7:"background"}
DEFAULT_OUTPUT = C.STUDY / "runs/raw_slides_2026-11-05/grandqc"
MAX_MASK_PIXELS = 500_000_000


class NativeGeometryUnavailable(RuntimeError):
    pass


def _digest(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with Path(path).open("rb") as stream:
        for block in iter(lambda:stream.read(4*1024*1024),b""):
            h.update(block)
    return h.hexdigest()


def acquire(folder):
    """Download and safely extract official unchanged masks, retaining a member receipt."""
    folder = Path(folder)
    folder.mkdir(parents=True,exist_ok=True)
    archive = folder / "KIRC.tar"
    if not archive.exists():
        import requests
        temp = archive.with_suffix(".tar.partial")
        with requests.get(URL,stream=True,timeout=(20,120)) as response:
            response.raise_for_status()
            with temp.open("wb") as out:
                for block in response.iter_content(4*1024*1024):
                    out.write(block)
        if _digest(temp,"md5") != MD5:
            raise ValueError("GrandQC archive does not match the published MD5")
        os.replace(temp,archive)
    if _digest(archive,"md5") != MD5:
        raise ValueError("GrandQC archive changed or is corrupt")
    provenance = folder / "KIRC.tar.provenance.json"
    if not provenance.exists():
        atomic_text(provenance,json.dumps(dict(source_record_url=RECORD,download_url=URL,
            retrieved_utc=dt.datetime.now(dt.timezone.utc).isoformat(),bytes=archive.stat().st_size,
            published_md5=MD5,verified_md5=MD5,sha256=file_sha256(archive),published_mpp_um=MASK_MPP),indent=2)+"\n")
    destination = folder / "KIRC"
    receipt_path = folder / "KIRC.extraction_receipt.json"
    if not receipt_path.exists():
        if destination.exists():
            raise ValueError("Existing extraction has no integrity receipt")
        staging = Path(tempfile.mkdtemp(prefix="grandqc-",dir=folder))
        files,seen = [],set()
        try:
            with tarfile.open(archive,"r:") as source:
                for member in source:
                    path = PurePosixPath(member.name)
                    if (path.is_absolute() or ".." in path.parts or "\\" in member.name
                            or str(path).casefold() in seen or not (member.isdir() or member.isfile())):
                        raise ValueError(f"Unsafe archive member {member.name}")
                    if not path.parts or path.parts[0] != "KIRC":
                        raise ValueError("Unexpected GrandQC archive root")
                    seen.add(str(path).casefold())
                    target = staging.joinpath(*path.parts)
                    if member.isdir():
                        target.mkdir(parents=True,exist_ok=True)
                    else:
                        target.parent.mkdir(parents=True,exist_ok=True)
                        with source.extractfile(member) as src,target.open("xb") as dst:
                            shutil.copyfileobj(src,dst,4*1024*1024)
                        os.utime(target,(member.mtime,member.mtime))
                        files.append(dict(member=member.name,bytes=member.size,sha256=file_sha256(target),
                                          archive_mtime=member.mtime,archive_mode=member.mode))
            os.rename(staging / "KIRC",destination)
            atomic_text(receipt_path,json.dumps(dict(archive_sha256=file_sha256(archive),files=files,
                extracted_utc=dt.datetime.now(dt.timezone.utc).isoformat()),indent=2)+"\n")
        finally:
            shutil.rmtree(staging,ignore_errors=True)
    return destination / "mask_qc",json.loads(receipt_path.read_text())


def match_mask(filename, names):
    exact = filename+"_mask.png"
    if exact in names:
        return exact,"exact_filename",""
    # Provider notes may wrap the unchanged full slide stem/UUID. Never match a patient alone.
    stem = filename.removesuffix(".svs")
    pattern = re.compile(r"^_?"+re.escape(stem)+r"([ _][A-Za-z0-9_ +\-]+)\.svs_mask\.png$")
    candidates = [(name,pattern.fullmatch(name)) for name in names]
    candidates = [(name,m.group(1).strip(" _")) for name,m in candidates if m]
    if len(candidates)>1:
        raise ValueError("Ambiguous full-identity mask wrappers")
    if candidates:
        return candidates[0][0],"exact_fullstem_with_provider_note",candidates[0][1]
    return None,"unmatched",""


def expected_mask_size(width,height,mpp):
    native_patch = int(MODEL_PIXELS*MASK_MPP/mpp)
    if native_patch<=0:
        raise ValueError("Invalid native patch scale")
    def size(length):
        return (length//native_patch)*MODEL_PIXELS+int((length%native_patch)*mpp/MASK_MPP)
    return (size(width),size(height)),native_patch


def project_axis(value,length,mpp,native_patch):
    """Current official block grid, including its one-native-pixel first-boundary offset.

    The dataset's exact generation commit is unknown. Matching grid dimensions is a
    geometry compatibility check, not proof of pixel-perfect registration.
    """
    n = length//native_patch
    scale = MODEL_PIXELS/native_patch
    if n<=1:
        return value*scale if value<=native_patch else MODEL_PIXELS+(value-native_patch)*mpp/MASK_MPP
    end = n*native_patch+1
    if value<=native_patch:
        return value*scale
    if value<native_patch+1:
        return float(MODEL_PIXELS)
    if value<=end:
        return (value-1)*scale
    return n*MODEL_PIXELS+(value-end)*mpp/MASK_MPP


def rectangle_metrics(image,rect,physical_area):
    """Area-weighted overlap; 0/outside is unknown. A one-mask-pixel erosion is conservative."""
    x0,y0,x1,y1 = rect
    if x1<=x0 or y1<=y0:
        raise ValueError("Empty projected footprint")
    left=max(0,int(np.floor(x0))); top=max(0,int(np.floor(y0)))
    right=min(image.width,int(np.ceil(x1))); bottom=min(image.height,int(np.ceil(y1)))
    if right<=left or bottom<=top:
        raise ValueError("Projected tile misses the mask")
    pixels=np.asarray(image.crop((left,top,right,bottom)))
    wx=np.maximum(0,np.minimum(np.arange(left,right)+1,x1)-np.maximum(np.arange(left,right),x0))
    wy=np.maximum(0,np.minimum(np.arange(top,bottom)+1,y1)-np.maximum(np.arange(top,bottom),y0))
    weights=wy[:,None]*wx[None,:]
    counts=np.bincount(pixels.ravel(),weights=weights.ravel(),minlength=8).astype(float)
    counts[0]+=max(0.,physical_area-counts.sum())
    fractions=counts/physical_area
    # Erode with one actual neighboring mask pixel on each side, not a cropped-ROI boundary.
    padded=np.zeros((bottom-top+2,right-left+2),np.uint8)
    pl=max(0,left-1);pt=max(0,top-1);pr=min(image.width,right+1);pb=min(image.height,bottom+1)
    sampled=np.asarray(image.crop((pl,pt,pr,pb)))
    padded[pt-(top-1):pb-(top-1),pl-(left-1):pr-(left-1)]=sampled==1
    eroded=minimum_filter(padded,size=3,mode="constant",cval=0)[1:-1,1:-1]
    clean_lower=float((eroded*weights).sum()/physical_area)
    return fractions,clean_lower


def get_native(row,metadata,allow_native_reads=True):
    if row.patient in metadata.index:
        record=metadata.loc[row.patient]
        if record.file_id != row.file_id:
            raise ValueError("Native metadata UUID mismatch")
        return int(record.width),int(record.height),float(record.mpp_x),float(record.mpp_y),"native_qc_metadata"
    if not allow_native_reads:
        raise NativeGeometryUnavailable("No cached native geometry; external drive I/O unavailable")
    try:
        width,height,mpp,mpp_y=aperio_first_ifd(row.raw_path)
        return width,height,mpp,mpp_y,"aperio_first_ifd_only"
    except (ValueError,KeyError,UnicodeDecodeError,struct.error):
        pass
    import openslide
    with openslide.OpenSlide(str(row.raw_path)) as slide:
        width,height=slide.dimensions
        mpp=float(slide.properties["openslide.mpp-x"])
        mpp_y=float(slide.properties.get("openslide.mpp-y",mpp))
    return width,height,mpp,mpp_y,"native_header_only"


def aperio_first_ifd(path):
    """Read only TIFF0 geometry and Aperio MPP; no pyramids, associated images or pixels."""
    with open(path,"rb") as stream:
        header=stream.read(16)
        endian="<" if header[:2]==b"II" else ">" if header[:2]==b"MM" else None
        if endian is None:raise ValueError("Not TIFF")
        magic=struct.unpack(endian+"H",header[2:4])[0]
        if magic==42:
            offset=struct.unpack(endian+"I",header[4:8])[0];count_format="H";count_size=2;entry_size=12
        elif magic==43 and struct.unpack(endian+"H",header[4:6])[0]==8:
            offset=struct.unpack(endian+"Q",header[8:16])[0];count_format="Q";count_size=8;entry_size=20
        else:raise ValueError("Unsupported TIFF header")
        stream.seek(offset)
        count=struct.unpack(endian+count_format,stream.read(count_size))[0]
        if count>65535:raise ValueError("Excessive firstIFD tags")
        entries=stream.read(entry_size*count);tags={}
        for i in range(count):
            entry=entries[i*entry_size:(i+1)*entry_size]
            if magic==42:
                tag,kind,n,value=struct.unpack(endian+"HHII",entry);raw=entry[8:12]
            else:
                tag,kind,n,value=struct.unpack(endian+"HHQQ",entry);raw=entry[12:20]
            if tag in (256,257,274):
                fmt={3:"H",4:"I",16:"Q"}.get(kind)
                if n!=1 or fmt is None:raise ValueError("Unsupported dimension tag")
                tags[tag]=struct.unpack(endian+fmt,raw[:struct.calcsize(fmt)])[0]
            elif tag==270:
                if kind!=2 or n>1_000_000:raise ValueError("Invalid Aperio description")
                if n<=len(raw):description=raw[:n]
                else:stream.seek(value);description=stream.read(n)
                tags[tag]=description.decode("utf-8").rstrip("\x00")
        if not tags[270].startswith("Aperio") or tags.get(274,1)!=1:
            raise ValueError("Unsupported vendor/orientation")
        match=re.search(r"(?:^|[|\n])\s*MPP\s*=\s*([0-9.eE+-]+)",tags[270])
        if not match:raise ValueError("Aperio MPP missing")
        mpp=float(match.group(1))
        return int(tags[256]),int(tags[257]),mpp,mpp


def run(output,source,inventory_path,embeddings,minimum=300,threshold=.90,offline=False):
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    mask_dir,receipt=acquire(source)
    Image.MAX_IMAGE_PIXELS=MAX_MASK_PIXELS  # Trusted archive checksum plus explicit upper bound below.
    members={Path(f["member"]).name:f for f in receipt["files"]}
    inventory=pd.read_csv(inventory_path)
    run_root=Path(inventory_path).parent
    if run_root.name=="grandqc":
        run_root=run_root.parent
    native_paths=[run_root/"native_qc/slide_qc.csv",run_root/"native_qc_pilot/slide_qc.csv"]
    native_frames=[]
    for native_path in native_paths:
        if native_path.exists():
            f=pd.read_csv(native_path)
            native_frames.append(f.loc[f.status.eq("sampled_reads_passed"),["patient","file_id","width","height","mpp_x","mpp_y"]])
    prior_path=output/"grandqc_patient_audit.csv"
    if prior_path.exists():
        f=pd.read_csv(prior_path)
        if "native_width" in f:
            f=f.loc[f.geometry_status.eq("validated_source_grid_dimensions")].rename(columns={"native_width":"width","native_height":"height"})
            native_frames.append(f[["patient","file_id","width","height","mpp_x","mpp_y"]])
    if native_frames:
        combined=pd.concat(native_frames,ignore_index=True)
        for patient,group in combined.groupby("patient"):
            if len(group.drop_duplicates())!=1:
                raise ValueError(f"Cached native geometry disagrees across sources for {patient}")
        metadata=combined.drop_duplicates("patient").set_index("patient")
    else:metadata=pd.DataFrame()
    spec=dict(created_utc=dt.datetime.now(dt.timezone.utc).isoformat(),status="retrospective artifact-mask sensitivity; not tumor purity",
        source_record=RECORD,source_archive_sha256=receipt["archive_sha256"],mask_mpp_um=MASK_MPP,
        clean_rule="one-mask-pixel-eroded class1 physical area fraction >= threshold",
        threshold=threshold,minimum_retained_tiles=minimum,
        projection="official integer512-block grid with area-weighted tile overlap; class0/uncovered area unknown",
        geometry_acceptance="exact expected mask dimensions from native width/height and measured MPP; isotropic MPP; bag geometry agrees",
        caveat="Published generation commit unknown; compatibility with current official grid does not prove exact pixel registration. One-mask-pixel erosion protects against small boundary rounding, not segmentation error.",
        inventory_sha256=file_sha256(inventory_path),script_sha256=file_sha256(__file__))
    spec_path=output / "sensitivity_spec.json"
    if spec_path.exists():
        previous=json.loads(spec_path.read_text())
        for key in ["threshold","minimum_retained_tiles","inventory_sha256","projection"]:
            if previous[key]!=spec[key]:raise ValueError("Existing audit has different input/specification")
    else:atomic_text(spec_path,json.dumps(spec,indent=2)+"\n")
    if offline:
        atomic_text(output/"offline_execution_note.json",json.dumps(dict(
            recorded_utc=dt.datetime.now(dt.timezone.utc).isoformat(),cached_native_geometry_cases=len(metadata),
            reason="External drive reads stalled. No new native bytes are read in this execution; previously cached OpenSlide/header geometry and local masks/bags only.",
            label_or_outcome_used_for_selection=False,full_197_native_verification_completed=False),indent=2)+"\n")
    previous_rows={}
    audit_path=output / "grandqc_patient_audit.csv"
    if audit_path.exists():
        previous_rows={row["patient"]:row for row in pd.read_csv(audit_path).to_dict("records")}
    stats,clean_means,original_means,patient_ids,retained,original_counts,bag_hashes,mask_hashes=[],[],[],[],[],[],[],[]
    tile_output=output / "tile_metrics";tile_output.mkdir(exist_ok=True)
    started=time.time()
    for row in inventory.itertuples():
        base=dict(patient=row.patient,file_id=row.file_id,file_name=row.file_name,tss=row.tss,
            clean_threshold=threshold,minimum_retained_tiles=minimum,sensitivity_eligible=False,
            geometry_status="not_checked",status="not_checked")
        name,match,note=match_mask(row.file_name,members)
        base.update(mask_match=match,provider_filename_note=note,mask_file=name)
        if name is None:
            base["status"]="mask_identity_unmatched";stats.append(base);continue
        if not bool(row.usable_raw):
            base["status"]="native_geometry_unavailable";stats.append(base);continue
        mask_path=mask_dir / name
        previous=previous_rows.get(row.patient)
        metrics_path=tile_output/f"{row.patient}.npz"
        if (previous and previous.get("geometry_status")=="validated_source_grid_dimensions"
                and previous.get("clean_threshold")==threshold and previous.get("minimum_retained_tiles")==minimum
                and metrics_path.exists()):
            if (previous["mask_sha256"]!=file_sha256(mask_path)
                    or previous["bag_sha256"]!=file_sha256(Path(embeddings)/f"{row.patient}.h5")):
                raise ValueError("Previously audited mask/bag changed")
            if previous["status"]=="clean_cache_eligible":
                with np.load(metrics_path) as cached:selected=cached["clean90_indices"]
                with h5py.File(Path(embeddings)/f"{row.patient}.h5","r") as bag:emb=bag["emb"][:]
                patient_ids.append(row.patient);clean_means.append(emb[selected].mean(0));original_means.append(emb.mean(0))
                retained.append(len(selected));original_counts.append(len(emb));bag_hashes.append(previous["bag_sha256"]);mask_hashes.append(previous["mask_sha256"])
            stats.append(previous)
            continue
        try:
            if file_sha256(mask_path)!=members[name]["sha256"]:
                raise ValueError("Extracted mask checksum mismatch")
            width,height,mpp,mpp_y,native_source=get_native(row,metadata,allow_native_reads=not offline)
            if not .1<=mpp<=1 or abs(mpp-mpp_y)>1e-5:
                raise ValueError("Invalid or anisotropic native MPP")
            expected,native_patch=expected_mask_size(width,height,mpp)
            with Image.open(mask_path) as mask:
                if mask.mode!="L" or mask.width*mask.height>MAX_MASK_PIXELS or mask.size!=expected:
                    raise ValueError(f"Mask/native geometry mismatch: mask {mask.mode} {mask.size}; expected {expected}")
                histogram=np.asarray(mask.histogram(),np.int64)
                if histogram[8:].sum():raise ValueError("Unknown GrandQC class values")
                with h5py.File(Path(embeddings)/f"{row.patient}.h5","r") as bag:
                    if bag.attrs["file_id"]!=row.file_id or bag.attrs["file_name"]!=row.file_name:
                        raise ValueError("Bag/source slide identity mismatch")
                    if abs(float(bag.attrs["mpp"])-mpp)>1e-6:
                        raise ValueError("Bag/native MPP mismatch")
                    tile=int(bag.attrs["tile_l0"]);coords=bag["coords"][:];emb=bag["emb"][:]
                if emb.shape!=(len(coords),1024) or emb.dtype!=np.float32 or not np.isfinite(emb).all():
                    raise ValueError("Invalid original embedding matrix")
                if (coords<0).any() or (coords[:,0]+tile>width).any() or (coords[:,1]+tile>height).any():
                    raise ValueError("Saved coordinate outside native image")
                all_fractions=[];all_lower=[]
                area=(tile*MODEL_PIXELS/native_patch)**2
                for x,y in coords:
                    rect=(project_axis(x,width,mpp,native_patch),project_axis(y,height,mpp,native_patch),
                          project_axis(x+tile,width,mpp,native_patch),project_axis(y+tile,height,mpp,native_patch))
                    if rect[2]>mask.width+1.01 or rect[3]>mask.height+1.01:
                        raise ValueError("Projected coordinate exceeds rounding tolerance")
                    fractions,lower=rectangle_metrics(mask,rect,area)
                    all_fractions.append(fractions);all_lower.append(lower)
                fractions=np.asarray(all_fractions,np.float32);lower=np.asarray(all_lower,np.float32)
                selected=np.flatnonzero(lower>=threshold)
                np.savez_compressed(tile_output/f"{row.patient}.npz",tile_indices=np.arange(len(coords)),
                    class_fractions=fractions,clean_fraction_conservative=lower,clean90_indices=selected,
                    coords=coords,source_file_id=np.array(row.file_id))
                base.update(status="insufficient_clean_tiles",geometry_status="validated_source_grid_dimensions",
                    native_geometry_source=native_source,native_width=width,native_height=height,mpp_x=mpp,mpp_y=mpp_y,
                    mask_width=mask.width,mask_height=mask.height,native_patch_size=native_patch,
                    mask_minus_nominal_width=mask.width-int(width*mpp/MASK_MPP),
                    mask_minus_nominal_height=mask.height-int(height*mpp/MASK_MPP),
                    n_tiles=len(coords),n_clean_nominal=int((fractions[:,1]>=threshold).sum()),n_clean_retained=len(selected),
                    clean_retained_fraction=len(selected)/len(coords),unknown_pixel_fraction=histogram[0]/histogram.sum(),
                    mask_sha256=members[name]["sha256"],bag_sha256=file_sha256(Path(embeddings)/f"{row.patient}.h5"))
                for c,label in CLASSES.items():
                    base[f"mean_tile_fraction_class{c}"]=float(fractions[:,c].mean())
                    base[f"mask_pixel_fraction_class{c}"]=float(histogram[c]/histogram.sum())
                if len(selected)>=minimum:
                    base.update(status="clean_cache_eligible",sensitivity_eligible=True)
                    patient_ids.append(row.patient);clean_means.append(emb[selected].mean(0));original_means.append(emb.mean(0))
                    retained.append(len(selected));original_counts.append(len(coords));bag_hashes.append(base["bag_sha256"]);mask_hashes.append(base["mask_sha256"])
        except NativeGeometryUnavailable as exc:
            base.update(status="native_unavailable_io",geometry_status="not_checked",error=str(exc))
        except Exception as exc:
            base.update(status="invalid_mapping",geometry_status="rejected",error=str(exc))
        stats.append(base)
        pd.DataFrame(stats).to_csv(output / "grandqc_patient_audit.csv",index=False)
        if len(stats)%10==0:print(f"[GrandQC] {len(stats)}/{len(inventory)} rows; eligible {len(patient_ids)}; elapsed {time.time()-started:.1f}s",flush=True)
    frame=pd.DataFrame(stats);frame.to_csv(output / "grandqc_patient_audit.csv",index=False)
    np.savez_compressed(output / "clean_mean_embeddings.npz",patients=np.asarray(patient_ids,str),
        X=np.asarray(clean_means,np.float32).reshape(-1,1024),original_X=np.asarray(original_means,np.float32).reshape(-1,1024),
        retained_counts=np.asarray(retained),original_counts=np.asarray(original_counts),
        bag_sha256=np.asarray(bag_hashes,str),mask_sha256=np.asarray(mask_hashes,str))
    summary=dict(n_selected=len(frame),status_counts=frame.status.value_counts().to_dict(),
        n_geometry_validated=int(frame.geometry_status.eq("validated_source_grid_dimensions").sum()),
        n_sensitivity_eligible=len(patient_ids),n_invalid_mappings=int(frame.status.eq("invalid_mapping").sum()),
        class_mapping=CLASSES,threshold=threshold,clean_threshold=threshold,minimum_retained_tiles=minimum,
        erosion_mask_pixels=1,completed=True,completion_status="complete" if not frame.status.eq("invalid_mapping").any() else "completed_with_geometry_rejections",
        execution_scope="offline_cached_native_geometry_only" if offline else "available_native_geometry",
        all_197_native_slides_verified=False if offline else None,
        source_archive_sha256=receipt["archive_sha256"],source_metadata_sha256=file_sha256(Path(source)/"KIRC.tar.provenance.json"),
        sensitivity_spec_sha256=file_sha256(spec_path),patient_audit_sha256=file_sha256(output/"grandqc_patient_audit.csv"),
        cache_sha256=file_sha256(output / "clean_mean_embeddings.npz"),elapsed_seconds=time.time()-started,
        execution_source_sha256=file_sha256(__file__),
        interpretation="Artifact QC sensitivity only. Class1 means tissue without detected listed artifacts, not normal/benign tissue. No tumor purity estimated.")
    atomic_text(output / "audit_summary.json",json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2),flush=True)
    return 1 if summary["n_invalid_mappings"] else 0


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=DEFAULT_OUTPUT)
    parser.add_argument("--source",type=Path,default=C.REPO/"data/external/grandqc")
    parser.add_argument("--inventory",type=Path,default=C.STUDY/"runs/raw_slides_2026-11-05/raw_inventory.csv")
    parser.add_argument("--embeddings",type=Path,default=C.EMB_DIR)
    parser.add_argument("--minimum",type=int,default=300)
    parser.add_argument("--threshold",type=float,default=.90)
    parser.add_argument("--offline",action="store_true",help="Use cached native geometry only; never read external-drive bytes")
    args=parser.parse_args()
    if not 0<args.threshold<=1 or args.minimum<1:parser.error("Invalid clean threshold/count")
    return run(args.output,args.source,args.inventory,args.embeddings,args.minimum,args.threshold,args.offline)


if __name__=="__main__":
    raise SystemExit(main())
