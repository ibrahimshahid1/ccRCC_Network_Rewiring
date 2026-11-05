"""Acquire a small explicitly selected QC subset from GDC into a local working cache."""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import hashlib
import json
import os
from pathlib import Path
import shutil
import time
import uuid
import pandas as pd
import requests
import config as C
from contracts import atomic_text


def fetch_once(record,cache):
    uuid.UUID(record['file_id'])
    name=record['file_name']
    if Path(name).name!=name or '\\' in name or ':' in name or not name.lower().endswith('.svs'):
        raise ValueError('Unsafe file name')
    final=Path(cache)/record['file_id']/name;final.parent.mkdir(parents=True,exist_ok=True)
    start=time.monotonic();url='https://api.gdc.cancer.gov/data/'+record['file_id']
    if final.exists():
        with final.open('rb') as stream:digest=hashlib.file_digest(stream,'md5').hexdigest()
        if final.stat().st_size!=record['expected_bytes'] or digest!=record['expected_md5']:
            raise ValueError('Existing cache file fails integrity; not overwritten')
    else:
        temp=final.with_suffix('.svs.partial');have=temp.stat().st_size if temp.exists() else 0
        headers={'Range':f'bytes={have}-'} if have else {}
        with requests.get(url,stream=True,headers=headers,timeout=(15,45)) as response:
            response.raise_for_status()
            if have and (response.status_code!=206 or not response.headers.get('Content-Range','').startswith(f'bytes {have}-')):
                have=0
            h=hashlib.md5()
            if have:
                with temp.open('rb') as f:
                    for block in iter(lambda:f.read(4<<20),b''):h.update(block)
            with temp.open('ab' if have else 'wb') as f:
                for block in response.iter_content(4<<20):
                    if block:f.write(block);h.update(block)
                f.flush();os.fsync(f.fileno())
        digest=h.hexdigest()
        if temp.stat().st_size!=record['expected_bytes'] or digest!=record['expected_md5']:
            raise ValueError(f"Fresh download size/MD5 mismatch: {record['patient']}")
        temp.replace(final)
    return dict(patient=record['patient'],file_id=record['file_id'],url=url,
        local_path=str(final.resolve()),expected_bytes=record['expected_bytes'],md5=digest,
        verified=True,seconds=time.monotonic()-start)


def fetch(record,cache):
    for attempt in range(4):
        try:return fetch_once(record,cache)
        except requests.RequestException:
            if attempt==3:raise
            time.sleep(1+attempt)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--plan',type=Path,required=True);p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--workers',type=int,default=2)
    a=p.parse_args();table=pd.read_csv(a.plan);a.cache.mkdir(parents=True,exist_ok=True)
    frozen=pd.read_csv(C.FROZEN_MANIFEST,sep='\t').set_index('id')
    for r in table.itertuples():
        row=frozen.loc[r.file_id]
        if row.file_name!=r.file_name or row.md5sum!=r.expected_md5 or row['size']!=r.expected_bytes:
            raise ValueError('QC request differs from frozen GDC metadata')
    missing_bytes=sum(r.expected_bytes for r in table.itertuples() if not (a.cache/r.file_id/r.file_name).exists())
    if shutil.disk_usage(a.cache).free<missing_bytes+4*1024**3:raise OSError('Insufficient local cache space plus4GiB reserve')
    records=[];errors=[]
    with ThreadPoolExecutor(a.workers) as pool:
        tasks={pool.submit(fetch,r,a.cache):r for r in table.to_dict('records')}
        for task in as_completed(tasks):
            try:result=task.result()
            except Exception as exc:
                errors.append(dict(patient=tasks[task]['patient'],error=str(exc)))
                atomic_text(a.output/'download_errors.json',json.dumps(errors,indent=2)+'\n')
                print(f"[failed] {tasks[task]['patient']}: {exc}",flush=True)
                continue
            records.append(result)
            atomic_text(a.output/'working_copy_receipts.json',json.dumps(records,indent=2)+'\n')
            print(f"[gdc] {len(records)}/{len(table)} {result['patient']} MD5 verified",flush=True)
    if errors:raise SystemExit('Some working copies failed; verified files retained for resume')
    paths={r['patient']:r['local_path'] for r in records};table['raw_path']=table.patient.map(paths)
    atomic_text(a.output/'working_copy_plan.csv',table.to_csv(index=False))


if __name__=='__main__':main()
