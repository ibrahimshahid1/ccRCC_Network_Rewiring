"""Sequential native-tile QC with one isolated, time-bounded worker per slide."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import subprocess
import sys
import time
import pandas as pd
from contracts import atomic_text

WORKER='''import json,sys
from pathlib import Path
from types import SimpleNamespace
sys.path.insert(0,sys.argv[1])
from raw_slide_qc import inspect
record=json.loads(sys.stdin.read())
row,tiles=inspect(SimpleNamespace(**record),Path(sys.argv[2]))
print(json.dumps(dict(row=row,tiles=tiles)))
'''


def run(plan,output,images,timeout=60):
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    rows=pd.read_csv(output/'slide_qc.csv').to_dict('records') if (output/'slide_qc.csv').exists() else []
    tiles=pd.read_csv(output/'tile_diagnostics.csv').to_dict('records') if (output/'tile_diagnostics.csv').exists() else []
    completed={r['patient'] for r in rows if r['status']=='sampled_reads_passed'}
    for record in pd.read_csv(plan).to_dict('records'):
        if record['patient'] in completed:continue
        start=time.monotonic()
        process=subprocess.Popen([sys.executable,'-c',WORKER,str(Path(__file__).resolve().parent),str(Path(images).resolve())],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
        try:
            stdout,stderr=process.communicate(json.dumps(record),timeout=timeout)
        except subprocess.TimeoutExpired:
            process.kill()
            note=dict(status='external_read_timeout',patient=record['patient'],timeout_seconds=timeout,
                      child_pid=process.pid,kill_requested=True,source_files_modified=False,
                      note='No further reads scheduled. A kernel-blocked process can persist until I/O returns.')
            atomic_text(output/'resume_status.json',json.dumps(note,indent=2)+'\n')
            print(json.dumps(note),flush=True)
            return 1
        if process.returncode:
            atomic_text(output/'resume_status.json',json.dumps(dict(status='worker_failed',patient=record['patient'],error=stderr),indent=2)+'\n')
            return 1
        result=json.loads(stdout);row=result['row'];row['seconds']=time.monotonic()-start
        rows=[r for r in rows if r['patient']!=record['patient']]+[row]
        tiles=[r for r in tiles if r['patient']!=record['patient']]+result['tiles']
        atomic_text(output/'slide_qc.csv',pd.DataFrame(rows).to_csv(index=False))
        atomic_text(output/'tile_diagnostics.csv',pd.DataFrame(tiles).to_csv(index=False))
        print(f"[qc] {len(rows)}/25 {record['patient']} passed {row['seconds']:.1f}s",flush=True)
    atomic_text(output/'resume_status.json',json.dumps(dict(status='complete',n_completed=len(rows),source_files_modified=False),indent=2)+'\n')
    return 0


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--plan',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--images',type=Path,required=True);p.add_argument('--timeout',type=int,default=60)
    a=p.parse_args();raise SystemExit(run(a.plan,a.output,a.images,a.timeout))

if __name__=='__main__':main()
