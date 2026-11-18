"""Data-loss and incorrect-QC-exclusion regression checks."""
import sys
import hashlib
import importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"hne_pipeline"))
import config as C
from raw_slide_qc import checksum
from inventory_raw_slides import inventory


def test_inventory_distinguishes_partial_and_complete(tmp_path,monkeypatch):
    root=tmp_path/"drive";root.mkdir()
    (root/"one.svs").write_bytes(b"valid")
    (root/"two.svs.partial").write_bytes(b"part")
    selected=tmp_path/"selected.csv"
    pd.DataFrame(dict(patient=["TCGA-AA-0001","TCGA-BB-0002"],file_id=["one","two"],
                      file_name=["one.svs","two.svs"])).to_csv(selected,index=False)
    expected=tmp_path/"expected.tsv"
    pd.DataFrame(dict(id=["one","two"],md5sum=["x","y"],size=[5,8])).to_csv(expected,sep="\t",index=False)
    monkeypatch.setattr(C,"MANIFEST_CSV",selected);monkeypatch.setattr(C,"FROZEN_MANIFEST",expected)
    result=inventory(root,tmp_path/"out")
    assert result.availability_status.tolist()==["size_match","missing"]
    assert result.checksum_status.eq("not_checked").all()
    assert (root/"two.svs.partial").read_bytes()==b"part"


def test_checksum_mismatch_keeps_source_and_records_failure(tmp_path):
    source=tmp_path/"slide.svs";source.write_bytes(b"abc")
    plan=tmp_path/"plan.csv"
    pd.DataFrame([dict(patient="P1",file_id="uuid",raw_path=str(source),
                      expected_md5="0"*32,availability_pilot=True)]).to_csv(plan,index=False)
    rows=checksum(plan,tmp_path/"checks.csv")
    assert rows[0]["status"]=="md5_mismatch"
    assert source.read_bytes()==b"abc"


def test_color_flags_do_not_filter_embeddings_by_default(monkeypatch):
    import openslide
    spec=importlib.util.spec_from_file_location("extract",ROOT/"hne_pipeline/03_extract_embeddings.py")
    stage=importlib.util.module_from_spec(spec);spec.loader.exec_module(stage)
    class Slide:
        def close(self):pass
    monkeypatch.setattr(openslide,"OpenSlide",lambda *args:Slide())
    monkeypatch.setattr(stage.T,"sample_tiles",lambda *args:(
        np.array([[0,0],[448,0]]),dict(tile_l0=448,mpp=.25,n_tissue=2),Image.new("RGB",(2,1))))
    monkeypatch.setattr(stage,"read_tile",lambda *args:np.full((224,224,3),[30,0,180],np.uint8))
    monkeypatch.setattr(stage,"embed_batch",lambda batch,*args:np.ones((len(batch),1024),np.float32))
    monkeypatch.setattr(C,"APPLY_HEURISTIC_QC",False)
    emb,coords,info,_=stage.embed_slide("ignored","slide",None,"cpu",8,1)
    assert len(emb)==2 and len(coords)==2
    import json
    counts=json.loads(info["qc_counts_json"])
    assert counts["diagnostic_flags"]["blue_green_color"]==2
    assert counts["heuristic_filter_applied"] is False


def test_mask_overlap_accounts_for_uncovered_area_as_unknown():
    from grandqc_audit import rectangle_metrics
    image=Image.fromarray(np.ones((5,5),np.uint8))
    fractions,lower=rectangle_metrics(image,(-.5,-.5,1.5,1.5),4.)
    assert np.isclose(fractions[1],2.25/4)
    assert np.isclose(fractions[0],1.75/4)
    assert np.isclose(fractions.sum(),1)
    assert lower<=fractions[1]


def test_identical_feature_predictions_have_zero_paired_change():
    from artifact_sensitivity import paired_site_bootstrap
    y=np.arange(30,dtype=float);p=y*.5+np.sin(y)
    frame=paired_site_bootstrap(y,p,p,np.repeat(['A','B','C'],10),B=30)
    delta=frame[frame.condition.eq('clean_minus_original')]
    np.testing.assert_allclose(delta[['estimate','ci_lo','ci_hi']],0)


def test_working_cache_reuse_requires_exact_checksum(tmp_path,monkeypatch):
    import pytest
    import requests
    from fetch_qc_working_copies import fetch
    file_id='06ef22fc-5867-47c9-af1e-a43c4d217171'
    folder=tmp_path/file_id;folder.mkdir();path=folder/'slide.svs';path.write_bytes(b'known bytes')
    record=dict(patient='P1',file_id=file_id,file_name='slide.svs',expected_bytes=11,
                expected_md5=hashlib.md5(b'known bytes').hexdigest())
    def no_network(*args,**kwargs):raise AssertionError('No network call expected')
    monkeypatch.setattr(requests,'get',no_network)
    assert fetch(record,tmp_path)['verified'] is True
    record['expected_md5']='0'*32
    with pytest.raises(ValueError,match='not overwritten'):fetch(record,tmp_path)
    assert path.read_bytes()==b'known bytes'


def test_gdc_working_copy_retries_disconnect_and_verifies_bytes(tmp_path,monkeypatch):
    import requests
    import fetch_qc_working_copies as F
    calls=[]
    class Response:
        status_code=200;headers={}
        def __enter__(self):return self
        def __exit__(self,*args):pass
        def raise_for_status(self):pass
        def iter_content(self,*args):yield b'abc'
    def get(*args,**kwargs):
        calls.append(kwargs)
        if len(calls)==1:raise requests.ConnectionError('closed by peer')
        return Response()
    monkeypatch.setattr(requests,'get',get);monkeypatch.setattr(F.time,'sleep',lambda *args:None)
    record=dict(patient='P',file_id='06ef22fc-5867-47c9-af1e-a43c4d217171',file_name='x.svs',
                expected_bytes=3,expected_md5=hashlib.md5(b'abc').hexdigest())
    receipt=F.fetch(record,tmp_path)
    assert receipt['verified'] and len(calls)==2
    assert Path(receipt['local_path']).read_bytes()==b'abc'
