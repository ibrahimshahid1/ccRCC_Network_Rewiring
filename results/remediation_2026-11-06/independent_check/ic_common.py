"""Independent loaders. No import from ccrcc_analysis/remediation."""
import sys, os
os.environ.setdefault("OMP_NUM_THREADS","2")
from pathlib import Path
import numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
REPO=Path("/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring")
sys.path.insert(0,str(REPO/"ccrcc_analysis"))
import modules as mod
CP=REPO/"ccrcc_data"/"cptac_ccrcc"
PT=list(mod.PT_DIFFERENTIATION_NO_FBP1)
COV4=["age","sex_male","grade_high","stage_high"]
def clin():
    c=pd.read_csv(CP/"clinical.csv").set_index("Patient_ID")
    o=pd.DataFrame(index=c.index)
    o["htype"]=c["histologic_type"]
    o["os_time"]=pd.to_numeric(c["Overall survival, days"],errors="coerce")
    o["os_event"]=pd.to_numeric(c["Survival status (1, dead; 0, alive)"],errors="coerce")
    o["age"]=pd.to_numeric(c["age"],errors="coerce")
    o["sex_male"]=(c["sex"].astype(str).str.lower()=="male").astype(float)
    o["grade_high"]=c["histologic_grade"].astype(str).str.extract(r"(G\d)")[0].map({"G1":0,"G2":0,"G3":1,"G4":1})
    o["stage_high"]=c["tumor_stage_pathological"].astype(str).map({"Stage I":0,"Stage II":0,"Stage III":1,"Stage IV":1})
    return o
def cptac_rna():
    f=pd.read_csv(CP/"transcriptomics.csv",index_col=0,low_memory=False)
    f=f.loc[~f.index.astype(str).isin(["Database_ID","Patient_ID"])].apply(pd.to_numeric,errors="coerce")
    f=f.loc[:,~f.columns.duplicated()]
    nm=f.index.astype(str)
    t=f.loc[~nm.str.endswith(".N")].astype(float); n=f.loc[nm.str.endswith(".N")].astype(float)
    t=t.div(t.sum(axis=1),axis=0)*1e6
    n=n.div(n.sum(axis=1),axis=0)*1e6
    return np.log2(t+1), np.log2(n+1)
def modscore(expr,genes):
    p=[g for g in genes if g in expr.columns]
    s=expr[p]; return ((s-s.mean(0))/(s.std(0)+1e-9)).mean(axis=1)
def zs(v): v=np.asarray(v,float); return (v-np.nanmean(v))/np.nanstd(v)
from lifelines import CoxPHFitter
def cox(frame,score,cov=COV4):
    d=frame[[score]+cov+["os_time","os_event"]].dropna(); d=d[d.os_time>0].copy()
    d[score]=zs(d[score]); d["age"]=zs(d["age"])
    s=CoxPHFitter().fit(d,"os_time","os_event").summary.loc[score]
    return dict(n=len(d),ev=int(d.os_event.sum()),hr=float(np.exp(s["coef"])),lo=float(np.exp(s["coef lower 95%"])),hi=float(np.exp(s["coef upper 95%"])))
import json
ART=REPO/"ccrcc_analysis"/"artifacts"; TC=REPO/"ccrcc_data"/"tcga_kirc"
def tcga_tumor_log():
    cache=REPO/"results/remediation_2026-11-06/independent_check/_tcga_tumor_log.npz"
    if cache.exists():
        d=np.load(cache,allow_pickle=False); return pd.DataFrame(d["X"],index=d["i"],columns=d["c"])
    pm=pd.read_csv(TC/"gencode.v36.annotation.gtf.gene.probemap",sep="\t")
    e2s=dict(zip(pm["id"].str.split(".").str[0],pm["gene"]))
    f=pd.read_csv(TC/"TCGA-KIRC.star_tpm.tsv.gz",sep="\t",index_col=0)
    f.index=[g.split(".")[0] for g in f.index]; f=f[f.index.isin(e2s)]
    f.index=[e2s[e] for e in f.index]; f=f[~f.index.duplicated(keep="first")]
    meta=pd.read_csv(ART/"samples.csv").set_index("barcode")
    cols=[b for b in f.columns if b in meta.index and meta.loc[b,"sample_type"]=="tumor"]
    t=f[cols].T.astype(np.float32)
    pat=["-".join(b.split("-")[:3]) for b in t.index]
    t["patient"]=pat; t=t.drop_duplicates("patient").set_index("patient")
    np.savez_compressed(cache,X=t.to_numpy(np.float32),i=t.index.to_numpy(str),c=t.columns.to_numpy(str))
    return t
EXT=REPO/"data"/"external"
def emtab_best():
    cache=REPO/"results/remediation_2026-11-06/independent_check/_emtab.npz"
    if cache.exists():
        d=np.load(cache,allow_pickle=False); return pd.DataFrame(d["X"],index=d["i"],columns=d["c"])
    EXPR=EXT/"emtab1980_2026-11-05"/"ccRCC_exp_log_quantile_normalized.txt"
    COM=EXT/"a_mexp_2183_comments_2026-11-05"/"A-MEXP-2183_comments.txt"; ADF=EXT/"a_mexp_2183_2026-11-05"/"A-MEXP-2183.adf.txt"
    frame=pd.read_csv(EXPR,sep="\t",dtype={"REF":str,"SystematicName":str},encoding="latin-1",low_memory=False)
    samples=[c for c in frame.columns if c.startswith("ccRCC")]
    com=pd.read_csv(COM,sep="\t",dtype=str,encoding="latin-1",low_memory=False).dropna(subset=["Comment[AEReporterName]"])
    genes=com.drop_duplicates("Comment[AEReporterName]").set_index("Comment[AEReporterName]")["Comment[GeneName]"]
    lines=ADF.read_text(encoding="latin-1").split("\n")
    start=next(i for i,l in enumerate(lines) if l.startswith("Block Column"))
    adf=pd.read_csv(ADF,sep="\t",skiprows=start,dtype=str,encoding="latin-1",low_memory=False)
    controls=set(adf.loc[adf["Reporter Group[role]"].astype(str).str.lower()=="control","Reporter Name"])
    frame=frame[~frame["REF"].isin(controls)].copy()
    pp=frame.groupby("REF")[samples].mean()
    pp["gene"]=pp.index.map(genes); pp=pp.dropna(subset=["gene"]); pp=pp[pp.gene!=pp.index]
    means=pp[samples].mean(axis=1)
    t=pd.DataFrame(dict(probe=pp.index,gene=pp.gene.to_numpy(),m=means.to_numpy()))
    ch=t.sort_values(["gene","m","probe"],ascending=[True,False,True]).drop_duplicates("gene")
    best=pp.loc[ch.probe,samples].copy(); best.index=ch.gene.to_numpy(); best=best.T
    np.savez_compressed(cache,X=best.to_numpy(np.float64),i=best.index.to_numpy(str),c=best.columns.to_numpy(str))
    return best
def emtab_clin():
    return pd.read_csv(REPO/"results/remediation_2026-11-05/s2a_third_cohort/emtab1980_patient_table.csv",index_col=0)[COV4+["os_time","os_event"]]
def surv_tcga():
    return pd.read_csv(ART/"survival_full_table.csv",index_col=0)
