import sys; sys.path.insert(0,"/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring/results/remediation_2026-11-06/independent_check")
from ic_common import *
from scipy import stats
from sklearn.linear_model import LinearRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import SplineTransformer
SEED=20261105
R5=REPO/"results/remediation_2026-11-05"
fz=json.load(open(R5/"d02a_nephron_index/frozen_nephron_genes.json"))["genes"]
GENES=sorted({g for v in fz.values() for g in v})
tl=tcga_tumor_log().astype(np.float64)
meta=pd.read_csv(ART/"samples.csv").set_index("barcode")
# normals
pm=pd.read_csv(TC/"gencode.v36.annotation.gtf.gene.probemap",sep="\t"); e2s=dict(zip(pm["id"].str.split(".").str[0],pm["gene"]))
need=sorted(set(GENES)|set(PT)|{"SLC12A3","CA9"})
f=pd.read_csv(TC/"TCGA-KIRC.star_tpm.tsv.gz",sep="\t",index_col=0)
f.index=[g.split(".")[0] for g in f.index]; f=f[f.index.isin(e2s)]; f.index=[e2s[e] for e in f.index]; f=f[~f.index.duplicated(keep="first")]
ncols=[b for b in f.columns if b in meta.index and meta.loc[b,"sample_type"]=="normal"]
nl=f[ncols].T.astype(np.float64); del f
print("tumors",tl.shape,"normals",nl.shape)
nt_all=np.power(2.0,nl)-1
tpm_all=np.power(2.0,tl)-1
flag=pd.read_csv(R5/"d02a_nephron_index/tumor_table_TCGA.csv",index_col=0).flag_non_ccrcc_phenotype.astype(bool)
sv=surv_tcga()
COV5=COV4+["purity_absolute"]
def zz(s): s=pd.Series(s,dtype=float); return (s-s.mean())/s.std(ddof=0)
def coxhr(frame,score,cov,extra=None):
    cols=[score]+cov+(extra or [])+["os_time","os_event"]
    d=frame[cols].dropna().copy(); d=d[d.os_time>0]; d[score]=zz(d[score])
    m=CoxPHFitter().fit(d,"os_time","os_event"); r=m.summary.loc[score]
    return float(r["coef"]),float(np.exp(r["coef"])),len(d)
def oob_r2(x,y,B=500,seed=SEED):
    x=np.asarray(x,float).reshape(-1,1); y=np.asarray(y,float); rng=np.random.default_rng(seed)
    n=len(y); vals=[]; preds=np.zeros(n); cnt=np.zeros(n)
    for _ in range(B):
        idx=rng.integers(0,n,n); oob=np.setdiff1d(np.arange(n),idx)
        m=make_pipeline(SplineTransformer(n_knots=4,degree=3,include_bias=False),LinearRegression()).fit(x[idx],y[idx])
        p=m.predict(x[oob]); vals.append(1-((y[oob]-p)**2).sum()/((y[oob]-y[idx].mean())**2).sum()); preds[oob]+=p; cnt[oob]+=1
    k=cnt>0
    pt=1-((y[k]-preds[k]/cnt[k])**2).sum()/((y[k]-y[k].mean())**2).sum()
    return float(pt),float(np.percentile(vals,97.5))
def elements(idx,label):
    tlog=tl.loc[idx]; tt=tpm_all.loc[idx]; nt=nt_all
    normal=nt[GENES].median(0); bg=np.minimum(tt[GENES].quantile(0.05),normal*0.5)
    def fhat(tpm): return (tpm[GENES]-bg).clip(lower=0).div(normal-bg).median(axis=1)
    f_t=fhat(tt)
    n_pt=nt[PT].median(0)
    f_j=fhat(nt); pt_j=nt[PT].div(n_pt).median(axis=1); ratio=(pt_j/f_j.replace(0,np.nan)).dropna()
    cortex=float(ratio.quantile(.95))
    out={}
    for anchor,scale in (("median",1.0),("cortex",cortex)):
        frac=(f_t*scale).clip(upper=0.95)
        sg=np.minimum((frac.to_numpy()[:,None]*n_pt.to_numpy()[None,:])/tt[PT].to_numpy().clip(min=1e-3),1.0).mean(1)
        out[anchor]=dict(med=float(np.median(sg)),p90=float(np.quantile(sg,.9)),above=float((sg>0.5).mean()),n_above=int((sg>0.5).sum()))
    pt=modscore(tlog,PT); I=modscore(tlog,GENES)  # z_index same: mean z with std ddof1+1e-9
    # A5
    tn=tt[PT].median(0)/n_pt; a5=float(tn.max()/tn.min())
    fr=pd.DataFrame(dict(pt=pt,I=I)).join(sv[COV5+["os_time","os_event"]])
    # A4
    low=fr.I<=fr.I.median()
    sdr=float(fr.loc[low,"pt"].std()/fr.pt.std())
    try: _,hrlow,nlow=coxhr(fr[low],"pt",COV5)
    except Exception as e: hrlow=np.nan
    # A2
    b,_,_=coxhr(fr,"pt",COV5); w,_,_=coxhr(fr,"pt",COV5,["I"]); att=1-w/b
    r2,up=oob_r2(fr.I.to_numpy(),fr.pt.to_numpy())
    out.update(n=len(idx),cortex_scale=cortex,A5=a5,A4_sd=sdr,A4_hr=hrlow,A2=att,A1=r2,A1_up=up)
    A3=out["cortex"]["med"]<=.2 and out["cortex"]["p90"]<=.5
    out["met"]=dict(A1=bool(r2<=.1 and up<=.2),A2=bool(att<=.2),A3=bool(A3),A4=bool(sdr>=.8 and hrlow<1),A5=bool(a5>=3),Subset=bool(out["cortex"]["above"]>=.1),E1=bool(r2>=.3),E2=bool(att>=.5),E3=bool(out["median"]["med"]>=.5))
    print(label,json.dumps(out,default=float)); return out
allidx=list(tl.index)
res={"all":elements(allidx,"ALL")}
fl=[p for p in allidx if bool(flag.get(p,False))]; print("flagged in TCGA",len(fl))
res["noflag"]=elements([p for p in allidx if p not in set(fl)],"NOFLAG")
json.dump(res,open("ic4_admix.json","w"),indent=1,default=float)
