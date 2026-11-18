import sys; sys.path.insert(0,"/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring/results/remediation_2026-11-06/independent_check")
from ic_common import *
gs=json.load(open(REPO/"results/remediation_2026-11-05/hypoxia/gene_sets.json"))
ALLDEC=sorted({g for v in gs["sets"].values() for g in v["genes_after_removal"]})
OUTC=sorted(set(mod.MYELOID_INFLAMMATION)|set(mod.IMMUNE)|set(mod.STROMAL)|set(mod.T_EFFECTOR)|set(mod.IMMOTION_MYELOID)|set(mod.JAVELIN26))
excl=set(gs["pt_and_fbp1"])|set(gs["fao"])|set(ALLDEC)|set(OUTC)
FAO=list(mod.FATTY_ACID_OXIDATION); MY=list(mod.MYELOID_INFLAMMATION)
def z1(a): a=np.asarray(a,float); return (a-a.mean(0))/(a.std(0,ddof=1)+1e-9)
def run(name,expr,seed,N=2000):
    expr=expr.astype(np.float32)
    mean=expr.mean(0); sd=expr.std(0,ddof=1)
    ok=(sd>0)&(mean>=1.0)
    pool=[g for g,f in zip(expr.columns,ok.to_numpy()) if f and g not in excl and not g.startswith(("MT-","RPL","RPS"))]
    pts=[g for g in PT if g in expr.columns and sd[g]>0]
    pt=z1(expr[pts].to_numpy(float)).mean(1)
    P=expr[pool].to_numpy(np.float32); pm=P.mean(0); ps=P.std(0,ddof=1)
    Z=((P-pm)/(ps+1e-9)).astype(np.float32)
    edges=np.quantile(pm,np.linspace(0,1,11)[1:-1]); dec=np.digitize(pm,edges)
    by={d:np.flatnonzero(dec==d) for d in range(10)}
    ptc=(pt-pt.mean())/np.linalg.norm(pt-pt.mean())
    # sd tercile cells
    ter=np.zeros(len(pool),int); sde={}
    for d in range(10):
        e=np.quantile(ps[by[d]],[1/3,2/3]); sde[d]=e; ter[by[d]]=np.digitize(ps[by[d]],e)
    cell={(d,t):np.flatnonzero((dec==d)&(ter==t)) for d in range(10) for t in range(3)}
    rng=np.random.default_rng(seed)
    res={}
    for nm,genes in (("FAO",FAO),("myeloid",MY)):
        meas=[g for g in genes if g in expr.columns]
        used=[g for g in meas if sd[g]>0 and mean[g]>=1.0]
        sc=z1(expr[used].to_numpy(float)).mean(1)
        r=float(np.corrcoef(sc,pt)[0,1])
        td=np.digitize(expr[used].mean(0).to_numpy(float),edges)
        cnt=pd.Series(td).value_counts()
        rs=np.empty(N)
        for i in range(N):
            idx=np.concatenate([rng.choice(by[int(d)],int(c),replace=False) for d,c in cnt.items()])
            s=Z[:,idx].mean(1); s=s-s.mean(); rs[i]=(s@ptc)/np.linalg.norm(s)
        tsd=expr[used].std(0,ddof=1).to_numpy(float)
        cells=[(int(d),int(np.digitize(s_,sde[int(d)]))) for d,s_ in zip(td,tsd)]
        cc=pd.Series(cells).value_counts()
        rs2=np.empty(N)
        for i in range(N):
            idx=np.concatenate([rng.choice(cell[c],min(int(k),len(cell[c])),replace=False) for c,k in cc.items()])
            s=Z[:,idx].mean(1); s=s-s.mean(); rs2[i]=(s@ptc)/np.linalg.norm(s)
        q=np.percentile(rs,[2.5,97.5]); q2=np.percentile(rs2,[2.5,97.5])
        res[nm]=dict(cohort=name,n=len(expr),pool=len(pool),measured=len(meas),used=len(used),r=r,pct_RE=float((rs<=r).mean()*100),med_RE=float(np.median(rs)),q025=float(q[0]),q975=float(q[1]),pct_RES=float((rs2<=r).mean()*100),med_RES=float(np.median(rs2)),
                    q025S=float(q2[0]),q975S=float(q2[1]),N=N)
        print(res[nm],flush=True)
    return res
out={}
t=tcga_tumor_log(); print("TCGA tumors",t.shape)
out["TCGA"]=run("TCGA",t,987001)
tl,_=cptac_rna(); print("CPTAC",tl.shape)
out["CPTAC"]=run("CPTAC",tl,987002)
json.dump(out,open("ic2_random.json","w"),indent=1)
