import sys; sys.path.insert(0,"/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring/results/remediation_2026-11-06/independent_check")
from ic_common import *
gs=json.load(open(REPO/"results/remediation_2026-11-05/hypoxia/gene_sets.json"))
ALLDEC=sorted({g for v in gs["sets"].values() for g in v["genes_after_removal"]})
OUTC=sorted(set(mod.MYELOID_INFLAMMATION)|set(mod.IMMUNE)|set(mod.STROMAL)|set(mod.T_EFFECTOR)|set(mod.IMMOTION_MYELOID)|set(mod.JAVELIN26))
exG=set(gs["pt_and_fbp1"])|set(gs["fao"])|set(ALLDEC)
exR=exG|set(OUTC)
def z1(a): a=np.asarray(a,float); return (a-a.mean(0))/(a.std(0,ddof=1)+1e-9)
def resid(Y,D):
    Q,_=np.linalg.qr(D); return Y-Q@(Q.T@Y)
def run(name,expr,seed,N=1000):
    expr=expr.astype(np.float32); mean=expr.mean(0); sd=expr.std(0,ddof=1); ok=((sd>0)&(mean>=1.0)).to_numpy()
    okp=lambda ex:[g for g,f in zip(expr.columns,ok) if f and g not in ex and not g.startswith(("MT-","RPL","RPS"))]
    pg=okp(exG); G=z1(expr[pg].to_numpy(np.float32)).mean(1).astype(float)
    pool=okp(exR); P=expr[pool].to_numpy(np.float32); pm=P.mean(0); Z=((P-pm)/(P.std(0,ddof=1)+1e-9)).astype(np.float32)
    edges=np.quantile(pm,np.linspace(0,1,11)[1:-1]); dec=np.digitize(pm,edges); by={d:np.flatnonzero(dec==d) for d in range(10)}
    pts=[g for g in PT if sd[g]>0]; pt=z1(expr[pts].to_numpy(float)).mean(1)
    D=np.column_stack([np.ones(len(G)),G]); rp=resid(pt[:,None],D)[:,0]
    rng=np.random.default_rng(55)
    out={}
    for nm,genes in (("FAO",list(mod.FATTY_ACID_OXIDATION)),("myeloid",list(mod.MYELOID_INFLAMMATION))):
        used=[g for g in genes if sd[g]>0 and mean[g]>=1.0]
        sc=z1(expr[used].to_numpy(float)).mean(1); pr=float(np.corrcoef(rp,resid(sc[:,None],D)[:,0])[0,1])
        cnt=pd.Series(np.digitize(expr[used].mean(0).to_numpy(float),edges)).value_counts()
        S=np.empty((len(G),N))
        for i in range(N):
            idx=np.concatenate([rng.choice(by[int(d)],int(c),replace=False) for d,c in cnt.items()]); S[:,i]=Z[:,idx].mean(1)
        R=resid(S,D); rr=(R*rp[:,None]).sum(0)/np.sqrt((R*R).sum(0)*(rp@rp))
        q=np.percentile(rr,[2.5,97.5]); out[nm]=dict(partial=pr,pct=float((rr<=pr).mean()*100),q025=float(q[0]),q975=float(q[1]),beyond=bool(pr<q[0] or pr>q[1]))
        print(name,nm,out[nm],flush=True)
    return out
o={}
o["TCGA"]=run("TCGA",tcga_tumor_log(),11)
o["CPTAC"]=run("CPTAC",cptac_rna()[0],12)
json.dump(o,open("ic2b_givenG.json","w"),indent=1)
