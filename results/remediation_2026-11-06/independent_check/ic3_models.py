import sys; sys.path.insert(0,"/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring/results/remediation_2026-11-06/independent_check")
from ic_common import *
F=json.load(open("ic3_filter.json")); distal,keep,keepdc=F["distal"],F["keep"],F["keep_dc"]
nonpt=json.load(open(REPO/"results/remediation_2026-11-05/d02a_nephron_index/frozen_nephron_genes.json"))["genes"]
nonpt=sorted({g for v in nonpt.values() for g in v})
t=tcga_tumor_log(); tl,_=cptac_rna(); eb=emtab_best()
print("emtab",eb.shape)
coh={"TCGA":(t,surv_tcga()[COV4+["os_time","os_event"]]),"CPTAC":(tl,clin()[COV4+["os_time","os_event"]]),"E-MTAB-1980":(eb,emtab_clin())}
def lab(hr_lo,hr_hi): return None
res={}
for name,(X,cv) in coh.items():
    fr=cv.copy()
    S={"pt":PT,"unf":distal,"filt":keep,"dc":keepdc,"idx":nonpt}
    meas={}
    for k,g in S.items():
        gg=[x for x in g if x in X.columns]; meas[k]=len(gg)
        fr[k]=modscore(X,gg).reindex(fr.index)
    out=dict(measured=meas, shared_idx_filt=len(set(keep)&set(nonpt)))
    for k in ("pt","unf","filt","dc","idx"):
        out["marg_"+k]=cox(fr,k)
    for k in ("unf","filt","dc"):
        j=fr[["pt",k]+COV4+["os_time","os_event"]].dropna(); j=j[j.os_time>0].copy()
        for c in ("pt",k,"age"): j[c]=zs(j[c])
        s=CoxPHFitter().fit(j,"os_time","os_event").summary
        o={}
        for term in ("pt",k):
            o[term]=dict(hr=float(np.exp(s.loc[term,"coef"])),lo=float(np.exp(s.loc[term,"coef lower 95%"])),hi=float(np.exp(s.loc[term,"coef upper 95%"])))
        o["n"]=len(j); o["ev"]=int(j.os_event.sum()); o["r"]=float(j[["pt",k]].corr().iloc[0,1])
        p,q=o["pt"],o[k]
        o["label"]="specific to PT" if (p["hi"]<1 or p["lo"]>1) and (q["lo"]<=1<=q["hi"]) else "not separable"
        out["joint_"+k]=o
    res[name]=out
    print(name,json.dumps(out,indent=0,default=str)[:100]); 
    for k,v in out.items(): print("  ",k,v)
json.dump(res,open("ic3_models.json","w"),indent=1)
