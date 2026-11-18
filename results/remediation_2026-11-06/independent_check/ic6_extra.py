import sys; sys.path.insert(0,"/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring/results/remediation_2026-11-06/independent_check")
from ic_common import *
F=json.load(open("ic3_filter.json")); distal=F["distal"]
c=clin(); tl,nl=cptac_rna()
non=[p for p in tl.index if c.htype.get(p)=="non-Clear Cell renal cell carcinoma"]
d=c.loc[non]; print("annotated in model:",d[COV4+["os_time","os_event"]].dropna().shape[0],"deaths",int(d.os_event.sum()))
print("normals paired with annotated:",[p for p in non if (p+".N") in nl.index])
ccs=[p for p in tl.index if c.htype.get(p)=="Clear cell renal cell carcinoma"]
flag=pd.read_csv(REPO/"results/remediation_2026-11-05/d02a_nephron_index/tumor_table_CPTAC.csv",index_col=0).flag_non_ccrcc_phenotype.astype(bool)
fl=set(flag[flag].index)
dg=[g for g in distal if g in tl.columns]
allpt=modscore(tl,PT); allco=modscore(tl,dg)
for lab,idx in (("clear",ccs),("clear_noflag",[p for p in ccs if p not in fl])):
  for std in ("rebuilt","alltumor"):
    fr=c.reindex(idx)[COV4+["os_time","os_event"]].copy()
    if std=="rebuilt": fr["pt"]=modscore(tl.loc[idx],PT); fr["co"]=modscore(tl.loc[idx],dg)
    else: fr["pt"]=allpt.reindex(idx); fr["co"]=allco.reindex(idx)
    m=cox(fr,"co")
    j=fr[["pt","co"]+COV4+["os_time","os_event"]].dropna(); j=j[j.os_time>0].copy()
    for k in ("pt","co","age"): j[k]=zs(j[k])
    s=CoxPHFitter().fit(j,"os_time","os_event").summary
    f=lambda t:(round(float(np.exp(s.loc[t,'coef'])),3),round(float(np.exp(s.loc[t,'coef lower 95%'])),3),round(float(np.exp(s.loc[t,'coef upper 95%'])),4))
    print(lab,std,"marg co",round(m['hr'],3),round(m['lo'],3),round(m['hi'],3),"joint pt",f("pt"),"co",f("co"))
