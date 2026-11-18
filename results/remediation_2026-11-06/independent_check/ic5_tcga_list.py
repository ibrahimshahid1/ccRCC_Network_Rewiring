import sys; sys.path.insert(0,"/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring/results/remediation_2026-11-06/independent_check")
from ic_common import *
d=pd.read_excel(REPO/"data/external/tcga_ccrcc_list_2026-11-06/ricketts_opendata_NIHMS958988-supplement-2.xlsx",header=0)
d=d.rename(columns={"bcr_patient_barcode":"p","PanKidney Pathology":"path"})
print(len(d),d.path.value_counts().to_dict())
tl=tcga_tumor_log(); sv=surv_tcga()
ours=list(tl.index); L=d.set_index("p").path
print("ours",len(ours),"listed",sum(p in L.index for p in ours),"ccRCC",sum(L.get(p)=="ccRCC" for p in ours),"ChRCC",sum(L.get(p)=="ChRCC" for p in ours),"absent",sum(p not in L.index for p in ours))
print("listed ccRCC not ours",sorted(set(L[L=="ccRCC"].index)-set(ours)))
print("other path labels among ours",pd.Series([L.get(p,"absent") for p in ours]).value_counts().to_dict())
cc=[p for p in ours if L.get(p)=="ccRCC"]
flag=pd.read_csv(REPO/"results/remediation_2026-11-05/d02a_nephron_index/tumor_table_TCGA.csv",index_col=0).flag_non_ccrcc_phenotype.astype(bool)
fl=flag[flag].index.tolist(); print("flagged",len(fl),pd.Series([L.get(p,"absent") for p in fl]).value_counts().to_dict(), "CW-5591:",L.get("TCGA-CW-5591"))
unfl=[p for p in ours if p not in set(fl)]; print("unflagged",pd.Series([L.get(p,"absent") for p in unfl]).value_counts().to_dict())
COV5=COV4+["purity_absolute"]
pt_all=modscore(tl,PT)
res={}
for form,cov in (("adjusted",COV5),("nopurity",COV4)):
    fr0=sv[cov+["os_time","os_event"]].copy()
    fr0["pt"]=pt_all.reindex(fr0.index); r0=cox(fr0,"pt",cov)
    res[form]={"ref":r0}
    for std in ("rebuilt","alltumor"):
        fr=sv.reindex(cc)[cov+["os_time","os_event"]].copy()
        fr["pt"]=modscore(tl.loc[cc],PT).reindex(fr.index) if std=="rebuilt" else pt_all.reindex(fr.index)
        res[form][std]=cox(fr,"pt",cov)
    print(form,res[form])
json.dump(res,open("ic5_tcga_list.json","w"),indent=1)
