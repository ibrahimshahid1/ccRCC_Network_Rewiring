import sys; sys.path.insert(0,"/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring/results/remediation_2026-11-06/independent_check")
from ic_common import *
import json
c=clin(); tl,nl=cptac_rna()
print("histologic_type counts:",c.htype.value_counts().to_dict())
print("RNA tumors",tl.shape,"normals",nl.shape)
flag=pd.read_csv(REPO/"results/remediation_2026-11-05/d02a_nephron_index/tumor_table_CPTAC.csv",index_col=0).flag_non_ccrcc_phenotype.astype(bool)
flagged=[p for p in flag[flag].index if p in tl.index]
print("flagged",flagged)
CC="Clear cell renal cell carcinoma"
ccs=[p for p in tl.index if c.htype.get(p)==CC]; non=[p for p in tl.index if c.htype.get(p)=="non-Clear Cell renal cell carcinoma"]
print("RNA tumors clear",len(ccs),"non",len(non),sorted(non))
ccf=[p for p in ccs if p not in flagged]
sets={"all":list(tl.index),"flagged_excl":[p for p in tl.index if p not in flagged],"clear":ccs,"clear_noflag":ccf}
allscore=modscore(tl,PT)
out={}
for k,idx in sets.items():
    for std in ("rebuilt","alltumor"):
        fr=c.reindex(idx)[COV4+["os_time","os_event"]].copy()
        fr["pt"]=(modscore(tl.loc[idx],PT) if std=="rebuilt" else allscore.loc[idx])
        r=cox(fr,"pt"); out[f"{k}|{std}"]=r
        print(k,std,r)
json.dump(out,open("ic1_cptac.json","w"),indent=1)
