import sys; sys.path.insert(0,"/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring/results/remediation_2026-11-06/independent_check")
from ic_common import *
R5=REPO/"results/remediation_2026-11-05"
line=[l for l in (R5/"d14_pt_definitions/raw_enrichr/PanglaoDB_Augmented_2021.txt").read_text().splitlines() if l.split("\t")[0]=="Distal Tubule Cells"][0]
parts=line.split("\t"); distal=[g.split(",")[0] for g in parts[2:] if g]
print("distal list",len(distal),len(set(distal)))
d=np.load(R5/"d02_scrna_tables/pseudobulk_cp10k.npz",allow_pickle=True)
groups=d["groups"]; genes=d["genes"]; M=d["mean_cp10k"].astype(float)
meta=pd.read_csv(R5/"d02_scrna_tables/pseudobulk_meta.csv").set_index("group")
meta=meta.loc[groups]
ok=((meta.dataset=="normal")&(meta.cells>=20)).to_numpy()
print("qualifying donor-type rows",ok.sum())
types=sorted(meta.anno[ok].unique()); print(types)
tm=np.vstack([M[ok&(meta.anno==t).to_numpy()].mean(0) for t in types])  # types x genes
gi={g:i for i,g in enumerate(genes)}
rows=[]
for g in distal:
    if g not in gi: rows.append((g,None,None)); continue
    v=tm[:,gi[g]]
    rows.append((g,types[int(np.argmax(v))] if v.max()>0 else None,float(v.max())))
df=pd.DataFrame(rows,columns=["gene","top","max"])
print(df.top.fillna("absent/zero").value_counts().to_string())
dist={"DCT","CNT","TAL","PC","IC-A","IC-B","IC-PC"}
ptstate={"PT-A","PT-B","PT-C"}
n_dc=df.top.isin(["DCT","CNT"]).sum(); n_pt=df.top.isin(ptstate).sum(); n_tl=df.top.isin(["DL","tAL","TAL"]).sum(); n_pi=df.top.isin(["PC","IC-A","IC-B","IC-PC"]).sum()
n_abs=df.top.isna().sum(); n_else=len(df)-n_dc-n_pt-n_tl-n_pi-n_abs
print("DCT/CNT",n_dc,"PT",n_pt,"limb/TAL",n_tl,"PC/IC",n_pi,"else",n_else,"absent",n_abs)
r1=df[df["max"]>=1]; print("reach 1 CP10K",len(r1),"of which PT",r1.top.isin(ptstate).sum())
ptp=set(PT)
keep=df[df.top.isin(dist)&~df.gene.isin(ptp)]
print("keep",len(keep)); print(keep.top.value_counts().to_string())
print("PCK1 in distal:", "PCK1" in distal, df[df.gene=="PCK1"].values)
keep2=df[df.top.isin(["DCT","CNT"])&~df.gene.isin(ptp)]
print("DCT/CNT only",len(keep2))
print("kept reaching 1 CP10K",(keep["max"]>=1).sum())
json.dump(dict(distal=distal,keep=keep.gene.tolist(),keep_dc=keep2.gene.tolist(),top=dict(zip(df.gene,df.top))),open("ic3_filter.json","w"))
