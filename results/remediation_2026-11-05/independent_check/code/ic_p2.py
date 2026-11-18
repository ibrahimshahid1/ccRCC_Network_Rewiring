import sys; sys.path.insert(0,'results/remediation_2026-11-05/independent_check/code')
from ic_core import *
T=ic_load.tcga(); C=ic_load.cptac(); S=clin()
lib={}
for l in open('data/external/enrichr_hallmark_2026-11-05/MSigDB_Hallmark_2020.txt'):
    p=l.rstrip('\n').split('\t'); lib[p[0]]=[g for g in p[2:] if g]
print(len(lib))
cl=pd.read_csv('ccrcc_data/cptac_ccrcc/clinical.csv').set_index('Patient_ID')
cc=pd.DataFrame(index=cl.index)
cc['age']=pd.to_numeric(cl.age,errors='coerce'); cc['sex_male']=(cl.sex.astype(str).str.lower()=='male').astype(float)
cc['grade_high']=cl.histologic_grade.astype(str).str.extract(r'(G\d)')[0].map({'G1':0,'G2':0,'G3':1,'G4':1})
cc['stage_high']=cl.tumor_stage_pathological.astype(str).map({'Stage I':0,'Stage II':0,'Stage III':1,'Stage IV':1})
out={}
for nm,X,cov,cdf in [('TCGA',T,['purity_absolute','grade_high','stage_high','age','sex_male'],S),('CPTAC',C,['grade_high','stage_high','age','sex_male'],cc)]:
    pt,_=zs(X,PT); my,_=zs(X,MYE)
    res={}
    for k,g in lib.items():
        gg=[x for x in g if x not in PT+FAO+['FBP1']+MYE]
        if len(gg)<5: continue
        h,gu=zs(X,gg)
        if len(gu)<3: continue
        d=pd.DataFrame({'pt':pt,'h':h,'my':my}).join(cdf[cov],how='inner').dropna()
        Z=np.column_stack([rcs(d.pt.values),d[cov].values])
        res[k]=partial_r(d.my,d.h,Z)
    s=pd.Series(res).sort_values(ascending=False); out[nm]=s
    print(nm,'rank of Hypoxia',list(s.index).index('Hypoxia')+1,'of',len(s)); print(s.head(8).round(3).to_dict())
