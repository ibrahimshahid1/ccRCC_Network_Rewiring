import sys; sys.path.insert(0,'results/remediation_2026-11-05/independent_check/code')
from ic_core import *
sys.path.insert(0,'ccrcc_analysis')
C=ic_load.cptac()
c=pd.read_csv('ccrcc_data/cptac_ccrcc/clinical.csv').set_index('Patient_ID')
cl=pd.DataFrame(index=c.index)
cl['age']=pd.to_numeric(c.age,errors='coerce'); cl['sex_male']=(c.sex.astype(str).str.lower()=='male').astype(float)
cl['grade_high']=c.histologic_grade.astype(str).str.extract(r'(G\d)')[0].map({'G1':0,'G2':0,'G3':1,'G4':1})
cl['stage_high']=c.tumor_stage_pathological.astype(str).map({'Stage I':0,'Stage II':0,'Stage III':1,'Stage IV':1})
H=hallmark(); Hs=[g for g in H if g not in PT+FAO+['FBP1']+MYE]
pt,_=zs(C,PT); h,gh=zs(C,Hs); my,_=zs(C,MYE)
d=pd.DataFrame({'pt':pt,'h':h,'my':my}).join(cl,how='inner').dropna()
cov=['grade_high','stage_high','age','sex_male']
Z=np.column_stack([rcs(d.pt.values),d[cov].values]); print(len(d),len(gh),partial_r(d.my,d.h,Z))
rng=np.random.default_rng(2); bs=[]
for b in range(2000):
    dd=d.iloc[rng.integers(0,len(d),len(d))]; bs.append(partial_r(dd.my,dd.h,np.column_stack([rcs(dd.pt.values),dd[cov].values])))
print(np.percentile(bs,[2.5,97.5]))
