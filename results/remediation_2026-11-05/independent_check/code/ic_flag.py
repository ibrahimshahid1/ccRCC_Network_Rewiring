import sys; sys.path.insert(0,'results/remediation_2026-11-05/independent_check/code')
from ic_core import *
from lifelines import CoxPHFitter
T=ic_load.tcga(); C=ic_load.cptac()
ft=((2**T.CA9-1)<20)&((2**T.NDUFA4L2-1)<100); fc=((2**C.CA9-1)<20)&((2**C.NDUFA4L2-1)<100)
print('flag TCGA',ft.sum(),'CPTAC',fc.sum())
# CPTAC PT HR with/without flag
c=pd.read_csv('ccrcc_data/cptac_ccrcc/clinical.csv').set_index('Patient_ID')
cl=pd.DataFrame(index=c.index)
cl['os_time']=pd.to_numeric(c['Overall survival, days'],errors='coerce'); cl['os_event']=pd.to_numeric(c['Survival status (1, dead; 0, alive)'],errors='coerce')
cl['age']=pd.to_numeric(c.age,errors='coerce'); cl['sex_male']=(c.sex.astype(str).str.lower()=='male').astype(float)
cl['grade_high']=c.histologic_grade.astype(str).str.extract(r'(G\d)')[0].map({'G1':0,'G2':0,'G3':1,'G4':1})
cl['stage_high']=c.tumor_stage_pathological.astype(str).map({'Stage I':0,'Stage II':0,'Stage III':1,'Stage IV':1})
pt,_=zs(C,PT)
d=pd.DataFrame({'pt':pt}).join(cl,how='inner').dropna(); d=d[d.os_time>0]
d['flag']=fc.reindex(d.index)
def hr(dd):
    dd=dd.copy(); 
    # raw PT standardized in the analysed set, age standardized
    dd['pt']=(dd.pt-dd.pt.mean())/dd.pt.std(ddof=0); dd['age']=(dd.age-dd.age.mean())/dd.age.std(ddof=0)
    m=CoxPHFitter().fit(dd[['pt','age','sex_male','grade_high','stage_high','os_time','os_event']],'os_time','os_event')
    s=m.summary.loc['pt']; return len(dd),dd.os_event.sum(),np.exp(s['coef']),np.exp(s['coef lower 95%']),np.exp(s['coef upper 95%'])
print('all',hr(d)); print('noflag',hr(d[~d.flag.astype(bool)]))
# if flagged excluded, PT standardisation inside the set; also check keeping original standardisation
