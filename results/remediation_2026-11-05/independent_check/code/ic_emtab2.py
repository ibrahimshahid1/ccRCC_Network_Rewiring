import sys; sys.path.insert(0,'results/remediation_2026-11-05/independent_check/code')
exec(open('results/remediation_2026-11-05/independent_check/code/ic_emtab.py').read().split("# Spearman with nephron")[0].replace("print(","(lambda *a,**k:None)("))
import numpy as np
from lifelines import CoxPHFitter
FAO=['CPT1A','CPT2','ACADM','ACADVL','HADHA','HADHB','ACOX1','EHHADH','ECI1']
dd=d2.copy()
mu=expr.mean(axis=1); pool=[g for g in expr.index if mu[g]>=mu.median() and g not in PT+FAO]
print('pool',len(pool))
Zall=expr.loc[pool].apply(lambda r:(r-r.mean())/r.std(ddof=0),axis=1)
Zall=Zall.loc[:, [c for c in expr.columns]]
idx=dd.index
rng=np.random.default_rng(5)
hrs=[]
base=dd[['age','sex_male','grade_high','stage_high','T','E']].copy()
for i in range(1000):
    gs=rng.choice(len(pool),10,replace=False)
    s=Zall.iloc[gs].mean(axis=0).loc[idx]; s=(s-s.mean())/s.std(ddof=0)
    b=base.copy(); b['pt']=s.values
    try:
        m=CoxPHFitter().fit(b,'T','E'); hrs.append(m.params_['pt'])
    except Exception: pass
hrs=np.array(hrs); print(len(hrs),'median HR',np.exp(np.median(hrs)),'PT percentile',(hrs<np.log(0.66983)).mean()*100)
