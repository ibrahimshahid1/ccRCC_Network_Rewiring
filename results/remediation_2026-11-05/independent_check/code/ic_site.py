import sys; sys.path.insert(0,'results/remediation_2026-11-05/independent_check/code')
import numpy as np,pandas as pd
from scipy import stats
from lifelines import CoxPHFitter
from ic_meta import reml
X='results/hne_pt_morphology/runs/xps_2026-11-04_v1/'
mil=pd.read_csv(X+'oof_abmil.csv',index_col=0)
rid=pd.read_csv('results/remediation_2026-11-05/d09_d11_ridge/fast_ridge_oof.csv',index_col=0)
f=pd.DataFrame(dict(tss=mil.tss.astype(str),rna=mil.rna_pt_identity_no_fbp1,mil=mil.img_pt_identity_no_fbp1,ridge=rid.fast_ridge_ensemble.reindex(mil.index)))
print(len(f), f.tss.value_counts().head(9).to_dict())
for s in ['mil','ridge']:
    rows=[]
    for site,p in f.groupby('tss'):
        n=len(p)
        if n<20: continue
        r=stats.spearmanr(p[s],p.rna).statistic; rows.append((site,n,r,np.arctanh(r),1.06/(n-3)))
    t=pd.DataFrame(rows,columns=['site','n','rho','z','v']); 
    r=reml(t.z,t.v)
    print(s,'k',r['k'],'N',t.n.sum(),'rho',np.tanh(r['mu']),'HK',np.tanh(r['hk']),'HKtrunc',np.tanh(r['hk_trunc']),'wald',np.tanh(r['wald']),'PI',np.tanh(r['pi']),'I2',r['I2'],'tau2',r['tau2'])
print(t)
# HR part
S=pd.read_csv('ccrcc_analysis/artifacts/survival_full_table.csv')
S['tss']=S.patient.str.split('-').str[1]
S=S.dropna(subset=['pt_no_fbp1','age','sex_male','grade_high','stage_high','purity_absolute','os_time','os_event'])
S=S[S.os_time>0]
print('n',len(S),S.os_event.sum())
for c in ['pt_no_fbp1','age','purity_absolute']: S[c]=(S[c]-S[c].mean())/S[c].std(ddof=0)
cov=['age','sex_male','grade_high','stage_high','purity_absolute']
c0=CoxPHFitter().fit(S[['pt_no_fbp1']+cov+['os_time','os_event','tss']],'os_time','os_event',strata=['tss']) if False else None
# global site-stratified Cox with PT and covariates
c=CoxPHFitter().fit(S[['pt_no_fbp1']+cov+['os_time','os_event','tss']],'os_time','os_event',strata=['tss'])
print(c.summary[['exp(coef)','exp(coef) lower 95%','exp(coef) upper 95%']])
b=c.params_[cov]
S['LP']=S[cov].values@b.values
rows=[]
for site,p in S.groupby('tss'):
    if len(p)>=20 and p.os_event.sum()>=5:
        m=CoxPHFitter().fit(p[['pt_no_fbp1','LP','os_time','os_event']],'os_time','os_event')
        rows.append((site,len(p),p.os_event.sum(),m.params_['pt_no_fbp1'],m.standard_errors_['pt_no_fbp1']))
t=pd.DataFrame(rows,columns=['site','n','d','b','se']); print(t)
r=reml(t.b,t.se**2)
print('k',r['k'],'N',t.n.sum(),'D',t.d.sum(),'HR',np.exp(r['mu']),'HK',np.exp(r['hk']),'trunc',np.exp(r['hk_trunc']),'PI',np.exp(r['pi']),'I2',r['I2'],'tau2',r['tau2'])
# one-stage on eligible sites with interaction
E=S[S.tss.isin(t.site)]
c1=CoxPHFitter().fit(E[['pt_no_fbp1']+cov+['os_time','os_event','tss']],'os_time','os_event',strata=['tss'])
print('one-stage eligible',np.exp(c1.params_['pt_no_fbp1']),np.exp(c1.confidence_intervals_.loc['pt_no_fbp1']).values, len(E))
# free covariate sensitivity
rows=[]
for site,p in S.groupby('tss'):
    if p.os_event.sum()>=15:
        m=CoxPHFitter().fit(p[['pt_no_fbp1']+cov+['os_time','os_event']],'os_time','os_event')
        rows.append((site,len(p),p.os_event.sum(),m.params_['pt_no_fbp1'],m.standard_errors_['pt_no_fbp1'],np.exp(m.params_['pt_no_fbp1'])))
t2=pd.DataFrame(rows,columns=['site','n','d','b','se','hr']);print(t2)
r=reml(t2.b,t2.se**2); print('free k',r['k'],'HR',np.exp(r['mu']),'HK',np.exp(r['hk']),'PI',np.exp(r['pi']),'I2',r['I2'])
