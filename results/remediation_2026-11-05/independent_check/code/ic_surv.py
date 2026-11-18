import sys; sys.path.insert(0,'results/remediation_2026-11-05/independent_check/code')
from ic_core import *
from lifelines import CoxPHFitter
T=ic_load.tcga(); S=clin()
H=hallmark(); Hs=[g for g in H if g not in PT+FAO+['FBP1']]
pt,_=zs(T,PT); h,gh=zs(T,Hs)
d=pd.DataFrame({'pt':pt,'h':h}).join(S[['age','sex_male','grade_high','stage_high','purity_absolute','os_time','os_event']],how='inner').dropna()
d=d[d.os_time>0]; print(len(d),d.os_event.sum(),len(gh))
for c in ['pt','h']: d[c]=(d[c]-d[c].mean())/d[c].std(ddof=0)
d['ptxh']=d.pt*d.h
def fit(cols):
    m=CoxPHFitter().fit(d[cols+['os_time','os_event','stage_high']],'os_time','os_event',strata=['stage_high'])
    return m
cov=['age','sex_male','grade_high','purity_absolute']
for nm,cols in [('M1',['pt']+cov),('M2',['pt','h']+cov),('M3',['pt','h','ptxh']+cov)]:
    m=fit(cols); s=m.summary
    print(nm,{k:tuple(np.round(s.loc[k,['exp(coef)','exp(coef) lower 95%','exp(coef) upper 95%','p']].values.astype(float),4)) for k in ['pt','h','ptxh'] if k in s.index},'C',round(m.concordance_index_,4))
# interaction via main-model-style (age standardized?) check alt: spline test for PT
# LR test of RCS(PT) vs linear
m_lin=fit(['pt','h']+cov)
B=rcs(d.pt.values); d['b2']=B[:,1]; d['b3']=B[:,2]
m_sp=fit(['pt','b2','b3','h']+cov)
from scipy import stats
lr=2*(m_sp.log_likelihood_-m_lin.log_likelihood_); print('LR spline PT df2 p',stats.chi2.sf(lr,2))
B=rcs(d.h.values); d['c2']=B[:,1]; d['c3']=B[:,2]
m_sp=fit(['pt','h','c2','c3']+cov); lr=2*(m_sp.log_likelihood_-m_lin.log_likelihood_); print('LR spline score p',stats.chi2.sf(lr,2))
# interaction among tertiles of PT: score HR within PT-low vs PT-high
d['hi']=(d.pt>d.pt.median()).astype(int)
for k in [0,1]:
    dd=d[d.hi==k]; m=CoxPHFitter().fit(dd[['h']+cov+['os_time','os_event','stage_high']],'os_time','os_event',strata=['stage_high'])
    print('PT half',k,len(dd),dd.os_event.sum(),np.exp(m.params_['h']),np.exp(m.confidence_intervals_.loc['h']).values)
