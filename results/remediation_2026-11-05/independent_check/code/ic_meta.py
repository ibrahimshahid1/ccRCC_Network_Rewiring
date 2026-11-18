import numpy as np
from scipy import stats, optimize
def reml(y,v,hk=True):
    y=np.asarray(y,float); v=np.asarray(v,float); k=len(y)
    def nll(t):
        w=1/(v+t); mu=(w*y).sum()/w.sum()
        return 0.5*(np.log(v+t).sum()+np.log(w.sum())+(w*(y-mu)**2).sum())
    r=optimize.minimize_scalar(nll,bounds=(0,10*max(1,np.var(y))+1),method='bounded',options={'xatol':1e-10})
    t=r.x if nll(r.x)<nll(0) else 0.0
    w=1/(v+t); mu=(w*y).sum()/w.sum(); se=np.sqrt(1/w.sum())
    wald=(mu-1.96*se,mu+1.96*se)
    q=(w*(y-mu)**2).sum()/(k-1)
    se_hk=np.sqrt(q/w.sum()); se_hk2=np.sqrt(max(q,1)/w.sum())
    tc=stats.t.ppf(.975,k-1)
    hkci=(mu-tc*se_hk,mu+tc*se_hk); hkci2=(mu-tc*se_hk2,mu+tc*se_hk2)
    pi=tc2=stats.t.ppf(.975,k-2); pis=np.sqrt(t+se**2)
    pi=(mu-tc2*pis,mu+tc2*pis)
    wf=1/v; muf=(wf*y).sum()/wf.sum(); Q=(wf*(y-muf)**2).sum(); I2=max(0,(Q-(k-1))/Q)
    return dict(mu=mu,tau2=t,wald=wald,hk=hkci,hk_trunc=hkci2,pi=pi,I2=I2,Q=Q,k=k)
