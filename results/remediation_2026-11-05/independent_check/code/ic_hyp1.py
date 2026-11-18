import sys; sys.path.insert(0,'results/remediation_2026-11-05/independent_check/code')
from ic_core import *
T=ic_load.tcga(); C=ic_load.cptac()
H=hallmark(); print(len(H), 'shared with PT/FAO/FBP1',[g for g in H if g in PT+FAO+['FBP1']], 'shared with MYE',[g for g in H if g in MYE],'with angi6',[g for g in H if g in ANGI6])
Hs=[g for g in H if g not in PT+FAO+['FBP1']]
for nm,X in [('TCGA',T),('CPTAC',C)]:
    pt,g=zs(X,PT); h,gh=zs(X,Hs)
    print(nm,len(g),len(gh),'r(PT,Hallmark)',np.corrcoef(pt,h)[0,1])
    # A1: R2 on RCS(PT)
    B=rcs(pt.values); r=resid(h.values,B); print(' A1 R2',1-r.var()/h.var(ddof=0))
    dec=pd.qcut(pt,10,labels=False); print(' A2 SD ratio',np.mean([h[dec==k].std(ddof=0) for k in range(10)])/h.std(ddof=0))
