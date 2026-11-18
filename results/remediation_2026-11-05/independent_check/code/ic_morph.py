import sys,json,time; sys.path.insert(0,'results/remediation_2026-11-05/independent_check/code')
from ic_core import *
from scipy import stats
OMP=1
S='/private/tmp/claude-501/-Users-ibrahimshahid-Documents-Github-ccRCC-Network-Rewiring/db36d260-afbe-4373-a786-3c312124dedd/scratchpad/ic/'
c=np.load(S+'my_mean_emb.npz'); X=c['X']; pats=list(c['patients'])
A=pd.read_csv('results/hne_pt_morphology/runs/xps_2026-11-04_v1/cv_assignments.csv',dtype={'tss':str})
site=A.drop_duplicates('patient').set_index('patient').loc[pats,'tss'].values
pos={p:i for i,p in enumerate(pats)}
splits=[]
for rep in range(5):
    a=A[A.repeat==rep]
    for f in sorted(a.fold.unique()):
        te=np.array([pos[p] for p in a[a.fold==f].patient]); tr=np.setdiff1d(np.arange(len(pats)),te); splits.append((rep,tr,te))
print(len(splits),'splits; test counts',sum(len(s[2]) for s in splits)/5)
# site-held-out check
for rep,tr,te in splits[:5]: assert not set(site[tr])&set(site[te])
ALPH=np.logspace(0,6,7)
def std(Xa,Xb):
    m=Xa.mean(0); s=Xa.std(0); s[s==0]=1; return (Xa-m)/s,(Xb-m)/s
def dual(Ztr,Zte,Ytr,alphas):
    ybar=Ytr.mean(0); K=Ztr@Ztr.T; w,U=np.linalg.eigh(K); w=np.clip(w,0,None); Ac=(Zte@Ztr.T)@U; co=U.T@(Ytr-ybar)
    return {a:Ac@(co/(w[:,None]+a))+ybar for a in alphas}
def gkf(groups,k=3):
    ug=np.unique(groups); rng=np.random.RandomState(0)
    # sklearn GroupKFold deterministic: assign largest groups to emptiest fold
    from sklearn.model_selection import GroupKFold
    return list(GroupKFold(k).split(np.zeros(len(groups)),groups=groups))
def fit_predict(tr,te,Y):
    Xtr,Xte=X[tr],X[te]; Ytr=Y[tr]
    mse=np.zeros((len(ALPH),Y.shape[1]))
    for itr,ite in gkf(site[tr]):
        Za,Zb=std(Xtr[itr],Xtr[ite]); pr=dual(Za,Zb,Ytr[itr],ALPH)
        for i,a in enumerate(ALPH): mse[i]+=((pr[a]-Ytr[ite])**2).sum(0)
    best=ALPH[mse.argmin(0)]
    Ztr,Zte=std(Xtr,Xte); pr=dual(Ztr,Zte,Ytr,ALPH)
    out=np.zeros((len(te),Y.shape[1]))
    for a in np.unique(best): out[:,best==a]=pr[a][:,best==a]
    return out
def oof(Y_fn,Y,rna,resid_fold=True):
    n,P=Y.shape; out=np.zeros((5,n,P))
    for rep,tr,te in splits:
        if resid_fold:
            B=np.column_stack([np.ones(len(tr)),rcs(rna[tr])]); 
            # fit on train, residual for train rows only (targets for training)
            beta=np.linalg.lstsq(B,Y[tr],rcond=None)[0]; Yt=Y.copy(); Yt[tr]=Y[tr]-B@beta
        else: Yt=Y
        out[rep][te]=fit_predict(tr,te,Yt)[:]
    return out.mean(0)
def rk(a): return stats.rankdata(a,axis=0) if np.ndim(a)>1 else stats.rankdata(a)
def pspear(y,x,covs):
    Z=np.column_stack([rcs(rk(c)) for c in covs])
    return partial_r(rk(y),rk(x),Z)
if __name__=='__main__':
    T=ic_load.tcga(); T=T.loc[pats]
    rna,_=zs(T,PT); rna=rna.values
    t0=time.time()
    img=oof(None,rna[:,None],rna,resid_fold=False)[:,0]
    print('image PT rho',stats.spearmanr(img,rna).statistic,time.time()-t0)
    H=hallmark(); Hs=[g for g in H if g not in PT+FAO+['FBP1']]
    h,gh=zs(T,Hs); h=h.values; print('hallmark genes',len(gh))
    pred=oof(None,h[:,None],rna)[:,0]
    print('T1',pspear(h,pred,[rna]),'T2',pspear(h,pred,[rna,img]))
    np.savez(S+'obs.npz',rna=rna,img=img,h=h,pred=pred)
