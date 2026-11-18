import sys,json,time; sys.path.insert(0,'results/remediation_2026-11-05/independent_check/code')
from ic_morph import *
import ic_morph as M
T=ic_load.tcga().loc[pats]
o=np.load(S+'obs.npz'); rna,img,h,pred=o['rna'],o['img'],o['h'],o['pred']
gs=json.load(open('results/remediation_2026-11-05/hypoxia/gene_sets.json'))
declared=set(g for v in gs['sets'].values() for g in v['genes_after_removal'])|set(gs['pt_and_fbp1'])|set(gs['fao'])
outc=set(MYE)|{'IL6'}
import re
mu=T.mean(); sd=T.std(ddof=0)
pool=[g for g in T.columns if mu[g]>=1 and sd[g]>0 and g not in declared and g not in outc and not re.match(r'^(MT-|RPL|RPS)',g)]
print('pool',len(pool))
Z=((T[pool]-mu[pool])/sd[pool]).values.astype(np.float64)
dec=pd.qcut(mu[pool].rank(method='first'),10,labels=False).values
Hs=[g for g in hallmark() if g not in PT+FAO+['FBP1']]
_,gh=zs(T,Hs); gdec=pd.qcut(mu[pool+gh].rank(method='first'),10,labels=False)  # deciles over pool+real (approx)
# decile of each real gene relative to pool distribution
cut=np.quantile(mu[pool].values,np.linspace(0,1,11)); rd=np.clip(np.searchsorted(cut,mu[gh].values,side='right')-1,0,9)
target=np.corrcoef(h,rna)[0,1]; print('target r',target)
rng=np.random.default_rng(777)
byd=[np.where(dec==k)[0] for k in range(10)]
rz=(rna-rna.mean())/rna.std()
def draw(tol=0.03):
    idx=np.array([rng.choice(byd[d]) for d in rd])
    while len(set(idx))<len(idx):
        dup=[i for i in range(len(idx)) if (idx[:i]==idx[i]).any()]
        for i in dup: idx[i]=rng.choice(byd[rd[i]])
    s=Z[:,idx].sum(1)
    def r_of(s): return np.corrcoef(s,rna)[0,1]
    cur=abs(r_of(s)-target)
    for it in range(4000):
        if cur<=tol: return idx
        i=rng.integers(len(idx)); new=rng.choice(byd[rd[i]])
        if new in idx: continue
        s2=s-Z[:,idx[i]]+Z[:,new]; c2=abs(r_of(s2)-target)
        if c2<cur or rng.random()<0.05: idx[i]=new; s=s2; cur=c2
    return None
sets=[]
t0=time.time()
NSETS=int(sys.argv[1]) if len(sys.argv)>1 else 100
while len(sets)<NSETS:
    d=draw()
    if d is not None: sets.append(d)
print('sets',len(sets),time.time()-t0)
Y=np.column_stack([Z[:,s].mean(1) for s in sets])
rs=[np.corrcoef(Y[:,j],rna)[0,1] for j in range(Y.shape[1])]; print('r with PT range',min(rs),max(rs),np.mean(rs))
T2=[];T1=[]
for st in range(0,Y.shape[1],25):
    P=M.oof(None,Y[:,st:st+25],rna)
    for j in range(P.shape[1]):
        T1.append(pspear(Y[:,st+j],P[:,j],[rna])); T2.append(pspear(Y[:,st+j],P[:,j],[rna,img]))
    print(st,time.time()-t0,flush=True)
T1=np.array(T1);T2=np.array(T2)
print('RP T2 median',np.median(T2),'q975',np.quantile(T2,.975),'max',T2.max(),'obs 0.3283 percentile',(T2<0.32826).mean()*100)
print('RP T1 median',np.median(T1),'q975',np.quantile(T1,.975))
np.savez('results/remediation_2026-11-05/independent_check/rp_morph_T1T2.npz',T1=T1,T2=T2,r=rs)
