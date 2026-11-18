import sys,json,re; sys.path.insert(0,'results/remediation_2026-11-05/independent_check/code')
from ic_core import *
HIF=['CA9','VEGFA','EGLN3','BNIP3','BNIP3L','FAM162A','DDIT4','LDHA','PGK1','NDRG1','ADM']
gs=json.load(open('results/remediation_2026-11-05/hypoxia/gene_sets.json'))
declared=set(g for v in gs['sets'].values() for g in v['genes_after_removal'])|set(gs['pt_and_fbp1'])|set(gs['fao'])
outc=set(MYE)|{'IL6'}
for nm,X in [('TCGA',ic_load.tcga()),('CPTAC',ic_load.cptac())]:
    mu=X.mean(); sd=X.std(ddof=0)
    pt,_=zs(X,PT); hf,g=zs(X,HIF); r=np.corrcoef(pt,hf)[0,1]
    pool=[x for x in X.columns if mu[x]>=1 and sd[x]>0 and x not in declared and x not in outc and not re.match(r'^(MT-|RPL|RPS)',x)]
    Z=((X[pool]-mu[pool])/sd[pool]).values.astype(np.float64)
    cut=np.quantile(mu[pool].values,np.linspace(0,1,11)); dec=np.clip(np.searchsorted(cut,mu[pool].values,side='right')-1,0,9)
    rd=np.clip(np.searchsorted(cut,mu[g].values,side='right')-1,0,9)
    byd=[np.where(dec==k)[0] for k in range(10)]
    rng=np.random.default_rng(3); rz=(pt.values-pt.mean())/pt.std(ddof=0)
    rs=[]
    for _ in range(2000):
        idx=[rng.choice(byd[d],replace=False) for d in rd]
        s=Z[:,idx].mean(1); rs.append(np.corrcoef(s,pt.values)[0,1])
    rs=np.array(rs)
    # bootstrap CI
    bs=[]
    for _ in range(1000):
        i=rng.integers(0,len(pt),len(pt))
        bs.append(np.corrcoef(pt.values[i],hf.values[i])[0,1])
    print(nm,len(g),'r',r,'boot',np.percentile(bs,[2.5,97.5]),'pctile in R-E',(rs<r).mean()*100,'R-E median',np.median(rs),np.quantile(rs,[.025,.975]))
