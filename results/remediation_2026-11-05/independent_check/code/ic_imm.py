import sys; sys.path.insert(0,'results/remediation_2026-11-05/independent_check/code')
from ic_core import *
T=ic_load.tcga(); C=ic_load.cptac(); S=clin()
H=hallmark(); Hs=[g for g in H if g not in PT+FAO+['FBP1']]
Hs_m=[g for g in Hs if g not in MYE]
rng=np.random.default_rng(1)
for nm,X,cov in [('TCGA',T,['purity_absolute','grade_high','stage_high','age','sex_male']),('CPTAC',C,None)]:
    pt,_=zs(X,PT); h,gh=zs(X,Hs_m); 
    for fl in [True,False]:
        my,gm=zs(X,MYE,floor=fl)
        if nm=='TCGA':
            d=pd.DataFrame({'pt':pt,'h':h,'my':my}).join(S[cov],how='inner').dropna()
            Z=np.column_stack([rcs(d.pt.values),d[cov].values])
        else:
            cl=pd.read_csv('ccrcc_data/cptac_ccrcc/clinical.csv'); 
            if fl: print(cl.columns.tolist()[:40])
            d=None
        if d is not None:
            print(nm,'floor',fl,'n',len(d),'myeloid genes',len(gm),'hallmark genes',len(gh),'partial r',partial_r(d.my,d.h,Z))
            if fl:
                # site-cluster bootstrap
                d['tss']=[i.split('-')[1] for i in d.index]; sites=d.tss.unique(); gr={s:d[d.tss==s] for s in sites}
                bs=[]
                for b in range(1000):
                    ss=rng.choice(sites,len(sites))
                    dd=pd.concat([gr[s] for s in ss]); Zb=np.column_stack([rcs(dd.pt.values),dd[cov].values])
                    try: bs.append(partial_r(dd.my,dd.h,Zb))
                    except Exception: pass
                print(' site-cluster boot 95%',np.percentile(bs,[2.5,97.5]),len(sites))
