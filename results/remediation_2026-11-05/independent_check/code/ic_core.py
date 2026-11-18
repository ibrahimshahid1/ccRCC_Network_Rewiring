import sys,json,numpy as np,pandas as pd
sys.path.insert(0,'results/remediation_2026-11-05/independent_check/code')
import ic_load
PT=['LRP2','CDHR5','SLC22A5','GATM','GLYAT','MIOX','CUBN','SLC34A1','ALDOB','PCK1']
FAO=['CPT1A','CPT2','ACADM','ACADVL','HADHA','HADHB','ACOX1','EHHADH','ECI1']
MYE=['IL6','CXCL1','CXCL2','CXCL3','CXCL8','PTGS2','IL1B','CXCL5','CCL2','S100A8','S100A9','SPP1','IL1RN']
ANGI6=['VEGFA','KDR','ESM1','PECAM1','ANGPTL4','CD34']
def hallmark(name='Hypoxia'):
    for l in open('data/external/enrichr_hallmark_2026-11-05/MSigDB_Hallmark_2020.txt'):
        p=l.rstrip('\n').split('\t')
        if p[0]==name: return [g for g in p[2:] if g]
def zs(X,genes,floor=True):
    g=[x for x in genes if x in X.columns]
    if floor:
        mu=X[g].mean(); sd=X[g].std(ddof=0)
        g=[x for x in g if mu[x]>=1 and sd[x]>0]
    else:
        sd=X[g].std(ddof=0); g=[x for x in g if sd[x]>0]
    Z=(X[g]-X[g].mean())/X[g].std(ddof=0)
    return Z.mean(axis=1),g
def rcs(x,probs=(.05,.35,.65,.95)):
    t=np.quantile(x,probs); k=len(t); sc=(t[-1]-t[0])**2
    cube=lambda u:np.clip(u,0,None)**3
    cols=[np.asarray(x,float)]
    for j in range(k-2):
        cols.append((cube(x-t[j])-cube(x-t[k-2])*(t[k-1]-t[j])/(t[k-1]-t[k-2])+cube(x-t[k-1])*(t[k-2]-t[j])/(t[k-1]-t[k-2]))/sc)
    return np.column_stack(cols)
def resid(y,X):
    X=np.column_stack([np.ones(len(y)),X]); b=np.linalg.lstsq(X,y,rcond=None)[0]; return y-X@b
def partial_r(y,x,Z):
    return np.corrcoef(resid(np.asarray(y,float),Z),resid(np.asarray(x,float),Z))[0,1]
def clin():
    S=pd.read_csv('ccrcc_analysis/artifacts/survival_full_table.csv').set_index('patient')
    return S
