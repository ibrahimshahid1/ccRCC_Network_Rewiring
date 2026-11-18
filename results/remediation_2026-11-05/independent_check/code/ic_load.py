import numpy as np,pandas as pd,os
S='/private/tmp/claude-501/-Users-ibrahimshahid-Documents-Github-ccRCC-Network-Rewiring/db36d260-afbe-4373-a786-3c312124dedd/scratchpad/ic/'
def tcga():
    p=S+'tcga.pkl'
    if os.path.exists(p): return pd.read_pickle(p)
    pm=pd.read_csv('ccrcc_data/tcga_kirc/gencode.v36.annotation.gtf.gene.probemap',sep='\t')
    e2s=dict(zip(pm['id'].str.split('.').str[0],pm['gene']))
    f=pd.read_csv('ccrcc_data/tcga_kirc/TCGA-KIRC.star_tpm.tsv.gz',sep='\t',index_col=0)
    f.index=[g.split('.')[0] for g in f.index]
    f=f[f.index.isin(e2s)]; f.index=[e2s[x] for x in f.index]; f=f[~f.index.duplicated(keep='first')]
    t=f.T
    t=t[[b.split('-')[3][:2]=='01' for b in t.index]]
    t['patient']=['-'.join(b.split('-')[:3]) for b in t.index]
    t=t.drop_duplicates('patient').set_index('patient').astype(np.float32)
    t.to_pickle(p); return t
def cptac():
    p=S+'cptac.pkl'
    if os.path.exists(p): return pd.read_pickle(p)
    f=pd.read_csv('ccrcc_data/cptac_ccrcc/transcriptomics.csv',index_col=0,low_memory=False)
    f=f.loc[~f.index.astype(str).isin(['Database_ID','Patient_ID'])].apply(pd.to_numeric,errors='coerce')
    f=f.loc[:,~f.columns.duplicated()]
    t=f.loc[~f.index.astype(str).str.endswith('.N')]
    # linear w/ totals ~5e5 -> per-1e6, then log2(+1)
    tpm=t.astype(float).div(t.astype(float).sum(axis=1),axis=0)*1e6
    out=np.log2(tpm+1).astype(np.float32)
    out.to_pickle(p); return out
if __name__=='__main__':
    a=tcga(); print(a.shape, a.iloc[:2,:3]); b=cptac(); print(b.shape,b.index[:3].tolist(), b.sum(axis=1).head(2))
