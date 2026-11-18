import h5py,glob,numpy as np,os
S='/private/tmp/claude-501/-Users-ibrahimshahid-Documents-Github-ccRCC-Network-Rewiring/db36d260-afbe-4373-a786-3c312124dedd/scratchpad/ic/'
fs=sorted(glob.glob('data/embeddings/*.h5')); pats=[];X=[]
for f in fs:
    with h5py.File(f) as h: X.append(h['emb'][:].astype(np.float64).mean(0))
    pats.append(os.path.basename(f)[:-3])
X=np.array(X); np.savez(S+'my_mean_emb.npz',X=X,patients=np.array(pats))
c=np.load('results/hne_pt_morphology/runs/xps_2026-11-04_v1/input_audit/mean_embeddings.npz')
idx={p:i for i,p in enumerate(c['patients'])}
d=np.array([np.abs(c['X'][idx[p]]-X[i]).max() for i,p in enumerate(pats)])
print(len(pats),'max abs diff vs opus mean_embeddings',d.max(), 'same set',set(pats)==set(c['patients']))
