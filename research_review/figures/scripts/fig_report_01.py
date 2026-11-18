"""Report 01 figure 2: what commit e9af89c changed, by area, from git diff --numstat."""
import subprocess, collections, sys
sys.path.insert(0, __file__.rsplit("/",1)[0])
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, rr_style as S
S.apply()
REPO="/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring"
out=subprocess.check_output(["git","-C",REPO,"diff","--numstat","e9af89c~1","e9af89c"],text=True)
def area(p):
    if p.startswith("results/hne_pt_morphology/runs/"): return "Run outputs and annotation packets\n(results/.../runs)"
    if p.startswith("results/"): return "Study plan, labels, reports\n(results/hne_pt_morphology)"
    if p.startswith("hne_pipeline/tests") or p.startswith("tests/"): return "Tests"
    if p.startswith("hne_pipeline/"): return "H&E pipeline code, docs, locks\n(hne_pipeline/)"
    if p.startswith("ccrcc_analysis/artifacts"): return "Regenerated artifacts\n(ccrcc_analysis/artifacts)"
    if p.startswith("ccrcc_analysis/"): return "Analysis code\n(ccrcc_analysis/*.py)"
    return "Root review documents\n(AUDIT, PROJECT_REPORT, other)"
A=collections.defaultdict(lambda:[0,0,0])
for line in out.splitlines():
    a,d,p=line.split("\t",2)
    k=area(p); A[k][0]+=1
    if a!="-": A[k][1]+=int(a); A[k][2]+=int(d)   # binary files count as files, 0 lines
tot=[sum(v[i] for v in A.values()) for i in range(3)]
print(tot); 
assert tot==[333,137005,1424], tot
rows=sorted(A.items(), key=lambda kv:-(kv[1][1]+kv[1][2]))
fig,(a1,a2)=plt.subplots(1,2,figsize=(6.6,2.9),sharey=True,gridspec_kw={"width_ratios":[1,1.15],"wspace":0.08})
ys=range(len(rows))[::-1]
for y,(k,v) in zip(ys,rows):
    a1.barh(y,v[0],color=S.ACCENT,height=0.6); a1.text(v[0]+3,y,str(v[0]),va="center",fontsize=7,color=S.INK)
    a2.barh(y+0.17,max(v[1],0.8),color=S.INFO,height=0.3,label="added" if y==max(ys) else None)
    a2.barh(y-0.17,max(v[2],0.8),color=S.BAD,height=0.3,label="deleted" if y==max(ys) else None)
    a2.text(max(v[1],1)*1.3,y+0.17,f"+{v[1]:,}",va="center",fontsize=6.5,color=S.INK)
    a2.text(max(v[2],1)*1.3,y-0.17,f"-{v[2]:,}",va="center",fontsize=6.5,color=S.INK)
a1.set_yticks(list(ys)); a1.set_yticklabels([k for k,_ in rows],fontsize=6.8)
a1.set_xlabel("Files changed"); a1.set_xlim(0,300); a1.set_title("(a) Files")
a2.set_xscale("log"); a2.set_xlim(0.8,1e7); a2.set_xlabel("Lines (log scale)"); a2.set_title("(b) Lines")
a2.legend(frameon=False,fontsize=7,loc="lower right")
for a in (a1,a2): a.grid(axis="x",color=S.RULE,lw=0.4); a.set_axisbelow(True)
fig.savefig("/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring/research_review/figures/report_01/commit_e9af89c_by_area.pdf",bbox_inches="tight")
