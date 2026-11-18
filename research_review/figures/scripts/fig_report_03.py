"""Report 03 figures: (1) defects by severity and domain; (2) original vs recomputed values."""
import sys; sys.path.insert(0, __file__.rsplit("/",1)[0])
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, rr_style as S
S.apply()
OUT="/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring/research_review/figures/report_03/"
sev={"CRITICAL":["D01","D02"],"HIGH":["D03","D04","D05","D06","D07","D08"],
"MEDIUM":["D%02d"%i for i in range(9,25)],"LOW":["D25","D26","D27","D28","D29"]}
dom={"Single-cell":["D01","D19"],"Network method":["D08","D29"],
"Bulk PT modules, survival,\nmeasurement":["D02","D07","D14","D15","D16","D18","D20","D24"],
"H&E morphology study":["D04","D05","D06","D09","D10","D11","D12","D21","D25","D26","D27","D28"],
"Documentation, multiplicity,\nsoftware":["D03","D13","D17","D22","D23"]}
assert sum(len(v) for v in sev.values())==29 and sum(len(v) for v in dom.values())==29
assert sorted(sum(sev.values(),[]))==sorted(sum(dom.values(),[]))
col={"CRITICAL":S.BAD,"HIGH":S.WARN,"MEDIUM":S.INFO,"LOW":S.NEUTRAL}
fig,ax=plt.subplots(figsize=(6.4,2.7))
names=list(dom); y=np.arange(len(names))[::-1]
for yy,n in zip(y,names):
    left=0
    for s in sev:
        k=len([d for d in dom[n] if d in sev[s]])
        if k:
            ax.barh(yy,k,left=left,color=col[s],edgecolor="white",linewidth=1.2,height=0.62,label=s if yy==y[0] or False else None)
            ax.text(left+k/2,yy,str(k),ha="center",va="center",color="white",fontsize=7.5,fontweight="bold")
            left+=k
    ax.text(left+0.2,yy,f"{left}",va="center",fontsize=7.5,color=S.INK)
ax.set_yticks(y); ax.set_yticklabels(names,fontsize=7); ax.set_xlabel("Number of defects (n = 29)"); ax.set_xlim(0,17)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=col[s],label=f"{s} ({len(sev[s])})") for s in sev],frameon=False,fontsize=7,loc="lower right",ncol=1)
ax.grid(axis="x",color=S.RULE,lw=0.4); ax.set_axisbelow(True)
fig.savefig(OUT+"defects_by_severity_domain.pdf",bbox_inches="tight"); plt.close(fig)

# ---- original vs recomputed
fig,axs=plt.subplots(2,2,figsize=(6.6,5.0)); a,b,c,d=axs.flat
# (a) D01
a.bar([0,1],[491,0],color=[S.BAD,S.GOOD],width=0.55)
a.text(0,491+15,"491",ha="center",fontsize=8,fontweight="bold"); a.text(1,15,"0",ha="center",fontsize=8,fontweight="bold")
a.set_xticks([0,1]); a.set_xticklabels(["Self-inclusive normal\nreference (as in repository)","Leave-self-out\nnormal reference"],fontsize=6.8)
a.set_ylabel("Genes called rewired, BH q <= 0.10"); a.set_ylim(0,560); a.set_title("(a) D01: rewired genes of 800")
# (b) D07, D17 forest
rows=[("CPTAC adj. HR, pre-HEAD artifact\n(with .N rows; 11-gene PT; 21 events)",0.702,0.423,1.164,S.NEUTRAL),
("CPTAC adj. HR, HEAD artifact\n(no-FBP1 PT; n = 104, 21 events)",0.586,0.347,0.990,S.ACCENT),
("TCGA PT HR, PROVENANCE headline\n(n = 529, 173 events)",0.644,0.554,0.749,S.NEUTRAL),
("TCGA PT HR, HEAD primary M3\n(n = 483, 164 events)",0.637,0.551,0.736,S.ACCENT)]
for i,(l,h,lo,hi,cl) in enumerate(rows):
    yy=3-i; b.plot([lo,hi],[yy,yy],color=cl,lw=1.6); b.plot(h,yy,"o",color=cl,ms=5,mec="white",mew=0.8)
b.axvline(1,color=S.MUTED,lw=0.6,ls=":"); b.set_yticks([3,2,1,0]); b.set_yticklabels([r[0] for r in rows],fontsize=5.8)
b.set_xlabel("Hazard ratio per SD of PT score (95% CI)"); b.set_xlim(0.3,1.25); b.set_title("(b) D07, D17: stored estimates")
# (c) D08
labs=["Benchmark\nscore","Sensitivity"]; rd=[0.5684,0.3333]; hd=[0.473,0.1426]; x=np.arange(2)
c.bar(x-0.18,rd,0.34,color=S.NEUTRAL,label="README.md"); c.bar(x+0.18,hd,0.34,color=S.ACCENT,label="Re-run at HEAD")
for xi,v in zip(x-0.18,rd): c.text(xi,v+0.012,f"{v:.3f}",ha="center",fontsize=7)
for xi,v in zip(x+0.18,hd): c.text(xi,v+0.012,f"{v:.3f}",ha="center",fontsize=7)
c.set_xticks(x); c.set_xticklabels(labs,fontsize=7); c.set_ylim(0,0.7); c.legend(frameon=False,fontsize=7,loc="upper right")
c.set_title("(c) D08: benchmark, documented vs re-run")
# (d) D09
rep=[0.476,0.445,0.452,0.481,0.458]
d.plot(range(1,6),rep,"o",color=S.ACCENT,ms=5,label="Single repeat (5 site partitions)")
d.axhline(0.4789,color=S.GOOD,lw=1.2,label="Ensemble of 5 repeats (0.4789)")
d.axhline(np.mean(rep),color=S.NEUTRAL,lw=0.8,ls="--",label=f"Mean single repeat ({np.mean(rep):.3f})")
d.set_ylim(0.40,0.52); d.set_xticks(range(1,6)); d.set_xlabel("CV repeat"); d.set_ylabel("Spearman rho, image vs RNA PT")
d.legend(frameon=False,fontsize=6.3,loc="lower right"); d.set_title("(d) D09: per-repeat vs ensemble rho")
for ax in (a,b,c,d): ax.grid(axis="y" if ax is not b else "x",color=S.RULE,lw=0.4); ax.set_axisbelow(True)
fig.tight_layout(h_pad=1.6,w_pad=1.2)
fig.savefig(OUT+"original_vs_recomputed.pdf",bbox_inches="tight")
