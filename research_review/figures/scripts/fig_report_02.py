"""Report 02 figure: analyses by domain and implementation status (matrix of counts).
The 31 rows are the entries of research_review/02_analysis_inventory.md (index table, 1 to 30 with 7a and 7b)."""
import sys; sys.path.insert(0, __file__.rsplit("/",1)[0])
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, rr_style as S
from matplotlib.colors import LinearSegmentedColormap
S.apply()
# (entry id, domain, status). #26 PARTIAL (results BLOCKED); #22 VALIDATED (primary H2 BLOCKED); #28 theory.
E=[("1","Synthetic benchmark","VALIDATED"),
("2","Bulk network contrasts","COMPLETED_UNVERIFIED"),("3","Bulk network contrasts","SUPERSEDED"),
("4","Bulk network contrasts","SUPERSEDED"),("5","Bulk network contrasts","SUPERSEDED"),
("6","Single-cell","INVALID"),("7a","Single-cell","VALIDATED"),("7b","Single-cell","INVALID"),
("8","Single-cell","COMPLETED_UNVERIFIED"),("9","Single-cell","COMPLETED_UNVERIFIED"),
("10","Bulk PT modules and survival","SUPERSEDED"),("11","Bulk PT modules and survival","COMPLETED_UNVERIFIED"),
("12","Bulk PT modules and survival","VALIDATED"),("13","Bulk PT modules and survival","VALIDATED"),
("14","Bulk PT modules and survival","COMPLETED_UNVERIFIED"),("15","Bulk PT modules and survival","COMPLETED_UNVERIFIED"),
("16","Bulk PT modules and survival","COMPLETED_UNVERIFIED"),("17","Bulk PT modules and survival","COMPLETED_UNVERIFIED"),
("18","Bulk PT modules and survival","COMPLETED_UNVERIFIED"),
("19","H&E morphology","VALIDATED"),("20","H&E morphology","COMPLETED_UNVERIFIED"),("21","H&E morphology","VALIDATED"),
("22","H&E morphology","VALIDATED"),("23","H&E morphology","VALIDATED"),("24","H&E morphology","COMPLETED_UNVERIFIED"),
("25","H&E morphology","COMPLETED_UNVERIFIED"),("26","H&E morphology","PARTIAL"),("27","H&E morphology","VALIDATED"),
("28","Theory, access, planning","NOT APPLICABLE"),("29","Theory, access, planning","BLOCKED"),("30","Theory, access, planning","PLANNED")]
assert len(E)==31
doms=["Synthetic benchmark","Bulk network contrasts","Single-cell","Bulk PT modules and survival","H&E morphology","Theory, access, planning"]
sts=["VALIDATED","COMPLETED_UNVERIFIED","PARTIAL","SUPERSEDED","INVALID","BLOCKED","PLANNED","NOT APPLICABLE"]
M=np.zeros((len(doms),len(sts)),int); ids={}
for i,d,s in E:
    M[doms.index(d),sts.index(s)]+=1; ids.setdefault((d,s),[]).append(i)
cm=LinearSegmentedColormap.from_list("b",["#FFFFFF","#9DBBD6","#1B4F72"])
fig,ax=plt.subplots(figsize=(6.6,3.3))
ax.imshow(M,cmap=cm,vmin=0,vmax=8,aspect="auto")
for r in range(len(doms)):
    for c in range(len(sts)):
        if M[r,c]:
            ax.text(c,r-0.12,str(M[r,c]),ha="center",va="center",fontsize=9,fontweight="bold",color="white" if M[r,c]>=5 else S.INK)
            ax.text(c,r+0.25,",".join(ids[(doms[r],sts[c])]),ha="center",va="center",fontsize=5.6,color="white" if M[r,c]>=5 else S.MUTED)
ax.set_xticks(range(len(sts))); ax.set_xticklabels([s.replace("_","_\n") if s=="COMPLETED_UNVERIFIED" else s.replace(" ","\n") for s in sts],fontsize=6.3)
ax.xaxis.tick_top(); ax.set_yticks(range(len(doms))); ax.set_yticklabels(doms,fontsize=7)
ax.set_xticks(np.arange(-.5,len(sts),1),minor=True); ax.set_yticks(np.arange(-.5,len(doms),1),minor=True)
ax.grid(which="minor",color=S.RULE,lw=0.6); ax.tick_params(which="both",length=0)
for sp in ax.spines.values(): sp.set_visible(False)
ax.text(len(sts)-0.5,len(doms)-0.35,"n = 31 inventory entries",ha="right",va="top",fontsize=6.5,color=S.MUTED)
fig.savefig("/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring/research_review/figures/report_02/analyses_by_status_domain.pdf",bbox_inches="tight")
print(M.sum(0), M.sum(1))
