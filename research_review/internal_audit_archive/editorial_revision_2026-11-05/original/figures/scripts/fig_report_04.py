"""Report 04 figure: dated timeline from git log (99 commits at HEAD e9af89c) plus documented milestones."""
import subprocess, sys, datetime as dt
sys.path.insert(0, __file__.rsplit("/",1)[0])
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.dates as md, rr_style as S
S.apply()
REPO="/Users/ibrahimshahid/Documents/Github/ccRCC_Network_Rewiring"
log=subprocess.check_output(["git","-C",REPO,"log","--format=%h|%aI"],text=True).split()
C=[]
for l in log:
    h,t=l.split("|"); C.append((h,dt.datetime.fromisoformat(t.replace("Z","+00:00")).astimezone(dt.timezone.utc)))
print(len(C))
PRED_END=dt.datetime(2026,5,22,23,59,tzinfo=dt.timezone.utc)
pred=[t for h,t in C if t<=PRED_END]; ccr=[t for h,t in C if t>PRED_END]
fig,(a,b)=plt.subplots(2,1,figsize=(6.6,4.6),gridspec_kw={"height_ratios":[1.15,1],"hspace":0.55})
# (a) whole span: commits per week (bars) and milestones
import collections
def wk(t): d=t.date(); return d-dt.timedelta(days=d.weekday())
cp=collections.Counter(wk(t) for t in pred); cc=collections.Counter(wk(t) for t in ccr)
a.bar(list(cp),list(cp.values()),width=5.5,color=S.NEUTRAL,label=f"Predecessor lineage RRRM2 kidney transcriptome (n = {len(pred)} commits)")
a.bar(list(cc),list(cc.values()),width=5.5,color=S.ACCENT,label=f"ccRCC work (n = {len(ccr)} commits)")
a.set_ylabel("Commits per week"); a.set_title("(a) Commit history, 2025-12-15 to 2026-11-05"); a.set_ylim(0,52)
ms=[(dt.date(2026,5,24),"2026-05-24: PT module\ndefined and tested"),(dt.date(2026,6,26),"2026-06-26: remediation\n(mtimes)"),
(dt.date(2026,7,2),"2026-07-02: H&E labels\nfrozen"),(dt.date(2026,7,17),"2026-07-17: 01bd9a6"),
(dt.date(2026,11,4),"2026-11-04/05:\nembeddings, analysis,\nHEAD e9af89c")]
yt=[36,29,22,15,36]
for (d,l),y in zip(ms,yt):
    a.axvline(d,color=S.RULE,lw=0.6,zorder=0)
    ha="right" if d.month==11 else "left"; a.text(d+dt.timedelta(days=-3 if ha=="right" else 3),y,l,fontsize=6,color=S.INK,ha=ha,va="center")
a.xaxis.set_major_locator(md.MonthLocator()); a.xaxis.set_major_formatter(md.DateFormatter("%b\n%Y")); a.tick_params(axis="x",labelsize=6.5)
a.legend(frameon=False,fontsize=6.3,loc="upper left",bbox_to_anchor=(0.0,1.0))
a.set_xlim(dt.date(2025,12,8),dt.date(2026,11,12))
# (b) zoom 2026-05-23..24 UTC
lo=dt.datetime(2026,5,23,0,tzinfo=dt.timezone.utc); hi=dt.datetime(2026,5,25,0,tzinfo=dt.timezone.utc)
Z=[(h,t) for h,t in C if lo<=t<hi]; print(len(Z))
key={"12da22e":"harness: simulator","5c3f9df":"harness: benchmark.py","f1811f5":"first real contrasts","9975435":"network score: no prognostic value",
"fa9e3c2":"driver-mutation rewiring","9fb7440":"TOST silent-shifter redefinition","05cc7f9":"single-cell design memo","62a60e4":"scRNA first pass (confounded)",
"d9dcb5c":"scRNA neighbourhood biology","a220317":"PT module tested in TCGA bulk","ce3b99f":"CPTAC protein check of PT"}
b.eventplot([md.date2num(t) for h,t in Z],lineoffsets=0,linelengths=0.6,colors=S.ACCENT,linewidths=0.9)
order=[h for h,t in sorted(Z,key=lambda x:x[1]) if h in key]
for n,h in enumerate(order,1):
    t=dict(Z)[h]; x=md.date2num(t); lvl={9:1.3,10:-1.3,11:0.55}.get(n,[1.3,-1.3][n%2]); dx={11:0.02}.get(n,0)
    b.annotate(str(n),(x,0.3 if lvl>0 else -0.3),(x+dx,lvl),fontsize=7,fontweight="bold",color=S.ACCENT,ha="center",va="center",
      arrowprops=dict(arrowstyle="-",color=S.RULE,lw=0.5))
    print(n,h,key[h],t.isoformat())
b.set_ylim(-2.2,2.2); b.set_yticks([]); b.spines["left"].set_visible(False)
b.xaxis.set_major_locator(md.HourLocator(byhour=[0,6,12,18])); b.xaxis.set_major_formatter(md.DateFormatter("%m-%d\n%H:%M"))
b.tick_params(axis="x",labelsize=6.3); b.set_xlim(md.date2num(lo),md.date2num(hi)); b.set_xlabel("UTC commit time")
b.set_title(f"(b) 23 to 24 May 2026: every tick is a commit (n = {len(Z)}); numbered commits are keyed in the caption")
fig.savefig(f"{REPO}/research_review/figures/report_04/commit_timeline.pdf",bbox_inches="tight")
