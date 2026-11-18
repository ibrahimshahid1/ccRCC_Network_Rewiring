"""Publication layouts from existing result files; no analysis models or targets are refitted."""
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
R=Path(__file__).resolve().parents[3]; D=R/'results/remediation_2026-11-05'; X=R/'results/hne_pt_morphology/runs/xps_2026-11-04_v1'; F=R/'research_review/publication/figures'; F.mkdir(exist_ok=True)
BLUE='#2166AC'; ORANGE='#C65B26'; GRAY='#61666D'; INK='#20252B'; GREEN='#27806B'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':9,'axes.titleweight':'bold','axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':7.5,'legend.frameon':False,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#84909A','axes.linewidth':0.6,'pdf.fonttype':42,'savefig.bbox':'tight','savefig.pad_inches':0.10})
used=set()
def read(p,**kw):
 p=Path(p); used.add(p); return pd.read_csv(p,**kw)
def load(p):
 p=Path(p); used.add(p); return json.loads(p.read_text())
def panel(ax,k,title):ax.set_title(f'{k}  {title}',loc='left',pad=9)
def save(fig,name):
 fig.savefig(F/f'{name}.pdf');fig.savefig(F/f'{name}.png',dpi=180);plt.close(fig)
def forest(ax,rows,log=True):
 for i,(label,v,lo,hi,col) in enumerate(rows):
  y=len(rows)-1-i; ax.plot([lo,hi],[y,y],color=col,lw=1.4);ax.plot(v,y,'o',color=col,ms=4.5)
 ax.set_yticks(range(len(rows))[::-1],[r[0] for r in rows]);ax.axvline(1 if log else 0,color=GRAY,lw=.8,ls='--');ax.grid(axis='x',alpha=.18)
 if log:ax.set_xscale('log');ax.set_xticks([.4,.6,.8,1,1.2],[.4,.6,.8,1,1.2]);ax.minorticks_off()
t=read(D/'d02a_nephron_index/tumor_table_TCGA.csv',index_col=0);c=read(D/'d02a_nephron_index/tumor_table_CPTAC.csv',index_col=0)
cond=read(D/'d02a_nephron_index/d02a_conditional_results.csv')
def get(cohort,analysis):return cond[(cond.cohort==cohort)&(cond.analysis==analysis)].iloc[0]
defs=read(D/'d14_pt_definitions/pt_definitions.csv',index_col='definition');cp=read(D/'d07_cptac/cptac_survival_estimates.csv')
# Figure 1: associations and molecular context.
fig,ax=plt.subplots(2,2,figsize=(7.15,6.0),layout='constrained');fig.set_constrained_layout_pads(w_pad=.08,h_pad=.08,wspace=.10,hspace=.12)
f=t.dropna(subset=['pt','os_time','os_event']);ter=np.digitize(f.pt,f.pt.quantile([1/3,2/3]).values)
for i,(name,color) in enumerate([('Lowest PT',ORANGE),('Middle PT',GRAY),('Highest PT',BLUE)]):
 sub=f[ter==i];km=KaplanMeierFitter().fit(sub.os_time/365.25,sub.os_event)
 ax[0,0].step(km.survival_function_.index,km.survival_function_.iloc[:,0],where='post',color=color,lw=1.4,label=f'{name} (n={len(sub)})')
ax[0,0].set(xlim=(0,10),ylim=(0,1.03),xlabel='Follow-up (years)',ylabel='Overall survival');ax[0,0].legend(loc='lower left');panel(ax[0,0],'a','TCGA survival by PT tertile')
tr=get('TCGA','HR PT adjusted');cr=get('CPTAC','HR PT adjusted');dt=defs.loc['PanglaoDB distal tubule (comparator)'];pr=cp[(cp.score=='PT no-FBP1, protein')&(cp.method=='Cox unpenalized')].iloc[0]
rows=[('TCGA PT',tr.estimate,tr.ci_lo,tr.ci_hi,BLUE),('TCGA distal',dt.tcga_hr,dt.tcga_lo,dt.tcga_hi,GRAY),('CPTAC PT',cr.estimate,cr.ci_lo,cr.ci_hi,ORANGE),('CPTAC protein',pr.HR,pr.lo,pr.hi,ORANGE)]
forest(ax[0,1],rows);ax[0,1].set(xlim=(.35,1.25),xlabel='Adjusted HR per SD (95% CI)');panel(ax[0,1],'b','Clinical-adjusted associations')
for a,col,name,k in [(ax[1,0],'fao','FAO score','c'),(ax[1,1],'myeloid','Myeloid inflammation score','d')]:
 for tab,cohort,color,marker in [(t,'TCGA',BLUE,'o'),(c,'CPTAC',ORANGE,'s')]:
  rr=stats.pearsonr(tab.pt,tab[col]).statistic;a.scatter(tab.pt,tab[col],s=9 if marker=='o' else 13,alpha=.45,marker=marker,c=color,linewidths=0,label=f'{cohort}: r={rr:.3f}')
 a.set(xlabel='PT score',ylabel=name);a.legend(loc='upper left' if col=='fao' else 'upper right');panel(a,k,'PT and '+('FAO' if col=='fao' else 'myeloid expression'))
save(fig,'figure1_molecular')
# Figure 2: linear calibration with a true zero, bulk controls, and gene ratios.
fig,ax=plt.subplots(2,2,figsize=(7.15,6.25),layout='constrained');fig.set_constrained_layout_pads(w_pad=.08,h_pad=.08,wspace=.10,hspace=.12)
mix=read(D/'d02a_nephron_index/insilico_mixtures.csv')
for cohort,color in [('TCGA',BLUE),('CPTAC',ORANGE)]:
 z=mix[mix.cohort==cohort];a=ax[0,0];a.plot(z.true_f,z.f_median_mean,'o-',color=color,ms=3.5,label=cohort);a.fill_between(z.true_f,z.f_median_q10,z.f_median_q90,color=color,alpha=.14)
a.plot([0,.3],[0,.3],color=GRAY,ls='--',lw=.7);a.set(xlim=(0,.31),ylim=(0,max(mix.f_median_q90.max(),.3)*1.03),xlabel='Known adjacent-normal fraction',ylabel='Model-based fraction estimate');a.legend();panel(a,'a','Simulated mixed renal tissue')
for a,tab,cohort,color,k in [(ax[0,1],t,'TCGA',BLUE,'b'),(ax[1,0],c,'CPTAC',ORANGE,'c')]:
 a.scatter(tab.I_log,tab.pt,s=10,alpha=.5,color=color,linewidths=0);r=get(cohort,'Spearman PT vs I_log');a.text(.97,.96,f'ρ={r.estimate:+.3f}; n={len(tab)}',transform=a.transAxes,ha='right',va='top',fontsize=8);a.set(xlabel='Non-PT nephron index',ylabel='PT score');panel(a,k,cohort+' tumors')
g=read(D/'d02_verdict/pt_gene_evidence_table.csv',index_col='gene');a=ax[1,1]
for cohort,color,marker in [('TCGA',BLUE,'o'),('CPTAC',ORANGE,'s')]:
 a.scatter(g.ratio_benign_median,g[cohort+'_tumor_over_cortical'],s=24,color=color,marker=marker,label=cohort)
a.plot([1e-4,3],[1e-4,3],color=GRAY,ls='--',lw=.7);a.set(xscale='log',yscale='log',xlabel='Malignant / benign PT-A expression',ylabel='Bulk tumor / cortical-normal expression');a.legend(loc='lower right');panel(a,'d','Gene-wise cellular and bulk patterns')
save(fig,'figure2_admixture')
# Figure 3: separate ridge null from MIL; common graph for site recovery.
o=read(X/'oof_abmil.csv');h=read(X/'h1_recovery.csv').iloc[0];b=read(X/'h1_baselines.csv');comparison=load(X/'mil_ridge_comparison.json')
fig,ax=plt.subplots(2,2,figsize=(7.15,6.25),layout='constrained');fig.set_constrained_layout_pads(w_pad=.08,h_pad=.08,wspace=.12,hspace=.12)
a=ax[0,0];a.scatter(o.rna_pt_identity_no_fbp1,o.img_pt_identity_no_fbp1,s=10,alpha=.4,c=BLUE,linewidths=0);a.text(.04,.96,'ρ=0.479 (95% CI 0.410–0.539)\nn=510; predictions fixed in bootstrap',transform=a.transAxes,va='top',fontsize=7.6);a.set(xlabel='RNA PT score',ylabel='Out-of-fold MIL prediction');panel(a,'a','MIL recovery across held-out sites')
a=ax[0,1]
for name,color,label in [('null_all.npz',BLUE,'Across all patients'),('null_within_site.npz',ORANGE,'Within source site')]:
 p=D/'d09_d11_ridge'/name;used.add(p);v=np.load(p)['ensemble'];a.hist(v,bins=np.linspace(-.35,.52,65),color=color,alpha=.65,label=label)
a.axvline(.45707505490556427,color=INK,lw=1.2);a.text(.96,.94,'Observed ridge: 0.457\nP=0.0001 per scheme',transform=a.transAxes,ha='right',va='top',fontsize=7.8);a.legend(loc='upper left',bbox_to_anchor=(0,1.0));a.set(xlabel='Ridge Spearman correlation',ylabel='Permutation count');a.set_ylim(0,a.get_ylim()[1]*1.35);panel(a,'b','Ridge permutation calibration')
a=ax[1,0];lr=read(D/'d09_d11_ridge/leave_one_site_out.csv').set_index('site');lm=read(D/'d09_d11_mil_refits/leave_one_site_out_mil.csv').set_index('site');y=np.arange(len(lr))
a.errorbar(lr.spearman,y+.12,xerr=[lr.spearman-lr.ci_lo,lr.ci_hi-lr.spearman],fmt='o',color=BLUE,ms=4,lw=1,label='Ridge: conditional 95% CI');a.plot(lm.loc[lr.index].rho_mean_prediction,y-.12,'s',color=ORANGE,ms=4,label='MIL: 3-seed mean prediction');a.set_yticks(y,[f'{s} (n={int(lr.loc[s,"n"])})' for s in lr.index]);a.set(xlim=(0,1),xlabel='Within-site Spearman correlation');a.legend(loc='upper left',fontsize=7);a.set_ylim(-.6,8.3);panel(a,'c','Leave-one-site-out recovery')
a=ax[1,1];a.bar([0,1],[h.spearman,.45703190391531917],color=[ORANGE,BLUE],width=.5);a.set(xticks=[0,1],xticklabels=['Attention MIL','Mean-pooled ridge'],ylim=(0,.65),ylabel='Spearman correlation');a.text(.5,.61,'Paired MIL − ridge: +0.022\n95% CI −0.013 to +0.065',ha='center',va='top',fontsize=8)
for i,v in enumerate([h.spearman,.45703190391531917]):a.text(i,v+.015,f'{v:.3f}',ha='center',fontsize=9)
panel(a,'d','Comparison of saved predictions');save(fig,'figure3_recovery')
# Figure 4: no mixed uncertainty types; all conditional Cox / OOB contrasts.
n=read(D/'d04_h2_nested/nested_cox_models.csv').set_index('model');dc=read(D/'d04_h2_nested/delta_c_contrasts.csv')
fig,(a,b)=plt.subplots(2,1,figsize=(7.15,5.65),layout='constrained',gridspec_kw={'height_ratios':[1,1.2]});fig.set_constrained_layout_pads(h_pad=.10,hspace=.15)
rows=[]
for label,mod,term,color in [('RNA PT, separate model','M1 +RNA PT','rna_pt',BLUE),('Image PT, separate model','M2 +image PT','img_pt',ORANGE),('RNA PT, joint model','M3 +RNA PT +image PT','rna_pt',BLUE),('Image PT, joint model','M3 +RNA PT +image PT','img_pt',ORANGE)]:
 z=n.loc[mod];rows.append((label,z['HR_'+term],z['lo_'+term],z['hi_'+term],color))
forest(a,rows);a.set(xlim=(.45,1.2),xlabel='Adjusted HR per SD (95% CI)');panel(a,'a','Conditional Cox associations')
rows=[]
for label,ix,color in [('RNA PT added to clinical + purity',1,BLUE),('Image PT added to clinical + purity',0,ORANGE),('Image PT added after RNA PT',2,ORANGE),('Image PT added after RNA PT + image grade/purity',8,ORANGE)]:
 z=dc.iloc[ix];rows.append((label,z.delta_c_oob_mean,z.ci_lo,z.ci_hi,color))
forest(b,rows,False);b.set(xlim=(-.03,.06),xlabel='Out-of-bag ΔC (95% percentile interval)');panel(b,'b','Incremental prognostic discrimination');save(fig,'figure4_prognosis')
manifest=[{'path':str(p.relative_to(R)),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in sorted(used)]
(R/'research_review/publication/figure_input_manifest.json').write_text(json.dumps(manifest,indent=2))
# Required key values are asserted directly against owning output files.
assert round(tr.estimate,3)==.637 and round(tr.ci_lo,3)==.551 and round(tr.ci_hi,3)==.736
assert round(cr.estimate,3)==.732 and round(cr.ci_lo,3)==.496 and round(cr.ci_hi,3)==1.080
assert round(h.spearman,3)==.479
assert round(dc.iloc[2].delta_c_oob_mean,4)==.0041
s=load(D/'d09_d11_ridge/ridge_summary.json');assert round(s['site_bootstrap_refit']['q025'],3)==.251 and round(s['site_bootstrap_refit']['q975'],3)==.535
for tab,expected in [(t,(25,59,40,28)),(c,(7,8,8,5))]:
 vals=tuple(int((tab[k]>.5).sum()) for k in ['attr_share_median','attr_share_cortex_rich','attr_share_cortical_f_cons'])+(int((tab.f_cons>=.05).sum()),);assert vals==expected,(vals,expected)
print('Four figures generated from existing results. Required key estimates and admixture denominators verified.')
