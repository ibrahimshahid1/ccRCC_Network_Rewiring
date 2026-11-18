from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
r=Path('results/hne_pt_morphology/runs/raw_slides_2026-11-05');d=pd.read_csv(r/'artifact_sensitivity_pilot_completed/paired_comparison.csv');c=pd.read_csv(r/'artifact_sensitivity_pilot_completed/matched_cohort.csv')
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
f,axes=plt.subplots(1,3,figsize=(12,4.3),gridspec_kw={'width_ratios':[1,1.2,1.1]})
axes[0].barh(['Full embedding cohort','Raw files size matched','Paired artifact sensitivity'],[510,197,len(c)],color=['#aaa','#689eaa','#176B87']);axes[0].invert_yaxis();axes[0].set(xlabel='Patients',title='A  Scope of each analysis',xlim=(0,570))
for j,v in enumerate([510,197,len(c)]):axes[0].text(v+8,j,str(v),va='center')
a=d.query("metric=='spearman'").set_index('condition')
for j,(key,label) in enumerate([('original','Original pooled means'),('clean','Artifact-filtered means')]):
 q=a.loc[key];axes[1].errorbar(q.estimate,j,xerr=[[q.estimate-q.ci_lo],[q.ci_hi-q.estimate]],fmt='o',color='#176B87',capsize=4);axes[1].text(q.estimate,j+.12,f'{q.estimate:.3f}',ha='center',fontsize=10)
axes[1].set(yticks=[0,1],yticklabels=['Original','Filtered'],ylim=(-.5,1.5),xlabel='OOF Spearman (95% site CI)',title=f'B  Same {len(c)} cases; both refitted',xlim=(-.02,.6))
q=a.loc['clean_minus_original'];axes[2].axvline(0,color='#777',ls='--',lw=1);axes[2].errorbar(q.estimate,0,xerr=[[q.estimate-q.ci_lo],[q.ci_hi-q.estimate]],fmt='o',color='#176B87',capsize=4);axes[2].set(xlim=(-.05,.1),ylim=(-.7,.7),yticks=[],xlabel='Filtered − original Spearman',title='C  Paired change is uncertain');axes[2].text(.5,.8,f'Δρ={q.estimate:.3f}\n95% CI {q.ci_lo:.3f} to {q.ci_hi:.3f}',transform=axes[2].transAxes,ha='center')
f.suptitle('Mounted-slide audit and retrospective artifact sensitivity',fontsize=14)
f.text(.02,.03,f'The paired experiment retained {int(c.clean_tiles.sum()):,}/{int(c.original_tiles.sum()):,} tile vectors across {c.tss.nunique()} sites. Intervals condition on saved OOF predictions.\nArtifact masks are not tumor-purity measurements; native metadata/reader checks remain incomplete for the full retained cohort.',fontsize=9)
f.tight_layout(rect=(0,.11,1,.91));f.savefig(r/'mounted_analysis_pilot_completed.png',dpi=180);f.savefig(r/'mounted_analysis_pilot_completed.svg');plt.close(f)
