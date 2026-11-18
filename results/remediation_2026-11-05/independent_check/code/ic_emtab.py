import json,re,numpy as np,pandas as pd
from lifelines import CoxPHFitter
D='data/external/'
m=pd.read_csv(D+'emtab1980_2026-11-05/ccRCC_exp_log_quantile_normalized.txt',sep='\t')
a=pd.read_csv(D+'a_mexp_2183_comments_2026-11-05/A-MEXP-2183_comments.txt',sep='\t',dtype=str)
samp=[c for c in m.columns if c.startswith('ccRCC-')]
print(len(m),len(samp),m['REF'].nunique())
pr=m.groupby('REF')[samp].mean()   # replicate features averaged
ann=a[['Comment[AEReporterName]','Comment[GeneName]']].drop_duplicates()
ann.columns=['REF','gene']
ann=ann.dropna()
g=ann.merge(pr.mean(axis=1).rename('mu'),left_on='REF',right_index=True)
g=g.sort_values(['gene','mu','REF'],ascending=[True,False,True]).drop_duplicates('gene')
expr=pr.loc[g.REF].set_index(g.gene.values)
PT=['LRP2','CDHR5','SLC22A5','GATM','GLYAT','MIOX','CUBN','SLC34A1','ALDOB','PCK1']
print('measured',[x for x in PT if x in expr.index])
z=expr.loc[PT].apply(lambda r:(r-r.mean())/r.std(ddof=0),axis=1)
score=z.mean(axis=0)
# clinical
d=D+'ccrcc_utokyo_2013_cbioportal_2026-11-05/'
p=pd.DataFrame(json.load(open(d+'clinical_patient.json'))).pivot_table(index='patientId',columns='clinicalAttributeId',values='value',aggfunc='first')
s=pd.DataFrame(json.load(open(d+'clinical_sample.json'))).pivot_table(index='sampleId',columns='clinicalAttributeId',values='value',aggfunc='first')
cl=p.join(s,how='inner')
cl.index=[i.replace('_','-') for i in cl.index]
df=pd.DataFrame({'pt':score}).join(cl,how='inner')
print(len(df))
def stage(t):
    t=str(t); mm=re.search(r'T(\d)',t); n=re.search(r'N(\d|x|X)',t); me=re.search(r'M(\d|x|X)',t)
    return int(not(mm.group(1) in '12' and n.group(1)=='0' and me.group(1)=='0'))
df['stage_high']=df.STAGE_AT_DIAGNOSIS.map(stage)
df['grade_high']=df.GRADE.map({'1':0,'2':0,'3':1,'4':1})
df['sex_male']=(df.SEX=='Male').astype(int)
df['age']=pd.to_numeric(df.AGE)
df['T']=pd.to_numeric(df.FOLLOW_UP_TIME_MONTHS); df['E']=(df.VITAL_STATUS=='DECEASED').astype(int)
print(df.GRADE.value_counts(dropna=False).to_dict(), df.STAGE_AT_DIAGNOSIS.value_counts().head(12).to_dict())
d2=df.dropna(subset=['grade_high','age','T']); d2=d2[d2['T']>0]
print('n',len(d2),'events',d2.E.sum())
d2=d2.copy(); d2['pt']=(d2.pt-d2.pt.mean())/d2.pt.std(ddof=0); d2['age']=(d2.age-d2.age.mean())/d2.age.std(ddof=0)
c=CoxPHFitter().fit(d2[['pt','age','sex_male','grade_high','stage_high','T','E']],'T','E')
print(c.summary.loc['pt',['exp(coef)','exp(coef) lower 95%','exp(coef) upper 95%','p']])
# Spearman with nephron? skip. Distal comparator & randoms
for nm,drop in [('stage defined by T only',None)]: pass
d2.to_csv('results/remediation_2026-11-05/independent_check/emtab_my_table.csv')
