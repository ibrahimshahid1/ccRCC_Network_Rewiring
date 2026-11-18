from pathlib import Path
from urllib.request import urlopen
from urllib.parse import quote
import json,re
R=Path(__file__).resolve().parents[3]; dest=R/'research_review/publication'
blocks={}
for f in ['08_verified_references.bib','08b_opus_f_references.bib','08c_manuscript_references.bib']:
 text=(R/'research_review'/f).read_text()
 for m in re.finditer(r'(?ms)^@\w+\{([^,]+),.*?^\}',text):
  blocks[m.group(1)]=re.sub(r'(?m)^\s*note\s*=.*\n','',m.group(0))
# Correct the inaccurate inherited GrandQC author list using the indexed article record.
x=json.loads((dest/'literature_verification/weng2024grandqc.json').read_text())['resultList']['result'][0]
a=x['authorList']['author']; authors=' and '.join(z.get('lastName','')+', '+z.get('firstName','') for z in a)
blocks['weng2024grandqc']=re.sub(r'(?m)^\s*author\s*=.*$', '  author = {'+authors+'},',blocks['weng2024grandqc'])
blocks['ilse2018attention']='''@inproceedings{ilse2018attention,
 author={Ilse, Maximilian and Tomczak, Jakub and Welling, Max},
 title={Attention-based Deep Multiple Instance Learning},
 booktitle={Proceedings of the 35th International Conference on Machine Learning},
 series={Proceedings of Machine Learning Research}, volume={80}, pages={2127--2136}, year={2018},
 url={https://proceedings.mlr.press/v80/ilse18a.html}
}'''
url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?query='+quote('DOI:"10.1038/s43018-024-00793-2"')+'&format=json&resultType=core'
p=dest/'literature_verification/hoang2024deeppt.json'
if not p.exists():p.write_bytes(urlopen(url,timeout=25).read())
x=json.loads(p.read_text())['resultList']['result'][0]
a=x['authorList']['author']; authors=' and '.join(z.get('lastName','')+', '+z.get('firstName','') for z in a if z.get('lastName'))
j=x['journalInfo']
blocks['hoang2024deeppt']=f'''@article{{hoang2024deeppt,
 author={{{authors}}},
 title={{{x['title'].rstrip('.')}}},
 journal={{{j['journal']['medlineAbbreviation']}}}, year={{{x['pubYear']}}}, volume={{{j.get('volume','')}}}, number={{{j.get('issue','')}}}, pages={{{x.get('pageInfo','').replace('-', '--')}}},
 doi={{{x['doi']}}}
}}'''
(dest/'references.bib').write_text('\n\n'.join(blocks.values())+'\n')
print('Bibliography prepared:',len(blocks),'entries; added DeepPT and published MIL proceedings; corrected GrandQC authors.')
