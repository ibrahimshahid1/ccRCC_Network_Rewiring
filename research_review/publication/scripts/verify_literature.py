"""Fetch primary-index metadata for cited references; preserve exact responses for review."""
from pathlib import Path
from urllib.request import urlopen,Request
from urllib.parse import quote
from concurrent.futures import ThreadPoolExecutor
import re,json,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[3]
DEST=ROOT/'research_review/publication/literature_verification'
keys={'tcga2013ccrcc','clark2019','hakimi2016','wettersten2015','li2014fbp1','du2017cpt1a','young2018','buttner2015','khalil2026tms','zhang2021pnas','schmauch2020he2rna','pizurica2024sequoia','alsaafin2023','chen2021emt','marostica2021','hassanpour2022asco','carter2012absolute','aran2015','yoshihara2013','filiot2024phikonv2','weng2024grandqc','franzen2019panglaodb','heinze2001monotone','firth1993','ilse2018attention','kuijjer2019lioness','benjamini2001dependency','brannon2010','brooks2014clearcode34'}
text='\n'.join((ROOT/'research_review'/f).read_text() for f in ['08_verified_references.bib','08b_opus_f_references.bib','08c_manuscript_references.bib'])
blocks={m.group(1):m.group(0) for m in re.finditer(r'@\w+\{([^,]+),.*?(?=\n@|\Z)',text,re.S)}
def fetch(key):
 block=blocks[key]; doi=re.search(r'\bdoi\s*=\s*\{([^}]+)',block)
 if not doi:return dict(key=key,status='preprint; verify author source',bib_entry=block)
 doi=doi.group(1); q=f'DOI:"{doi}"'
 url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?query='+quote(q)+'&format=json&resultType=core'
 try:
  data=json.load(urlopen(Request(url,headers={'User-Agent':'Scientific manuscript metadata check'}),timeout=25)); (DEST/f'{key}.json').write_text(json.dumps(data,indent=2))
  recs=data.get('resultList',{}).get('result',[])
  if not recs:
   url='https://api.crossref.org/works/'+quote(doi,safe=''); data=json.load(urlopen(url,timeout=25)); (DEST/f'{key}.crossref.json').write_text(json.dumps(data,indent=2)); z=data['message']
   return dict(key=key,doi=doi,status='Crossref metadata; no primary abstract verified',title=z.get('title'),authors=z.get('author'),year=z.get('published'),journal=z.get('container-title'),volume=z.get('volume'),issue=z.get('issue'),pages=z.get('page'),url=url)
  z=recs[0]
  return {**{k:z.get(k) for k in ['title','authorString','pubYear','journalInfo','pageInfo','doi','id','pmcid','abstractText']},'key':key,'status':'Europe PMC indexed metadata and abstract' if z.get('abstractText') else 'metadata only','url':url}
 except Exception as e:return dict(key=key,doi=doi,status='verification unresolved',error=str(e))
with ThreadPoolExecutor(max_workers=5) as pool: rows=list(pool.map(fetch,sorted(keys)))
(DEST/'verification.json').write_text(json.dumps(rows,indent=2))
for r in rows: print(r['key'],r['status'],r.get('title',''))
