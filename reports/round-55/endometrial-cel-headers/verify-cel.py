#!/usr/bin/env python3
"""Audit published physical platform metadata and aggregate naming date bands."""
import argparse,csv,gzip,hashlib,json,re,urllib.request
from collections import Counter,defaultdict
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=Path('geo'));p.add_argument('--download',action='store_true');args=p.parse_args()
sample=defaultdict(list)
def source(name,url):
 path=args.cache/name
 if not path.is_file():
  if not args.download:p.error(f'missing {path}')
  args.cache.mkdir(parents=True,exist_ok=True);urllib.request.urlretrieve(url,path)
 return path
def meta(g):
 name=f'{g}_series_matrix.txt.gz'
 path=source(name,f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/{name}')
 data={}
 with gzip.open(path,'rt') as f:
  for line in f:
   if line.startswith('!series_matrix_table_begin'):break
   if line.startswith(('!Sample_geo_accession','!Sample_source_name_ch1','!Sample_supplementary_file\t','!Sample_hyb_protocol')):
    k,*v=next(csv.reader([line],delimiter='\t'));data[k.removeprefix('!Sample_')]=v
 return path,data
def check(url,design):
 name=url.rsplit('/',1)[-1]
 path=source(name,re.sub('^ftp:','https:',url))
 with gzip.open(path) as f:b=f.read(12288)
 with path.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
 return b,h,any(design.encode(enc) in b for enc in ('ascii','utf-16le','utf-16be'))
path,m=meta('GSE63678')
cases=defaultdict(Counter)
for group,url,h in zip(m['source_name_ch1'],m['supplementary_file'],m['hyb_protocol']):
 if not group.startswith(('normal endometrial','endometrial cancer')):continue
 _,_,v=check(url,'HG-U133A_2')
 c=cases[group];c['selected_n']+=1;c['raw_human_platform_n']+=int(v);c['GEO_Drosophila_text_n']+=int('GeneChip Drosophila Genome Array' in h)
_,m=meta('GSE106191')
date_counts=defaultdict(Counter)
checked=set()
for group,url in zip(m['source_name_ch1'],m['supplementary_file']):
 z=re.search(r'(\d{2})(\d{2})(\d{2})(?:_HG-U133_Plus_2_)?\.CEL\.gz$',url,re.I)
 if not z:continue
 yy,mm,dd=z.groups();date_counts[group][yy]+=1
 # Physical header controls match the two date formats and five archive group/year cells.
 k=(group,yy)
 if k in checked:continue
 if not (url.startswith('ftp:') or url.startswith('http')):continue
 if not (args.cache/url.rsplit('/',1)[-1]).is_file() and not args.download:continue
 b,_,design=check(url,'HG-U133_Plus_2')
 val=[f'20{yy}-{mm}-{dd}',f'{mm}/{dd}/{yy}']
 match=any(z.encode(enc) in b for z in val for enc in ('ascii','utf-16be','utf-16le'))
 if design and match:checked.add(k)
groups={k:{'archive_filename_year_counts':dict(v),'physically_checked_year_cells_count':sum(1 for q,_ in checked if q==k)} for k,v in date_counts.items()}
print(json.dumps({'GSE63678':cases,'GSE106191':groups},ensure_ascii=False,sort_keys=True,indent=2))
