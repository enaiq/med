#!/usr/bin/env python3
"""Check publicly archived record fields while keeping laboratory details out of outputs."""
import argparse,hashlib,json,re,urllib.request
from collections import defaultdict
from pathlib import Path

KEYS=('GSM340542','GSM3405421')
URL={k:f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={k}&targ=self&form=text&view=full' for k in KEYS}
KEEP=('title','source_name_ch1','characteristics_ch1','data_processing')
def parse(b):
 out=defaultdict(list)
 for line in b.decode('utf-8',errors='replace').splitlines():
  if (m:=re.match(r'^(\^SAMPLE|!Sample_\w+) = (.*)$',line)):
   out[m[1].removeprefix('!Sample_')].append(m[2])
 return out
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=Path('geo'));p.add_argument('--download',action='store_true');a=p.parse_args()
 out={}; meta={}
 for k in KEYS:
  file=a.cache/(k+'.soft')
  if not file.is_file():
   if not a.download:p.error(f'missing {file}')
   a.cache.mkdir(parents=True,exist_ok=True);urllib.request.urlretrieve(URL[k],file)
  raw=file.read_bytes(); m=meta[k]=parse(raw)
  assert m['^SAMPLE']==[k]
  out[k]={'source_url':URL[k],'bytes':len(raw),'sha256':hashlib.sha256(raw).hexdigest(),'organism':m['organism_ch1'],'platform':m['platform_id'],'sample_type':m['type'],'GEO_submission_date':m['submission_date'],'GEO_last_update_date':m['last_update_date'],'assay_table_rows':m['data_row_count'],'belongs_to_series':m['series_id']}
 l,r=(meta[k] for k in KEYS)
 checks={k:{'field_values_human_record':len(l[k]),'field_values_mouse_record':len(r[k]),'identical_in_order':l[k]==r[k] and bool(l[k])} for k in KEEP}
 assert all(v['identical_in_order'] for v in checks.values())
 print(json.dumps({'records':out,'all_values_same_for':checks,'public_human_sample_is_mouse_sample_accession_minus_last_char':KEYS[1][:-1]==KEYS[0]},indent=2,sort_keys=True))
