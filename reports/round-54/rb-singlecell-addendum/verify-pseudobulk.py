#!/usr/bin/env python3
"""Aggregate the public 10x matrices by original collection; emit no cell or donor IDs."""
import argparse,gzip,hashlib,json,re,tarfile,urllib.request
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy.io import mmread
from threadpoolctl import threadpool_limits

URL='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE166nnn/GSE166173/suppl/GSE166173_RAW.tar'
GENES='SALL1 DPP4 CDC20 HES6 FMN2 CLIC1 HSPA2 IRS1 ESRRB CCDC146 ZNF385B ANXA4'.split()
EXPECTED={k:1 for k in GENES[:7]};EXPECTED.update({k:-1 for k in GENES[7:]})

def summary(f,primary):
 with tarfile.open(fileobj=f,mode='r:gz') as inner:
  names=inner.getnames()
  n=lambda suffix:next((x for x in names if x.endswith('/'+suffix+'.gz')),None)
  fmat=n('matrix.mtx'); fgene=n('features.tsv')
  if not fmat or not fgene:return None
  with gzip.open(inner.extractfile(fmat),'rt') as m:
   head=m.readline()
   assert head.startswith('%%MatrixMarket')
   size=next(l for l in m if not l.startswith('%'))
   row_count,col_count,_=map(int,size.split())
  if not primary:return {'cells':col_count,'rows':row_count}
  with gzip.open(inner.extractfile(fgene),'rt') as refs:
   genes=defaultdict(list)
   for i,line in enumerate(refs):
    d=line.rstrip().split('\t')
    if len(d)>1 and d[1] in GENES:genes[d[1]].append(i)
  with threadpool_limits(limits=1), gzip.open(inner.extractfile(fmat),'rb') as data:
   x=mmread(data)
  assert list(x.shape)==[row_count,col_count]
  n=int(np.sum(x.data,dtype=np.int64))
  rows=np.bincount(x.row,weights=x.data,minlength=row_count)
  gene_umi={g:int(np.sum(rows[ids])) for g,ids in genes.items()}
 return {'cells':col_count,'rows':row_count,'total_umi':n,'gene_umi':gene_umi}

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=Path('geo'));p.add_argument('--download',action='store_true');a=p.parse_args()
 f=a.cache/'GSE166173.raw.tar'
 if not f.is_file():
  if not a.download:p.error('missing GEO archive')
  a.cache.mkdir(parents=True,exist_ok=True);urllib.request.urlretrieve(URL,f)
 counts=defaultdict(list); pairs=defaultdict(dict)
 with tarfile.open(f,'r:') as tar:
  for member in tar:
   if not member.isfile():continue
   nm=member.name
   if 'PCW_Retina' in nm:group='fetal_retina'
   elif 'Normal_Tissue' in nm:group='affected_eye_matched_normal'
   elif re.search(r'\d+(?:years|months)_Retinoblastoma',nm):group='affected_eye_tumor'
   else:continue
   val=summary(tar.extractfile(member),group!='fetal_retina')
   counts[group].append(val)
   if group!='fetal_retina':
    key=re.search(r'\d+(?:years|months)',nm)[0]
    pairs[key][group]=val
 groups={}
 for group, records in counts.items():
  cells=sum(p['cells'] for p in records)
  out={'libraries':len(records),'original_matrix_barcodes':cells,'per_library_barcodes_range':[min(x['cells'] for x in records),max(x['cells'] for x in records)]}
  if group!='fetal_retina':
   n=sum(r['total_umi'] for r in records)
   out['UMI_per_10000_aggregated_for_group']={g:1e4*sum(x['gene_umi'].get(g,0) for x in records)/n for g in GENES}
  groups[group]=out
 comparison={}
 def expr(z,g):return 1e4*z['gene_umi'].get(g,0)/z['total_umi']
 for g in GENES:
  u=np.asarray([expr(v['affected_eye_tumor'],g)-expr(v['affected_eye_matched_normal'],g) for v in pairs.values()])
  comparison[g]={'pairs_in_published_bulk_direction':int(np.sum(EXPECTED[g]*u>0)),'pairs_against_published_bulk_direction':int(np.sum(EXPECTED[g]*u<0)),'equal_pairs':int(np.sum(u==0)),'average_pseudobulk_difference':float(u.mean()),'exact_paired_two_sided_p':1. if len(u)!=2 or np.prod(u)<=0 else .5}
 with f.open('rb') as inp:sha=hashlib.file_digest(inp,'sha256').hexdigest()
 print(json.dumps({'source_url':URL,'source_sha256':sha,'groups':groups,'paired_tumor_retina_count':len(pairs),'pairs_marker_deltas':comparison},indent=2,sort_keys=True))
