#!/usr/bin/env python3
"""Reproduce aggregate checks on Chen et al. 2024 (no subject-level output).
Requires Python 3, NumPy; pandas/openpyxl are unnecessary. Optionally pass an XLSX path.
Source and authors: https://doi.org/10.1038/s41392-024-01932-y
"""
import sys
from urllib.request import urlopen
from xml.etree import ElementTree as ET
import io,zipfile,re,hashlib,collections,math
URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC11345439.1/41392_2024_1932_MOESM3_ESM.xlsx'
if len(sys.argv)>1:
 with open(sys.argv[1],'rb') as f: blob=f.read()
else:
 try:blob=urlopen(URL,timeout=45).read()
 except OSError:
  blob=urlopen('https://raw.githubusercontent.com/czifan/MuMo/3a4d33fbba57c1421af442fd116936e294caca05/4-Data.xlsx',timeout=45).read()
assert hashlib.sha256(blob).hexdigest()=='3c4cc940b3c228c074b3efcaa12746be0a998b9947d866fdf94c0549bc7ff103'
book=zipfile.ZipFile(io.BytesIO(blob))
strings=[''.join(x.itertext()) for x in ET.fromstring(book.read('xl/sharedStrings.xml')).findall('{*}si')]
def sheet(n):
 root=ET.fromstring(book.read(f'xl/worksheets/sheet{n}.xml'))
 rows={}
 for row in root.findall('.//{*}sheetData/{*}row'):
  out={}
  for c in row.findall('{*}c'):
   coordinate=c.get('r');col=re.match('[A-Z]+',coordinate).group(0);v=c.findtext('{*}v');typ=c.get('t','n')
   if v is None: continue
   out[col]= strings[int(v)] if typ=='s' else float(v) if typ=='n' else str(v)
  if out:rows[int(row.get('r'))]=out
 return rows

import datetime,random,platform
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
def date(value):
 for fmt in ('%Y-%m-%d','%Y/%m/%d','%Y.%m.%d','%Y-%m-%d %H:%M:%S'):
  try:return datetime.datetime.strptime(value,fmt).date()
  except (TypeError,ValueError):pass
 raise ValueError('Unrecognized date: check workbook version')
for i in [1,2]:
 rows=sheet(i)
 assert (rows[1]['B'],rows[1]['D'],rows[1]['L'],rows[1]['Q'],rows[1]['AC'])==('PFS','OS','Start date of anti-HER2 therapy','Dead time','LAUREN classification')
 records=[rows[k] for k in sorted(rows) if k>1]
 assert len(records)==(271,119)[i-1]
 os_days=collections.Counter()
 later,match,deceased_before_progression=0,0,0
 for r in records:
  start,progress,end=map(date,(r['L'],r['N'],r['Q']))
  delta=r['D']-(end-start).days
  os_days[delta]+=1
  if str(r['M']) in {'2.0','3.0','3+'}:
   later+=1;match+=delta==0
  if r['P']=='yes' and r['O']==r['C']==r['E']==1 and progress>end:
   deceased_before_progression+=1
   assert (progress-end).days==r['B']-r['D']==11
 print('Workbook sheet',i,'rows',len(records),'OS exact matches:',os_days[0],'OS differing:',len(records)-os_days[0])
 print('Later-line count/matched:',later,match,'progression recorded after death:',deceased_before_progression)
 print('Lauren value counts (incl missing):',dict(collections.Counter(r.get('AC') for r in records)))

SEEDS=(0,1,42,123,1234,2020,2024,2025)
def streams():
 for s in SEEDS:
  for lib in ('python','npMT','npPCG'):
   for dist in ('uniform','normal'):
    if lib=='python':
     rng=random.Random(s)
     vec=[(rng.random() if dist=='uniform' else rng.gauss(0,1)) for _ in range(32)]
    elif lib=='npMT':
     rng=np.random.RandomState(s)
     vec=rng.random_sample(32) if dist=='uniform' else rng.standard_normal(32)
    else:
     rng=np.random.default_rng(s)
     vec=rng.random(32) if dist=='uniform' else rng.standard_normal(32)
    for offset,x in enumerate(sliding_window_view(np.asarray(vec),12)):
     yield (s,lib,dist,offset),x
labels,xs=zip(*streams());X=np.array(xs);XM=X-X.mean(axis=1,keepdims=True);SS=(XM*XM).sum(axis=1)
def scan(ys):
 y=np.asarray(ys,dtype='float64'); windows=sliding_window_view(y,12)
 used=hits=0;best=1;label=None
 for v in windows:
  if not np.isfinite(v).all() or len(np.unique(v))<6:continue
  used+=1
  c=v-v.mean();coef=(XM@c)/SS;rel=np.max(abs(coef[:,None]*XM-c),axis=1)/np.ptp(v);j=rel.argmin()
  hits+=int((rel<=1e-9).sum())
  if rel[j]<best:best=rel[j];label=labels[j]
 return dict(windows=used,comparisons=used*len(X),matches=hits,min_resid=float(best),best=label)
c=2.37*np.random.RandomState(42).standard_normal(32)[3:15]-7.1
assert scan(c)['matches']==1 and scan(c)['best']==(42,'npMT','normal',3)
print('Environment',platform.python_version(),np.__version__,'Positive',scan(c))
cc=c.copy();cc[4]+=.02;assert scan(cc)['matches']==0;print('Single-value-perturbation',scan(cc))
for i in [1,2]:
 rows=sheet(i); data=[rows.get(k,{}) for k in range(2,max(rows)+1)]
 print('sheet',i,'rows',len(data))
 for j in ['B','D','AD','AF']:
  print(rows[1][j],scan([r.get(j,np.nan) for r in data]))


from datetime import datetime
from collections import Counter
from itertools import groupby
def date(v):
 for f in ['%Y-%m-%d','%Y/%m/%d','%Y.%m.%d','%Y-%m-%d %H:%M:%S']:
  try:return datetime.strptime(v,f).date()
  except ValueError:pass
 raise ValueError
def km(t,e):
 at=len(t);s=1.;med=float('nan');s365=1.
 for time,grp in groupby(sorted(zip(t,e)),key=lambda p:p[0]):
  g=list(grp);d=sum(ev for _,ev in g);s*=1-d/at;at-=len(g)
  if s<=.5 and med!=med:med=time
  if time<=365:s365=s
 return med,s365
for i in (1,2):
 rows=list(sheet(i).values())[1:]
 t=[r['D'] for r in rows]; e=[int(r['E']) for r in rows]
 t_alt=[(date(r['Q'])-date(r['L'])).days for r in rows]
 print(i,'OS workbook and treatment-date reconstruction',km(t,e),km(t_alt,e))
 p=[r['B'] for r in rows]; ev=[int(r['C']) for r in rows]
 pa=[min(r['B'],r['D']) if r['P']=='yes' and r['C']==r['E']==r['O']==1 and date(r['N'])>date(r['Q']) else r['B'] for r in rows]
 print(i,'PFS workbook and conditional cap',km(p,ev),km(pa,ev))


# Check the stratified supplementary tables only if explicitly enabled (83 MB).
import os
if os.environ.get('CHECK_SUPPLEMENT')=='1':
 url='https://pmc-oa-opendata.s3.amazonaws.com/PMC11345439.1/41392_2024_1932_MOESM1_ESM.docx'
 b=urlopen(url,timeout=120).read()
 assert hashlib.sha256(b).hexdigest()=='56acb28b9a086ca17ea1bf987be267f8096825fc716c0c01a1f85b227b532c12'
 doc=ET.fromstring(zipfile.ZipFile(io.BytesIO(b)).read('word/document.xml'))
 for i,t in enumerate(doc.findall('.//{*}tbl')[:2],1):
  for rr in t.findall('{*}tr'):
   vals=[''.join(n.text or '' for n in c.iterfind('.//{*}t')).strip() for c in rr.findall('{*}tc')]
   if vals and vals[0].lower() in {'intestinal','diffused','mixed'}:print('S'+str(i),*vals)

