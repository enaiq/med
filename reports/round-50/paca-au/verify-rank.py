#!/usr/bin/env python3
"""Remove just the PACA-AU-Seq score column from the published SEMet S12."""
from pathlib import Path
import hashlib,zipfile,io,sys,json
from openpyxl import load_workbook
p=Path(sys.argv[1])
with zipfile.ZipFile(p) as z:
    raw=z.read('s1/Supplementary Table S12.xlsx')
w=load_workbook(io.BytesIO(raw),read_only=True,data_only=True).active
_,hh,*rows=w.values
co=hh[1:-1]
assert len(rows)==188 and len(co)==10 and co.count('PACA-AU-Seq')==1
def calc(i):
    retain=[x for x in co if x not in i]
    ranked=sorted([(r[0],sum(x for h,x in zip(co,r[1:-1]) if h in retain)/len(retain)) for r in rows],key=lambda z:(-z[1],z[0]))
    return retain,ranked
hi,o=calc(set()); hn,n=calc({'PACA-AU-Seq'})
p0=o[0][0]; topold=o[:5]; topnew=n[:5]
assert max(abs(r[-1]-dict(o)[r[0]]) for r in rows)<1e-12
with p.open('rb') as f: s=hashlib.file_digest(f,'sha256').hexdigest()
x={'published_S12_188rows':[len(rows),len(co)],'published_all_columns':hi,'published_top5':topold,
   'exclude_AU_seq_held_out_full_column':{'retained':hn,'top5':topnew,
   'published_winner_reweighted':{'name':p0,'mean':dict(n)[p0],'rank':next(i for i,(k,v) in enumerate(n,1) if k==p0)}},
   'original_winner_score_in_AU_seq':next(r[1+co.index('PACA-AU-Seq')] for r in rows if r[0]==p0),
   'new_winner_score_in_AU_seq':next(r[1+co.index('PACA-AU-Seq')] for r in rows if r[0]==n[0][0]),
   'source_zip_sha256':s, 'table_S12_sha256':hashlib.sha256(raw).hexdigest()}
print(json.dumps(x,indent=2,sort_keys=True))
