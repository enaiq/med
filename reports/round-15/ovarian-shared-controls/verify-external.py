#!/usr/bin/env python3
"""Recheck GSE9891 clinical sensitivity by reading only a public ZIP member.
Requires Python 3, NumPy/SciPy, and verify.py in this directory.
Outputs aggregates only. No entire large ZIP or clinical file is saved.
"""
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from verify import matrix, label, TARGET, logrank, km_auc
import urllib.request,zipfile,io,json,re,zlib,hashlib
u='https://bioinformatics.mdanderson.org/Supplements/ResidualDisease/rDataObjects.zip'
class Remote(io.RawIOBase):
 def __init__(self,u):
  self.u=u;self.o=0;self.size=720756843
 def seekable(self):return True
 def seek(self,p,w=0):
  self.o=p if w==0 else self.o+p if w==1 else self.size+p
  return self.o
 def tell(self):return self.o
 def read(self,n=-1):
  if n==-1:n=self.size-self.o
  if n<=0:return b''
  end=min(self.size,self.o+n)-1
  if end<self.o:return b''
  q=urllib.request.Request(self.u,headers={'Range':f'bytes={self.o}-{end}','User-Agent':'Mozilla/5.0'})
  with urllib.request.urlopen(q,timeout=35) as r:
   if r.status!=206:raise RuntimeError('Unexpected range response')
   b=r.read(n)
  self.o+=len(b);return b

import gzip,struct,base64
Z=zipfile.ZipFile(Remote(u))
b=Z.read("RDataObjects/tothillClinical.RData"); t=gzip.decompress(b)
assert hashlib.sha256(b).hexdigest()=='beab441f59dbd1cb752c93a670fcc8ae52460b04b9d582d87aa0f71773cb2d98'
assert t.startswith(b'RDX2\nX\n')
i=7; refs=[None]
def take(k):
 global i
 v=t[i:i+k];i+=k
 if len(v)!=k:raise EOFError((i,k))
 return v
def n():return struct.unpack('>i',take(4))[0]
version,writer,minver=n(),n(),n()
if version>=3:take(n())
def read(d=0):
 global i
 flags=n(); ty=flags&255; attr=bool(flags&512);tag=bool(flags&1024)
 if d>85:raise RecursionError((i,flags))
 if ty in (0,254):return None
 if ty==255:
  ix=flags>>8
  if ix==0:ix=n()
  return refs[ix]
 if ty in (2,6,17):
  A=read(d+1) if attr else None;T=read(d+1) if tag else None
  return dict(attr=A, tag=T,v=read(d+1), next=read(d+1))
 if ty==1:
  z=read(d+1);refs.append(z);return z
 if ty==9:
  m=n();return take(m).decode(errors='replace') if m>=0 else None
 if ty in [10,13,14,16,19,20,24]:
  m=n()
  if m<0 or m>10000000:raise RuntimeError((i,m,ty))
  if ty in (10,13):v=list(struct.unpack('>'+str(m)+'i',take(m*4)))
  elif ty==14:v=list(struct.unpack('>'+str(m)+'d',take(m*8)))
  elif ty==24:v=base64.b64encode(take(m)).decode()
  else:v=[read(d+1) for _ in range(m)]
  A=read(d+1) if attr else None
  return dict(v=v,attr=A,ty=ty)
 raise RuntimeError((i,ty,flags,repr(t[i-12:i+50])))
out=read()
assert out.get('tag')=='tothillClinical' and i==len(t)
def at(x):
 z={}
 while x and isinstance(x,dict):
  z[x.get('tag')]=x.get('v');x=x.get('next')
 return z
obj=out['v'];as0=at(obj['attr']);nms=as0['names']['v']

F={}
for k,V in zip(nms,obj['v']):
 vals=V['v'];A=at(V['attr'])
 if 'levels' in A:vals=[A['levels']['v'][i-1] if i>0 and i<=len(A['levels']['v']) else None for i in vals]
 F[k]=vals

C=F
with ThreadPoolExecutor(4) as P:
 f1=P.submit(matrix,'GSE26712');f2=P.submit(matrix,'GSE9891')
 X1,X2=f1.result(),f2.result()
B={'PDE8B':'213228_at','RNF128':'219263_at','SNAI2':'213139_at','WASF3':'204042_at','PCDH17':'205656_at'}
def x(d):
 ix={v:i for i,v in enumerate(d['probes'])};return np.stack([d['x'][ix[B[k]]] for k in TARGET]).T
M0=x(X1);k0=np.array([label('GSE26712',v)=='tumour' for v in X1['headers'].values()]);M0=M0[k0]
N=x(X2);ii={v:i for i,v in enumerate(X2['headers'])}
assert set(ii)==set(C['GEO.ID'])
index=[ii[i] for i in C['GEO.ID']];N=N[index]
T=np.array([i if i is not None else np.nan for i in C['MosToDeath']],dtype=float)/12
S=np.array(C['Status']);CType=np.array(C['ClinicalType']);St=np.array(C['Stage'])
modes={'native':lambda a,b:(a,b),'training_standardized':lambda a,b:((a-a.mean(0))/a.std(0),(b-a.mean(0))/a.std(0)),
       'separate_standardized':lambda a,b:((a-a.mean(0))/a.std(0),(b-b.mean(0))/b.std(0))}
o={}
for tag,c in (('all_positive',T>0),('malignant_positive',(T>0)&(CType=='MAL')),('stage_III_IV_positive',(T>0)&np.isin(St,['III','IV']))):
 o[tag]={}
 for n,f in modes.items():
  a,b=f(M0,N[c]);w=np.array(list(TARGET.values()));cut=float(np.median(a@w));s=b@w
  E=np.isin(S[c],['D','D*'])
  out={'n':len(s),'threshold':cut,'curve_status_D_or_Dstar':logrank(T[c],E,s>cut),
       'curve_status_D_only':logrank(T[c],S[c]=='D',s>cut),
       'ipcw_auc_D_or_Dstar':[km_auc(T[c],E,s,t) for t in (1,2,3)]}
  o[tag][n]=out
print(json.dumps(o,indent=2,allow_nan=False))
