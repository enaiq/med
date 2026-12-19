#!/usr/bin/env python3
"""Verify candidate LiTS CT slices against the liver input in official Ren et al. fig. 3."""
import gzip,io,struct,hashlib,json,sys
from urllib.request import urlopen,Request
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.ndimage import gaussian_filter,shift,zoom
from PIL import Image
IM='https://huggingface.co/datasets/huggingface/CADS-dataset/resolve/eee3c0a993636264fd04104f7e2a090c507c0c43/0004_lits/images/'
FIG='https://html.rhhz.net/ZZDXXBLXB/html/PIC/zzdxxblxb-58-1-65-3.jpg'
CON=[(86,467),(84,491),(24,211),(11,345),(115,479),(100,480)]
def fetch(u):
 for _ in range(3):
  try:
   with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0 research audit'}),timeout=25) as r:return r.read()
  except OSError as e:last=e
 raise last
def load(b):
 d=gzip.decompress(b);e='<' if struct.unpack_from('<i',d,0)[0]==348 else '>'
 ds=struct.unpack_from(e+'8h',d,40)[1:4]; t=struct.unpack_from(e+'h',d,70)[0]
 off,sl,ic=struct.unpack_from(e+'fff',d,108)
 dt=e+{2:'u1',4:'i2',8:'i4',16:'f4',64:'f8',512:'u2'}[t]
 return np.frombuffer(d,dtype=dt,offset=int(off),count=int(np.prod(ds))).reshape(tuple(reversed(ds))),sl or 1,ic
def sym(m,j):
 if j&1:m=m.transpose(0,2,1)
 if j&2:m=m[:,::-1,:]
 if j&4:m=m[:,:,::-1]
 return m
fig=fetch(FIG)
ref=np.array(Image.open(io.BytesIO(fig)).convert('L'),dtype=np.float32)[1:73,32:104]
sel=np.zeros_like(ref,dtype=bool);sel[2:-2,2:-2]=True
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
LK='https://huggingface.co/datasets/MedOtter/msd-liver/resolve/6a5aad7ca262f2420d1bd4c2517b37b265db53eb/labelsTr/liver_86.nii.gz'
b0=fetch(IM+'LITS_volume-86_0000.nii.gz'); A,sl,ic=load(b0)
bb=fetch(LK); L,ls,li=load(bb)
print(json.dumps({'ct_file_sha256':hashlib.sha256(b0).hexdigest(),'label_file_sha256':hashlib.sha256(bb).hexdigest()}),file=sys.stderr,flush=True)
del b0,bb
A=sym(A,6)
L=sym(L,6)
p=np.arange(72)-35.5
gy,gx=np.meshgrid(p,p,indexing='ij')
fit=sel & ((np.floor((gx+36)/8)+np.floor((gy+36)/8))%2==0)
hold=sel & ~fit
ck=float((A.shape[1]-1)/2)
def normalize(x):return (x-x.mean())/(x.std()+1e-6)
def cor(x,y):return float(np.corrcoef(x,y)[0,1])
mask_reference=(np.array(Image.open(io.BytesIO(fig)).convert('L'))[1:73,118:190]>155)
reference_edge=ref-gaussian_filter(ref,1.5)
q=[]
for z in range(448,475):
 S=gaussian_filter(A[z].astype(np.float32)*sl+ic,2.2)
 def proj(x,C=S,ord=1):
  cy,cx,ys,xs,lo,hi=x
  raw=map_coordinates(C,[gy*ys+cy,gx*xs+cx],order=ord,mode='nearest',prefilter=False)
  return np.clip(raw,lo,hi)
 def fun(t):
  Z=proj(t)
  return normalize(Z[fit])-normalize(ref[fit])
 lo=[ck-38,ck-38,5.8,5.8,-390,100]
 hi=[ck+38,ck+38,7.8,7.8,-55,520]
 P=least_squares(fun,[ck,ck+8,6.9,6.9,-125,175],bounds=(lo,hi),
    diff_step=0.002,max_nfev=80,x_scale='jac')
 V=proj(P.x)
 vv=V-gaussian_filter(V,1.5)
 m=proj(P.x,L[z],0)>0 if P.x[4]<0 and P.x[5]>3 else proj([*P.x[:4],0,3],L[z],0)>0
 M=mask_reference
 d=2*np.count_nonzero(m&M)/(np.count_nonzero(m)+np.count_nonzero(M))
 q.append(dict(z=z,ct_fit_r=cor(V[fit],ref[fit]),ct_heldout_r=cor(V[hold],ref[hold]),ct_whole_r=cor(V[sel],ref[sel]),
    high_pass_ct_heldout_r=cor(vv[hold],reference_edge[hold]),liver_mask_same_slice_dice=float(d),fixed_orientation_fit_center_scales_hu_window=P.x.tolist()))
print(json.dumps(sorted(q,key=lambda r:-r['ct_heldout_r']),indent=2))
