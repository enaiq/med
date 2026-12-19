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
def score(F,Q):
 A=F[:,sel];T=Q[sel]; T=T-T.mean();M=A.mean(axis=1)
 C=A-M[:,None]
 return (C*T[None,:]).sum(axis=1)/np.maximum(np.linalg.norm(C,axis=1)*np.linalg.norm(T),1e-8)
def center_crop(a,s,d):
 # Directly center around original field-of-view, preserving in-plane dimensions.
 # Blocks emulate area averaging after windowing.
 k=np.rint(np.linspace(0,s,73)).astype(int)
 q=np.add.reduceat(np.add.reduceat(a,k[:-1],axis=1),k[:-1],axis=2) / (np.diff(k)[:,None]*np.diff(k)[None,:])[None,...]
 return q
def stem(arg):
 i,ix=arg
 u=IM+f'LITS_volume-{i}_0000.nii.gz'; z=fetch(u); h=hashlib.sha256(z).hexdigest(); ns=len(z);A,m,k=load(z);del z
 # Broad geometry check with fixed nearest subsamples for every slice.
 y=np.rint((np.arange(72)+.5)/72*(A.shape[1]-1)).astype(int); x=np.rint((np.arange(72)+.5)/72*(A.shape[2]-1)).astype(int)
 D=sym(A[:,y[:,None],x[None,:]],6).astype(np.float32)*m+k
 results=[]
 for ll,rr in [(-220,200),(-160,240),(-125,175),(-150,300),(-100,400),(-120,520),(-250,700)]:
  V=np.clip(D,ll,rr)
  for dy in range(-2,3):
   for dx in range(-2,3):
    q=np.roll(ref,(dy,dx),(0,1))
    c=score(V,q)
    j=int(c.argmax())
    results.append((float(c[j]),j,ll,rr,dx,dy))
 best=max(results); z0=best[1]
 # Confirm selected slice using an area-render grid and a limited predeclared crop/translation search.
 choices=list(range(max(0,z0-3),min(A.shape[0],z0+4)))
 main=[]
 for ori in (4,6):
  S=sym(A[choices],ori).astype(np.float32)*m+k
  for crop in (0,8,16,24,32):
   F=S[:,crop:S.shape[1]-crop,crop:S.shape[2]-crop]
   for lo,hi in [(-220,200),(-160,240),(-125,175),(-150,300),(-100,400),(-120,520),(-250,700)]:
    V=center_crop(np.clip(F,lo,hi),F.shape[1],72).astype(np.float32)
    for dy in range(-3,4):
     for dx in range(-3,4):
      q=np.roll(ref,(dy,dx),(0,1));c=score(V,q); w=int(c.argmax())
      main.append((float(c[w]),choices[w],lo,hi,dx,dy,ori,crop))
 q=sorted(main,reverse=True)
 return {'LiTS_volume':i,'label_candidate_axial_index':ix,'CT_asset_bytes':ns,'CT_asset_sha256':h,'CT_asset_URL':u,
         'coarse_r_axial_window_shift':best,'confirmation_r_axial_window_shift_orientation_crop':q[0]}
if __name__=='__main__':
 with ThreadPoolExecutor(2) as ex:
  out=list(ex.map(stem,CON if len(sys.argv)==1 else [CON[int(i)] for i in sys.argv[1:]]))
 print(json.dumps(out,indent=2))
