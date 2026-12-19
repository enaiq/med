#!/usr/bin/env python3
"""Rank public LiTS labels against the reference silhouette in Ren et al. fig. 3."""
from urllib.request import urlopen,Request
from concurrent.futures import ThreadPoolExecutor
from PIL import Image
import numpy as np
import json,sys,gzip,io,struct,hashlib
U='https://html.rhhz.net/ZZDXXBLXB/html/PIC/zzdxxblxb-58-1-65-3.jpg'
D='https://huggingface.co/datasets/MedOtter/msd-liver/resolve/6a5aad7ca262f2420d1bd4c2517b37b265db53eb/labelsTr/'
def fetch(u):
    for _ in range(3):
        try:
            with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0','Referer':U.rsplit('/PIC/',1)[0]+'/20260109.htm'}),timeout=17) as r: return r.read()
        except OSError as e:err=e
    raise err
def nii(b):
    z=gzip.decompress(b); e='<' if struct.unpack_from('<i',z,0)[0]==348 else '>'
    ds=struct.unpack_from(e+'8h',z,40)[1:4]
    dt={2:'u1',4:'i2',8:'i4',256:'i1',512:'u2'}[struct.unpack_from(e+'h',z,70)[0]]
    off,sl,ic=struct.unpack_from(e+'fff',z,108)
    return np.frombuffer(z,dtype=e+dt,offset=int(off),count=int(np.prod(ds))).reshape(tuple(reversed(ds)))
b=fetch(U); print(json.dumps({'figure_bytes':len(b),'figure_sha256':hashlib.sha256(b).hexdigest()}),file=sys.stderr,flush=True)
a=np.asarray(Image.open(io.BytesIO(b)).convert('L'))
print(a.shape,file=sys.stderr,flush=True)
assert a.shape==(182,700)
# First row, second column. The straight gray edge is excluded.
mk=(a[1:73,118:190]>=155)
gy,gx=np.where(mk); print({'mask_area':int(mk.sum()),'mask_box':[int(gy.min()),int(gy.max()),int(gx.min()),int(gx.max())]},file=sys.stderr,flush=True)
def sym(m,j):
    if j & 1:m=m.transpose(0,2,1)
    if j & 2:m=m[:,::-1,:]
    if j & 4:m=m[:,:,::-1]
    return m
def series(i):
    try:b=fetch(D+'liver_'+str(i)+'.nii.gz'); A=nii(b)
    except Exception as e:return {'vol':i,'error':str(e)}
    N=mk.shape[0]
    yy=np.rint((np.arange(N)+.5)/N*(A.shape[1]-1)).astype(int)
    xx=np.rint((np.arange(N)+.5)/N*(A.shape[2]-1)).astype(int)
    best=[]
    for j in range(8):
        B=sym(A,j)[:,yy[:,None],xx[None,:]]
        for rule in (1,2):
            F=B>0 if rule==1 else B==1
            den=F.sum(axis=(1,2))+mk.sum()
            scores=[]
            for dy in (-2,0,2):
                for dx in (-2,0,2):
                    gm=np.roll(mk,(dy,dx),(0,1))
                    d=2*np.count_nonzero(F&gm,axis=(1,2))/den
                    w=int(d.argmax());scores.append((float(d[w]),w,j,dx,dy,rule))
            best.append(max(scores))
    score,k,j,dx,dy,rule=max(best)
    return {'vol':i,'dice':score,'z_axial_array_index':k,'transform_bit_swap_flip_y_flip_x':j,'dx':dx,'dy':dy,'liver_foreground_code':rule}
if __name__=='__main__':
    seq=list(map(int,sys.argv[1:])) if len(sys.argv)>1 else range(131)
    with ThreadPoolExecutor(7) as ex: rows=list(ex.map(series,seq))
    qq=sorted((q for q in rows if 'dice' in q),key=lambda q:-q['dice'])
    print(json.dumps({'top_twenty':qq[:20],'successes':len(qq),'errors':[r for r in rows if 'error' in r]},indent=2))
