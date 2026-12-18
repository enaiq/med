#!/usr/bin/env python3
import concurrent.futures as F, itertools, json, math, os, pathlib, sys, cv2,numpy as np,hashlib
from collections import defaultdict
import urllib.request,zipfile,io,sys
from functools import lru_cache
@lru_cache(None)
def retrieve(u):
 return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Med public evidence verification'}),timeout=70).read()
def acquire(P,groups):
 s=P/'source';s.mkdir(exist_ok=True)
 items=[m for k in groups for m in json.loads((P/'manifest.json').read_text())[k]]
 for item in items:
  target=s/item['file']
  if target.exists() and hashlib.sha256(target.read_bytes()).hexdigest()==item['sha256']:continue
  b=retrieve(item['url'])
  if 'zip_member' in item:
   assert hashlib.sha256(b).hexdigest()==item['container_sha256'];b=zipfile.ZipFile(io.BytesIO(b)).read(item['zip_member'])
  assert hashlib.sha256(b).hexdigest()==item['sha256'];target.write_bytes(b)
 return {i['file'] for i in items}

cv2.setNumThreads(1)
P=pathlib.Path(__file__).resolve().parent;s=P/'source';o=P
def desc(n):
 b=n.read_bytes();im=cv2.imdecode(np.frombuffer(b,dtype='uint8'),cv2.IMREAD_COLOR)
 h,w=im.shape[:2];f=min(1,1450/max(w,h)); im=cv2.resize(im,(round(f*w),round(f*h)),interpolation=cv2.INTER_AREA) if f<1 else im
 g=cv2.cvtColor(im,cv2.COLOR_BGR2GRAY)
 ins=[]
 for gray in [g,g[:,::-1]]:
  kp,d=cv2.SIFT_create(nfeatures=3500,contrastThreshold=.029).detectAndCompute(gray,None)
  ins.append((np.float32([k.pt for k in kp]).reshape(-1,2),d))
 return n.name,g,ins,f,hashlib.sha256(b).hexdigest()
mode=sys.argv[1] if len(sys.argv)>1 else 'cross';a_ids={'PMC9859732','PMC10259669','PMC11337928'}
def art(f):return f.split('__')[0]
allow=acquire(P,['main'] if mode=='cross' else ['main','supplement'])
with F.ThreadPoolExecutor(5) as ex: meta={r[0]:r[1:] for r in ex.map(desc,sorted([f for f in s.iterdir() if f.name in allow]))}
print('files',len(meta),sorted(set(art(k) for k in meta)),flush=True)
if mode=='cross':
 pairs=[(a,b) for a,b in itertools.combinations(meta,2) if art(a)!=art(b) and (art(a) in a_ids or art(b) in a_ids)]
else:pairs=[(a,b) for a,b in itertools.combinations_with_replacement(meta,2) if 'supplement_' in a or 'supplement_' in b]
def find(pa):
  a,b=pa;ia,fa,facta,ha=meta[a];ib,fb,factb,hb=meta[b];out=[]
  if ia is None or ib is None:return out
  for rev in [0,1]:
   d=fa[0][1];e=fb[rev][1]
   if d is None or e is None or len(e)<4 or len(d)<4:continue
   x,y=fa[0][0],fb[rev][0]
   cv2.setRNGSeed(97123)
   knn=cv2.FlannBasedMatcher(dict(algorithm=1,trees=4),dict(checks=45)).knnMatch(d,e,k=8 if a==b else 2);pp=[]
   for row in knn:
    if a==b:
     v=x[row[0].queryIdx];row=[t for t in row if (v[0]-(ib.shape[1]-1-y[t.trainIdx,0] if rev else y[t.trainIdx,0]))**2+(v[1]-y[t.trainIdx,1])**2>21**2]
    if len(row)>=2 and row[0].distance<.75*row[1].distance: pp.append([row[0].queryIdx,row[0].trainIdx])
   if len(pp)<7:continue
   u,v=np.asarray(pp).T; x=x[u];y=y[v];g=ib[:,::-1] if rev else ib;cnt0=len(x)
   for trial in range(6):
    if len(x)<7:break
    A,m=cv2.estimateAffinePartial2D(x,y,method=cv2.RANSAC,ransacReprojThreshold=2.3,maxIters=4000,confidence=.998,refineIters=8)
    if A is None or m.sum()<7:break
    m=m.ravel().astype(bool);xx,yy=x[m],y[m];x,y=x[~m],y[~m];scale=float(np.linalg.norm(A[0,:2]));area=float(cv2.contourArea(cv2.convexHull(yy)))
    if area<130 or min(np.ptp(yy,0))<9 or not .22<scale<4.5:continue
    displacement=np.linalg.norm(A[:,:2]-np.eye(2))+np.linalg.norm(A[:,2])/10
    if a==b and not rev and displacement<2:continue
    sample=[];seen=set()
    for p,q in yy:
     u,v=int(round(p)),int(round(q)); key=(u//15,v//15)
     if key in seen:continue
     seen.add(key)
     r=18
     if u<r+1 or v<r+1 or u+r>=g.shape[1] or v+r>=g.shape[0]:continue
     adj=A.copy();adj[:,2]-=[u-r,v-r];ja=cv2.warpAffine(ia,adj,(2*r,2*r),borderValue=255).astype(np.float32);jb=g[v-r:v+r,u-r:u+r].astype(np.float32)
     if min(ja.std(),jb.std())<5:continue
     ah=ja-cv2.GaussianBlur(ja,(7,7),1.45);bh=jb-cv2.GaussianBlur(jb,(7,7),1.45)
     if min(ah.std(),bh.std())<2:continue
     corr=np.corrcoef(ah.ravel(),bh.ravel())[0,1]; raw=np.corrcoef(ja.ravel(),jb.ravel())[0,1]
     frac=((jb>=42)&(jb<=231)).mean();sample.append([u,v,float(corr),float(raw),float(frac)])
    z=[r for r in sample if r[-1]>=.5];good=[r for r in z if r[2]>.72 and r[3]>.74]
    rho=np.median([r[2] for r in z]) if z else 0.
    if not good or (len(good)<3 and rho<.8):continue
    def bbox(z):return [int(z[:,0].min()),int(z[:,1].min()),int(z[:,0].max()),int(z[:,1].max())]
    out.append(dict(a=a,b=b,mirror=rev,scale_factors=[facta,factb],sha256=[ha,hb],trans=A.round(6).tolist(),inliers=int(m.sum()),total=cnt0,area=round(area,1),rho=round(float(rho),4),good=len(good),spots=len(z),bboxA=bbox(xx),bboxB=bbox(yy),points=[[u,v,round(c,4),round(raw,4),round(f,3)] for u,v,c,raw,f in good]))
  return out
out=[]
with F.ThreadPoolExecutor(4) as ex:
 for i,v in enumerate(ex.map(find,pairs)):
  if i%200==0:print(i,'/',len(pairs),flush=True)
  out+=v
  for t in v:
   if t['good']>=5 and t['rho']>.68:print('match',t['a'],t['b'],[t[k] for k in ['inliers','rho','good','spots','bboxA','bboxB','mirror']],flush=True)
out.sort(key=lambda t:(-t['good'],-t['rho'],-t['inliers']))
(o/(mode+'-results.json')).write_text(json.dumps({'pairs':len(pairs),'source_count':len(meta),'hits':out},indent=1));print('done',len(out),flush=True)
