#!/usr/bin/env python3
"""Scan same-domain cross-paper publisher figures; write paths are relative to --data. Requires numpy and OpenCV 5.1.0."""
import cv2,numpy as np,json,itertools,hashlib,os,sys,time
from pathlib import Path
P=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent; man=json.loads((P/'manifest.json').read_text()); cv2.setNumThreads(2); cv2.setRNGSeed(35071)
names=list(range(len(man))); hcc={'PMC8286141','PMC5993152'};npc={'PMC6156962','PMC6303844','PMC3845539'}
def readimg(m):
 b=(P/m['file']).read_bytes(); assert hashlib.sha256(b).hexdigest()==m['sha256'];im=cv2.imdecode(np.frombuffer(b,np.uint8),cv2.IMREAD_GRAYSCALE)
 f=min(1,1700/max(im.shape));return cv2.resize(im,None,fx=f,fy=f,interpolation=cv2.INTER_AREA) if f<1 else im
ims={i:readimg(m) for i,m in enumerate(man)}
sift=cv2.SIFT_create(nfeatures=3000,contrastThreshold=.025)
def fe(im):
 k,d=sift.detectAndCompute(im,None)
 return np.array([v.pt for v in k],dtype='float32'),d
def desc(im):
 return [fe(im),fe(cv2.flip(im,1))]
Fs={i:desc(im) for i,im in ims.items()}
def knn(d1,d2):
 if d1 is None or d2 is None or min(len(d1),len(d2))<3:return {}
 m=cv2.FlannBasedMatcher(dict(algorithm=1,trees=4),dict(checks=64)).knnMatch(d1,d2,k=2)
 return {v[0].queryIdx:v[0].trainIdx for v in m if len(v)==2 and v[0].distance<.72*v[1].distance}
def one(im1,im2,f1,f2):
 c,d=f1;e,g=f2;fw=knn(d,g);bw=knn(g,d); pairs=[(i,j) for i,j in fw.items() if bw.get(j)==i]
 out=[];n0=len(pairs)
 for t in range(3):
  if len(pairs)<6:break
  a=np.array([c[i] for i,j in pairs]);b=np.array([e[j] for i,j in pairs])
  A,ok=cv2.estimateAffinePartial2D(a,b,method=cv2.RANSAC,ransacReprojThreshold=3,maxIters=4000,confidence=.995,refineIters=10)
  if A is None or ok.sum()<6:break
  ok=ok.ravel().astype(bool); pairs=[p for p,good in zip(pairs,ok) if not good]
  u,v=a[ok],b[ok];scale=np.hypot(*A[0,:2])
  hull=cv2.convexHull(v);area=float(cv2.contourArea(hull)); h,w=im2.shape
  if area<250 or min(np.ptp(v,0))<12 or not .15<scale<7:continue
  src=cv2.warpAffine(im1,A,(w,h),flags=cv2.INTER_LINEAR,borderValue=255); valid=cv2.warpAffine(np.ones(im1.shape,np.uint8),A,(w,h),flags=cv2.INTER_NEAREST,borderValue=0).astype(bool)
  corrs=[]
  for block in [12,28]:
   loc=[]
   for x,y in v:
    x0=max(0,int(x)-block);x1=min(w,int(x)+block);y0=max(0,int(y)-block);y1=min(h,int(y)+block)
    win=np.s_[y0:y1,x0:x1];ok1=valid[win]; s=src[win][ok1].astype(float);r=im2[win][ok1].astype(float)
    if len(s)>128 and s.std()>8 and r.std()>8:loc.append(np.corrcoef(s,r)[0,1])
   corrs.append(float(np.median(loc)) if loc else 0.)
  out.append(dict(inliers=int(len(v)),matched=n0,area=round(area,1),rho12=round(corrs[0],4),rho28=round(corrs[1],4),scale=round(scale,4),A=A.round(7).tolist(),coordinates=v.round(1).tolist()))
 return out
pairs=[(a,b) for a,b in itertools.combinations(names,2) if man[a]['pmcid']!=man[b]['pmcid'] and any({man[a]['pmcid'],man[b]['pmcid']}<=s for s in (hcc,npc,{'PMC5993152','PMC6778622'}))]
out=[]
def compare(a,b,control=None):
 for mirror in [0,1]:
  i=ims[a] if not mirror else cv2.flip(ims[a],1); results=one(i,ims[b],Fs[a][mirror],Fs[b][0])
  for r in results:r.update(a=man[a]['file'] if a<len(man) else str(a),b=man[b]['file'] if b<len(man) else str(b),mirror=mirror,control=control);out.append(r)
for a,b in pairs:compare(a,b)
# Prespecified cross-domain negative: HCC primary figure 1 vs 2018 surgical NPC figure 1 (no expectation of shared biological image).
def first(pmc):return next(i for i,m in enumerate(man) if m['pmcid']==pmc and m['label'].strip('.').split()[-1]=='1')
compare(first('PMC8286141'),first('PMC6303844'),'nonmatching-papers')
# Deliberate crop/contrast/scale/mirror of first HCC figure, to test recovery, not proof of sensitivity on other mechanisms.
a=first('PMC8286141');im=ims[a];y,x=im.shape;patch=im[y//4:3*y//4,x//4:3*x//4];patch=cv2.resize(cv2.flip(patch,1),None,fx=.78,fy=.78); patch=cv2.convertScaleAbs(patch,alpha=.75,beta=29);b=len(man);ims[b]=patch;Fs[b]=desc(patch);compare(a,b,'synthetic-mirrored-crop')
(P/'match-results.json').write_text(json.dumps({'opencv':cv2.__version__,'pairs':len(pairs),'list':[[man[a]['file'],man[b]['file']] for a,b in pairs],'candidates':out},indent=2));print('pairs',len(pairs),'transforms',len(out));print('all controls',[(r['control'],r['inliers'],r['rho28']) for r in out if r['control']])
for r in sorted([r for r in out if not r['control']],key=lambda r:r['inliers']*(max(0,r['rho28'])**2),reverse=True)[:24]:print(r['a'],r['b'],r['inliers'],r['rho12'],r['rho28'],r['scale'],r['mirror'])

