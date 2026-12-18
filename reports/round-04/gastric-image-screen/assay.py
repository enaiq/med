#!/usr/bin/env python3
"""Compare tissue-only and assay-only windows from publication PDFs (no recolouring; crop and use luminance for registration)."""
import pathlib,sys,cv2,numpy as np,itertools,json,fitz,concurrent.futures as EX,hashlib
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

cv2.setNumThreads(1);cv2.setUseOptimized(True);D=pathlib.Path(__file__).resolve().parent; acquire(D,['pdfs'])
# Internal boundaries after excluding dividers, scale text, axes, and legends; windows x1,y1,x2,y2.
specs={}
def grid(p,f,pg,xx,yy,mod,pre='',edge=11):
 out=specs.setdefault((p,f,pg),[])
 for iy,(y,v) in enumerate(zip(yy,yy[1:])):
  for ix,(x,u) in enumerate(zip(xx,xx[1:])):
   out.append((mod,pre+f'R{iy+1}C{ix+1}',(x+edge,y+edge,u-edge,v-edge)))
C='PMC10259669';T='PMC9859732';L='PMC11337928';
grid(C,'3D',10,[95,306,514,726,933,1142],[463,628,795],'Transwell','',10)
grid(C,'3E',10,[94,358,622,883,1143,1406],[866,1055,1237],'Scratch','',13)
grid(C,'3F',10,[94,358,622,883,1143,1406],[1308,1509],'Tube','',14)
grid(C,'4C',12,[1274,1621,1977],[37,221,410,599,786,970,1159],'Histology','',15)
grid(C,'6A',15,[79,289,508,716,930],[83,246,422],'Transwell','',10)
grid(C,'6B',15,[79,345,606,882,1146],[477,674,878],'Scratch','',13)
grid(C,'6C',15,[79,341,606],[948,1154,1362],'Tube','',14)
grid(T,'3A',12,[43,305,574],[75,270,469],'Scratch','AGS',13)
grid(T,'3A',12,[724,994,1261],[75,270,469],'Scratch','HGC27',13)
grid(T,'3A',12,[43,309,578],[630,830,1034],'Scratch','MKN28',13)
grid(T,'3B',12,[37,285,534],[1197,1393,1586],'Transwell','AGS',12)
grid(T,'3B',12,[37,285,534],[1703,1893,2082],'Transwell','HGC27',12)
grid(T,'3B',12,[37,286,534],[2180,2369,2567],'Transwell','MKN28',12)
grid(L,'1E',7,[167,429,690,950,1208],[928,1116,1310],'Histology','',10)
grid(L,'3I',11,[889,1185,1485,1787,2086],[1280,1520,1750,1990,2240],'Histology','',14)
grid(L,'8A/B',21,[5,198,382,565,758,937],[160,351,540],'LeptinMigration','left',13)
grid(L,'8A/B',21,[1064,1253,1440,1630,1813,2000],[159,351,540],'LeptinMigration','right',13)
grid(L,'8E',21,[895,1197,1497,1804,2105],[1597,1806,1998],'Histology','',12)
a=[]
for (pmc,fig,pg),u in specs.items():
 nm=D/'source'/(pmc+'.pdf');d=fitz.open(nm);o=d[pg-1];xx=max(o.get_images(),key=lambda x:x[2]*x[3]);raw=d.extract_image(xx[0])['image'];im=cv2.imdecode(np.frombuffer(raw,'uint8'),cv2.IMREAD_GRAYSCALE);cv2.setRNGSeed(63771)
 h,w=im.shape[:2]
 for mod,nam,(x,y,X,Y) in u:
  X=min(X,w);Y=min(Y,h);g=im[y:Y,x:X]
  if not g.size or min(g.shape)<24:continue
  sch=cv2.SIFT_create(contrastThreshold=.018,edgeThreshold=11);fe=[]
  for M in (g,g[:,::-1]):
   kp,des=sch.detectAndCompute(M,None);fe.append((np.array([k.pt for k in kp],dtype=np.float32).reshape(-1,2),des))
  a.append(dict(pmc=pmc,fig=fig,page=pg,img_sha256=hashlib.sha256(raw).hexdigest(),assay=mod,panel=nam,rect=[x,y,X,Y],g=g,f=fe))
print('panels',len(a),flush=True)
def public(a):
 return {k:v for k,v in a.items() if k not in ('g','f')}
def calc(x,y):
 a,b=x['g'],y['g'];ret=[]
 for flip,(l,e) in enumerate(y['f']):
  v,d=x['f'][0]
  if min(len(v),len(l))<5:continue
  m=cv2.BFMatcher().knnMatch(d,e,k=2);bm=cv2.BFMatcher().knnMatch(e,d,k=2);s0={w[0].queryIdx:w[0].trainIdx for w in bm if len(w)==2 and w[0].distance<.80*w[1].distance}
  pairs=[(v[z.queryIdx],l[z.trainIdx]) for z,w in m if z.distance<.80*w.distance and s0.get(z.trainIdx)==z.queryIdx]
  if len(pairs)<6:continue
  v,l=np.asarray(pairs).transpose(1,0,2)
  cv2.setRNGSeed(63771);K,V=cv2.estimateAffinePartial2D(np.ascontiguousarray(v),np.ascontiguousarray(l),method=cv2.RANSAC,ransacReprojThreshold=2,maxIters=5000,confidence=.999)
  if K is None or V.sum()<6:continue
  m=V.ravel().astype(bool);v,l=v[m],l[m];ar=float(cv2.contourArea(cv2.convexHull(l)));sc=np.linalg.norm(K[0,:2])
  if ar<350 or min(np.ptp(l,0))<14 or not .2<sc<5:continue
  h,w=b.shape;bb=b[:,::-1] if flip else b;ga=cv2.warpAffine(a,K,(w,h),borderValue=255); ok=cv2.warpAffine(np.ones_like(a),K,(w,h),flags=cv2.INTER_NEAREST).astype(bool)
  if ok.sum()<1200:continue
  k=np.ones((11,11),np.uint8);mask=cv2.erode(ok.astype(np.uint8),k).astype(bool);ah=ga.astype(np.float32);bh=bb.astype(np.float32);higha=ah-cv2.GaussianBlur(ah,(9,9),1.65);highb=bh-cv2.GaussianBlur(bh,(9,9),1.65)
  if mask.sum()<500:continue
  ncc=float(np.corrcoef(ah[mask],bh[mask])[0,1]);n2=float(np.corrcoef(higha[mask],highb[mask])[0,1])
  # Include every geometrically verified outcome; identify positive specimen context separately from anomaly.
  ret.append(dict(a=public(x),b=public(y),flip=flip,scale=float(sc),inliers=int(m.sum()),hull=ar,raw_r=ncc,texture_r=n2,overlap=int(mask.sum()),transform=K.tolist(),coordinates=l.round(2).astype(float).tolist()))
 return ret
pairs=[(x,y) for x,y in itertools.combinations(a,2) if x['assay']==y['assay'] or set([x['assay'],y['assay']])=={'Transwell','LeptinMigration'}]
with EX.ThreadPoolExecutor(4) as e:out=sum(e.map(lambda p:calc(*p),pairs),[])
out.sort(key=lambda k:-k['texture_r'])
print('pairs',len(pairs),'geometric',len(out),flush=True)
for r in out[:25]:print([(r[k]['pmc'],r[k]['fig'],r[k]['panel']) for k in ['a','b']],r['inliers'],round(r['raw_r'],4),round(r['texture_r'],4),r['scale'],flush=True)
(D/'assay-results.json').write_text(json.dumps(dict(n_panels=len(a),n_pairs=len(pairs),selection=[public(x) for x in a],matches=out),indent=2))
