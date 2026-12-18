#!/usr/bin/env python3
"""Pairwise registration with the *unchanged* round-01 matcher. Download from manifest, validate SHA-256, output aggregate metrics only. Python 3.12, OpenCV 5.1.0.95, NumPy 2.3.5."""
from pathlib import Path
import ast, hashlib, urllib.request, json, sys, itertools as it
import numpy as np,cv2
H=Path(__file__).resolve().parent
pre=Path(sys.argv[2]) if len(sys.argv)>2 else H.parents[1]/'round-01/imaging/scan_figures.py'
if hashlib.sha256(pre.read_bytes()).hexdigest()!='5bf04fc3590337b6dd55f83e2022beb9d9b9ff48433de3ee8723addd75649b04': raise ValueError('round-01 matcher version')
# Import the fixed SIFT/RANSAC functions without running the 2026-12-18 round-01 main program.
tree=ast.parse(pre.read_text())
exec(compile(ast.Module(body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in {'fe','desc','knn','one'}],type_ignores=[]),str(pre),'exec'))
sift=cv2.SIFT_create(nfeatures=3000,contrastThreshold=.025)
P=Path(sys.argv[1]);P.mkdir(exist_ok=True,parents=True)
manifest=json.loads((H/'manifest.json').read_text());images={}
for m in manifest:
 p=P/m['file']
 if p.exists():raw=p.read_bytes()
 elif 'pdf_xref' in m:
  import fitz
  pp=P/'source-1999.pdf'
  if not pp.exists():pp.write_bytes(urllib.request.urlopen(m['url'],timeout=60).read())
  if hashlib.sha256(pp.read_bytes()).hexdigest()!=m['pdf_sha256']:raise ValueError('PDF version')
  with fitz.open(pp) as pdf:raw=pdf.extract_image(m['pdf_xref'])['image']
 else:raw=urllib.request.urlopen(m['url'],timeout=60).read()
 if hashlib.sha256(raw).hexdigest()!=m['sha256']: raise ValueError(m['file'])
 if not p.exists():p.write_bytes(raw)
 im=cv2.imdecode(np.frombuffer(raw,np.uint8),cv2.IMREAD_GRAYSCALE);assert im is not None
 images[m['key']]=im
def region(name,key,rect=None):
 im=images[key]
 if rect:
  x,y,X,Y=rect;im=im[y:Y,x:X]
 f=min(1,1700/max(im.shape));im=cv2.resize(im,None,fx=f,fy=f,interpolation=cv2.INTER_AREA) if f<1 else im
 return name,im,desc(im)
def run(a,b):
 an,im,fa=a;bn,jm,fb=b;cv2.setRNGSeed(35071)
 rr=[]
 for mir in [0,1]:
  results=one(cv2.flip(im,1) if mir else im,jm,fa[mir],fb[0])
  for r in results:
   # Distinct image coordinates and geometric reprojection can be rechecked against the immutable figure version.
   r['mirror']=mir
   rr.append(r)
 return {'pair':[an,bn],'transforms':rr}
cv2.setNumThreads(2)
# Original Fig.1A and 2A, corrected equivalents: each 2x2. For each tile, remove border (3px) and label-bearing bottom strip (22px).
grids={'o1':([35,194,355],[43,170,297]),'o2':([26,173,319],[25,141,258]),'c1':([52,192,332],[4,115,227]),'c2':([32,176,319],[16,131,246])}
def tiles(k):
 xs,ys=grids[k];z=[]
 for index,(y,x) in enumerate(it.product(range(2),range(2))):
  z.append(region(k+'-'+str([0,2,4,8][index])+'Gy',k,(xs[x]+3,ys[y]+3,xs[x+1]-3,ys[y+1]-22)))
 return z
groups={}
for tag,ks in [('original',('o1','o2')),('corrected',('c1','c2'))]:
 cells=sum([tiles(k) for k in ks],[])
 groups[tag]=[run(a,b) for a,b in it.combinations(cells,2)]
# Same-modality prespecified unrelated comparison: original Fig.1B(C6, X-ray 0 Gy) vs Fig.2B(HMEC-1, X-ray 0 Gy).
groups['expected-distinct']=[run(region('o1-B0Gy','o1',(379,46,531,148)),region('o2-B0Gy','o2',(348,28,487,119)))]
# Documented permitted reproduction, pre-specified by caption: original Fig.1A vs Bik et al. 2016 Fig.3A.
groups['attributed-reuse']=[run(region('o1-all-A','o1',(35,42,355,298)),region('Bik-3A','bik',(152,4,480,266)))]
tar=[m for m in manifest if m.get('group')=='research']
fs=[(m['paper'],region(m['key'],m['key'])) for m in tar]
groups['research-cross-paper']=[run(a,b) for (ka,a),(kb,b) in it.combinations(fs,2) if ka!=kb]
out={'opencv':cv2.__version__,'numpy':np.__version__,'groups':groups}
(P/'results.json').write_text(json.dumps(out,indent=2)+'\n')
# Compact table committed with the report; the preceding results.json retains every coordinate.
compact=json.loads(json.dumps(out))
for rows in compact['groups'].values():
 for row in rows:
  for hit in row['transforms']:hit.pop('coordinates',None)
(P/'match-results.json').write_text(json.dumps(compact,indent=2)+'\n')
for g,rr in groups.items():
 print(g,len(rr),'pairs;',sum(bool(r['transforms']) for r in rr),'candidate pairs',flush=True)
 for r in rr:
  if r['transforms']:print(r['pair'],[(t['mirror'],t['inliers'],t['rho28'],t['area']) for t in r['transforms']],flush=True)

