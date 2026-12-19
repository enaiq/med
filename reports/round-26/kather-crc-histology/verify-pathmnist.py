#!/usr/bin/env python3
"""Audit exact decoded RGB bytes of the official 28 px distribution (205.6 MB)."""
import io,urllib.request,zipfile,hashlib,concurrent.futures,json
from collections import Counter,defaultdict
from ast import literal_eval
URL='https://zenodo.org/records/10519652/files/pathmnist.npz?download=1'
UA='Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/131.0.0.0 Safari/537.36'
total=205615438
step=8*1024**2
def part(a):
 e=min(a+step,total)-1
 for u in [URL,URL+"&part=archive"]:
  try:
   request=urllib.request.Request(u,headers={'User-Agent':UA,'Accept-Encoding':'identity','Range':f'bytes={a}-{e}'})
   with urllib.request.urlopen(request,timeout=20) as r:
    if r.status!=206 or not r.headers.get('Content-Range','').startswith(f'bytes {a}-{e}/'):
     continue
    v=r.read()
    if len(v)==e+1-a:return v
  except (urllib.error.URLError,TimeoutError):
   continue
 raise ValueError((a,e))
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as p:
 b=b''.join(p.map(part,range(0,total,step)))
assert len(b)==205615438 and hashlib.md5(b).hexdigest()=='a8b06965200029087d5bd730944a56c1'
z=zipfile.ZipFile(io.BytesIO(b))
def begin(file):
 assert file.read(6)==b'\x93NUMPY'
 major,minor=file.read(2)
 h=literal_eval(file.read(int.from_bytes(file.read(2 if major<2 else 4),'little')).decode())
 assert h['descr'] in ('|u1','<i8','<i4') and not h['fortran_order']
 return h
lookup={}; classcounts={}
for split in ('train','val','test'):
 with z.open(split+'_labels.npy') as f:
  h=begin(f)
  lab=list(f.read()) if h['descr']=='|u1' else [int.from_bytes(w,'little') for w in iter(lambda:f.read(8 if h['descr']=='<i8' else 4),b'')]
 with z.open(split+'_images.npy') as f:
  h=begin(f)
  assert h['shape']==(len(lab),28,28,3)
  rec=defaultdict(list);cls=Counter()
  for i,p in enumerate(iter(lambda:f.read(28*28*3),b'')):
   d=hashlib.sha256(p).hexdigest()
   rec[d].append(lab[i])
  assert sum(map(len,rec.values()))==len(lab)
  lookup[split]=rec
  classcounts[split]=dict(Counter(lab))
CLASSES=('ADI','BACK','DEB','LYM','MUC','MUS','NORM','STR','TUM')
out={
 'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'md5':hashlib.md5(b).hexdigest(),
 'splits':{k:{'n':sum(classcounts[k].values()),'categories':{CLASSES[i]:classcounts[k][i] for i in range(9)},
              'distinct_decoded_images':len(r),'identical_conflicting_labels':sum(len(set(x))>1 for x in r.values())}
          for k,r in lookup.items()},
 'cross':{}
}
for x,y in [('train','val'),('train','test'),('val','test')]:
 a,c=lookup[x],lookup[y]; keys=a.keys()&c.keys()
 out['cross'][x+':'+y]={'shared_image_pixel_hashes':len(keys),'first_n':sum(len(a[k]) for k in keys),'second_n':sum(len(c[k]) for k in keys)}
print(json.dumps(out,indent=2,sort_keys=True))
