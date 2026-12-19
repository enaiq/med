#!/usr/bin/env python3
"""Read four official ZIP central directories; only fetch candidate TIFF members.
Requires Pillow. Whole-ZIP MD5 values appear in the publisher records, not this program.
"""
import io,urllib.request,zipfile,hashlib,concurrent.futures,json
from collections import Counter,defaultdict
U={
 'norm':'https://zenodo.org/records/1214456/files/NCT-CRC-HE-100K.zip?download=1',
 'nonorm':'https://zenodo.org/records/1214456/files/NCT-CRC-HE-100K-NONORM.zip?download=1',
 'external':'https://zenodo.org/records/1214456/files/CRC-VAL-HE-7K.zip?download=1',
 'old2016':'https://zenodo.org/records/53169/files/Kather_texture_2016_image_tiles_5000.zip?download=1',
}
UA='Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/131.0.0.0 Safari/537.36'

class Range(io.RawIOBase):
 def __init__(self,url):
  self.url=url; self.pos=0
  r=self.read_bytes(0,1)
  self.size=int(r[1].split('/')[-1])
 def read_bytes(self,a,n):
  for target in [self.url, self.url.replace('/records/','/record/'), self.url+('&' if '?' in self.url else '?')+'view=1']:
   req=urllib.request.Request(target,headers={'User-Agent':UA,'Range':f'bytes={a}-{a+n-1}','Accept-Encoding':'identity'})
   try:
    with urllib.request.urlopen(req,timeout=34) as r:
     h=r.headers.get('Content-Range','')
     if r.status==206 and h.startswith(f'bytes {a}-{a+n-1}/'):
      b=r.read()
      if len(b)==n:return b,h
   except (urllib.error.URLError, TimeoutError):
    continue
  raise OSError(f'No correct range for {self.url}: {a}+{n}')
 def readable(self): return True
 def seekable(self): return True
 def tell(self): return self.pos
 def seek(self,p,w=0):
  self.pos=(0 if w==0 else self.pos if w==1 else self.size)+p
  return self.pos
 def read(self,n=-1):
  if n<0:n=self.size-self.pos
  n=min(n,self.size-self.pos)
  if n<=0:return b''
  b,h=self.read_bytes(self.pos,n)
  self.pos+=len(b)
  return b

from itertools import combinations
from PIL import Image

def directory(t):
 k,u=t
 r=Range(u)
 with zipfile.ZipFile(r) as z:
  data={x.filename:(x.CRC,x.file_size) for x in z.infolist()
        if not x.filename.startswith('__MACOSX') and x.filename.casefold().endswith(('.tif','.tiff'))}
 return k,(r.size,data)

def index(data):
 out=defaultdict(list)
 for path, key in data.items():out[key].append(path)
 return out

def examine(job):
 k,f=job
 with zipfile.ZipFile(Range(U[k])) as z:b=z.read(f)
 with Image.open(io.BytesIO(b)) as im:
  return job,{'archive':k,'category':f.split('/')[-2],'native_sha256':hashlib.sha256(b).hexdigest(),
              'pixel_sha256':hashlib.sha256(im.tobytes()).hexdigest(),'shape':list(im.size),'mode':im.mode}
def main():
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as e: raw=dict(e.map(directory,U.items()))
 ix={k:index(v[1]) for k,v in raw.items()}
 records={}
 candidates={}
 for k in raw:
  size,data=raw[k]
  records[k]={'archive_bytes':size,'n':len(data),'categories':dict(Counter(p.split('/')[-2] for p in data)),
              'within_crc_size_keys_with_multiple_entries':sum(len(v)>1 for v in ix[k].values())}
  for sig,paths in ix[k].items():
   if len(paths)>1:candidates[(k,k,sig)]=[(k,p) for p in paths]
 cross={}
 for k,l in combinations(raw,2):
  same=set(ix[k])&set(ix[l])
  cross[k+':'+l]={'same_basenames':len({f.rsplit('/',1)[-1] for f in raw[k][1]}&
                                     {f.rsplit('/',1)[-1] for f in raw[l][1]}),
                  'crc_size_candidates':sum(len(ix[k][s])*len(ix[l][s]) for s in same)}
  for sig in sorted(same):candidates[(k,l,sig)]=[(k,p) for p in ix[k][sig]]+[(l,p) for p in ix[l][sig]]
 jobs=sorted({p for c in candidates.values() for p in c})
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as e: hashed=dict(e.map(examine,jobs))
 repeated=[]
 for (k,l,sig), paths in sorted(candidates.items()):
  repeated.append({'archive_pair':[k,l],'crc32_size':list(sig),'members':[hashed[p] for p in paths],
                   'distinct_native_hashes':len({hashed[p]['native_sha256'] for p in paths}),
                   'distinct_decoded_pixel_hashes':len({hashed[p]['pixel_sha256'] for p in paths})})
 print(json.dumps({'archives':records,'cross':cross,'crc_size_candidates_verified':repeated},ensure_ascii=False,indent=2,sort_keys=True))

if __name__=='__main__':main()
