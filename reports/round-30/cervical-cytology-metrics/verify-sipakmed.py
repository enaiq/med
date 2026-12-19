import io,os,zipfile,json,re,hashlib,sys
import urllib.request
from collections import Counter,defaultdict
from functools import lru_cache
U='https://www.kaggle.com/api/v1/datasets/download/marinaeplissiti/sipakmed'
class Remote(io.RawIOBase):
 def __init__(self,u):
  self.u=u
  self.i=0
  self.size=6875604663
  self.fetches=0
 def seekable(self):return True
 def readable(self):return True
 def tell(self):return self.i
 def seek(self,i,w=0):
  self.i=(i if w==0 else self.i+i if w==1 else self.size+i);return self.i
 def read(self,n=-1):
  if n<0:n=self.size-self.i
  if not n or self.i>=self.size:return b''
  n=min(n,self.size-self.i)
  a,b=self.i,self.i+n-1
  r=urllib.request.Request(self.u,headers={'User-Agent':'Mozilla/5.0','Range':f'bytes={a}-{b}'})
  with urllib.request.urlopen(r,timeout=28) as h:
   if h.status!=206 or h.headers.get('Content-Range','')!=f'bytes {a}-{b}/{self.size}':
    raise RuntimeError(h.status,h.headers.get('Content-Range'),a,b)
   d=h.read()
  assert len(d)==n
  self.fetches+=1
  self.i+=n
  return d

from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from itertools import combinations
import math,subprocess
PDF='https://www.iisci.net/rc-pub/front/front-article/download/137453732/lowqualitypdf/The%20Method%20of%20Self-supervised%20Cervical%20Cell%20Classification.pdf'
SCP='https://raw.githubusercontent.com/Mamunur-20/DeepCervix/f161ea1dfdeb524d8765593c44135e1cf5a10240/'
PATHS={'SIP-2':'Classification of SIPAKMED dataset/2-Class Classification/GSIPAKMED 2-Class HDFF.ipynb',
       'SIP-3':'Classification of SIPAKMED dataset/3-Class Classification/GSIPAKMED 3-Class HDFF.ipynb',
       'SIP-5':'Classification of SIPAKMED dataset/5-Class Classification/GSIPAKMED 5-Class HDFF.ipynb',
       'Herlev-2':'Classification of Herlev Dataset/GHerlev 2-Class HDFF.ipynb',
       'Herlev-7':'Classification of Herlev Dataset/GHerlev 7-Class HDFF.ipynb'}
def get(u):
 with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=27) as r:return r.read()
def digest(b):
 return hashlib.sha256(b).hexdigest()
def prior_notebook(b,n):
 a=json.loads(b); s=[''.join(c.get('source','')) for c in a['cells']]
 k=next(i for i,x in enumerate(s) if 'print(confusion_matrix(y_test, pred))' in x)
 src=s[k]
 assert 'flow_from_directory(path+"test/"' in src and 'print(confusion_matrix(y_test, pred))' in src
 assert any('glob.glob' in x and 'test_size=0.20, random_state=42' in x and 'test_size=0.25, random_state=42' in x for x in s)
 out='\n'.join(''.join(o.get('text','')) for o in a['cells'][k]['outputs'])
 M=re.findall(r'\[\[[\[\] 0-9\n]+\]\]',out)
 for x in M:
  mat=[[int(y) for y in re.findall(r'\d+',r)] for r in x.splitlines()]
  if len(mat)==n and all(len(r)==n for r in mat):break
 else:raise ValueError('No saved confusion data')
 total=sum(map(sum,mat));diag=sum(mat[i][i] for i in range(n))
 return {'notebook_sha256':digest(b),'cell_index_zero_based':k,'matrix':mat,
  'saved_test_authored_run_n':total,'saved_authored_run_correct':diag,'saved_authored_run_accuracy':round(diag/total,8),
  'saved_reported_loader_n':[(int(x),int(y)) for x,y in re.findall(r'Found (\d+) images belonging to (\d+) classes',out)]}
def enrich(hist,n,m):
 total=sum(hist.values())
 def no(k):
  p=1.
  for j in range(k-1):
   if n-1-m<=j:return 0.
   p*= (n-1-m-j)/(n-1-j)
  return p
 return sum(g*(1-no(g)) for g in hist.values())/total
def first_n(vs,m=10000):
 out=[]
 for n in range(1,m+1):
  if all(abs(Q(round(n*x),n)-x)<Q(1,20000) for x in vs):out.append(n)
 return out
def read_repo():
 from urllib.parse import quote
 A={'harbin_pdf':PDF,**{k:SCP+quote(p) for k,p in PATHS.items()}}
 with ThreadPoolExecutor() as ex:
  return dict(zip(A,ex.map(get,A.values())))

def run():
 with ThreadPoolExecutor() as ex:
  future=ex.submit(read_repo)
  Z=Remote(U)
  with zipfile.ZipFile(Z) as q:
   files=q.infolist()
  raw={}
  groups=Counter()
  by=defaultdict(list)
  for a in files:
   x=a.filename.split('/')
   if not a.filename.endswith('.bmp'):continue
   if len(x)==3:
    raw[(x[0],x[-1].removesuffix('.bmp'))]=(a.file_size,a.CRC)
   elif len(x)==4 and x[2]=='CROPPED':
    m=re.fullmatch(r'(\d+)_(\d+)\.bmp',x[-1])
    assert m,x[-1]
    groups[(x[0],m[1])]+=1
    by[x[0]].append((a.filename,a.file_size,a.CRC))
   else:raise ValueError(x)
  cards={k:[len(v),sum(ka==k for ka,_ in raw),len(set((b,c) for _,b,c in v))] for k,v in by.items()}
  assert set(raw)==set(groups) and len(raw)==966 and sum(groups.values())==4049
  meta=sorted((f.filename,f.file_size,f.CRC) for f in files)
  fingerprint=digest(json.dumps(meta,separators=(',',':')).encode())
  b=future.result()
 t=subprocess.run(['pdftotext','-layout','-','-'],input=b['harbin_pdf'],capture_output=True,check=True).stdout.decode()
 cmp=re.sub(r'\s+','',t)
 assert 'ResNet1860.1687.8896.9497.50' in cmp and '确率为61.16%' in cmp
 p97=[Q(x)/100 for x in ['98.65','97.50','96.06','94.86','96.43']]
 fifth={k:{'same_parent_training_given_test':round(enrich({g:v for g,v in groups.items() if g[0]==k},4049,3584),8),
           'share_of_source_crops':len(by[k])/4049} for k in sorted(by)}
 notes={k:prior_notebook(b[k],int(k[-1])) for k in PATHS}
 print(json.dumps({'source_archive_url':U,'source_archive_bytes':Z.size,'zip_central_directory_entry_count':len(files),
   'central_directory_metadata_sha256':fingerprint,
   'archive_label_counts_cells_fields_distinct_size_crc':[{'name':k,'cells_fields_distinct_size_crc':cards[k]}
      for k in sorted(cards)],
   'distinct_size_crc_pairs_parent_bmps':len(set(raw.values())),
   'distinct_size_crc_pairs_crop_bmps':len(set(m[1:] for v in by.values() for m in v)),
   'harbin_journal_pdf_sha256':digest(b['harbin_pdf']),
   'harbin_Table4_64_text_table_ResNet18_percent':[61.16,60.16],
   'harbin_Table4_3584_5_models_percent':[98.65,97.50,96.06,94.86,96.43],
   'conditional_max_test_holdout_crops_with_unique_3584_supervised_crops':465,
   'single_test_common_top1_denominator_minimum':min(first_n(p97)),
   'source_conditioned_training_budget':{m:{'train_crops':m,'other_crops':4049-m,
      'random_test_crop_sibling_in_train_probability':round(enrich(groups,4049,m),9)} for m in (64,512,2048,3584)},
   'source_conditioned_3584_training_sibling_expectation_by_class':fifth,
   'authored_deepcervix_notebooks':notes},indent=2,sort_keys=True))
if __name__=='__main__':run()
