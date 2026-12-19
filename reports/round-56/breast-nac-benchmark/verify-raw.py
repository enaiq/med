#!/usr/bin/env python3
"""Confirm byte identity across public CEL archives with only aggregate output."""
import collections,gzip,hashlib,itertools,json,re,tarfile,urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from runpy import run_path
v=run_path(str(Path(__file__).with_name('verify-nac.py')))
P,A,B='GSE25066','GSE20194','GSE20271'
series=(P,A,B)
args=v['args']()
file_urls={g:f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/suppl/{g}_RAW.tar' for g in series}
key={};which={};m={};z={}
for g in series:
 fn=g+'_series_matrix.txt.gz';p=args.cache/fn
 if not p.is_file() and args.download:
  p.parent.mkdir(parents=True,exist_ok=True);urllib.request.urlretrieve(v['URL'][fn],p)
 ids,meta,attrs,_,_=v['parse'](p,False)
 m[g]={u:(k,int(y)) for u,k,y in zip(ids,v['fn_key'](meta),v['labels'](g,attrs))}
 key[g]=collections.Counter(k for k,y in m[g].values() if k)
for g in series:
 which[g]={u for u,(k,y) in m[g].items() if k and sum(k in key[q] for q in series)>1}
def scan(g):
 p=args.cache/(g+'_raw.tar')
 if not p.is_file() and args.download:urllib.request.urlretrieve(file_urls[g],p)
 d={}; all_arrays=0
 with tarfile.open(p,mode='r:') as t:
  for item in t:
   if not item.isfile() or not item.name.lower().endswith('.cel.gz'):continue
   all_arrays+=1
   q=re.match(r'(GSM\d+)_',Path(item.name).name)
   if not q or q[1] not in which[g]:continue
   with gzip.GzipFile(fileobj=t.extractfile(item)) as f:
    d[q[1]]=hashlib.file_digest(f,'sha256').hexdigest()
 return g,(d,all_arrays)
with ThreadPoolExecutor(max_workers=3) as pool:z=dict(pool.map(scan,series))
out={}
for g,h in itertools.combinations(series,2):
 dg=collections.defaultdict(list);dh=collections.defaultdict(list)
 for u,(k,y) in m[g].items():
  if k:dg[k].append((u,y))
 for u,(k,y) in m[h].items():
  if k:dh[k].append((u,y))
 stats=collections.Counter()
 stats['same_CEL_basename_pairs']=0;stats['decoded_CEL_bytes_equal_pairs']=0
 stats['both_found_in_raw_archive_pairs']=0
 stats['decoded_CEL_bytes_disagree_pairs']=0
 stats['both_binary_label_and_discordant']=0
 for k in sorted(dg.keys()&dh.keys()):
  for (i,y),(j,w) in itertools.product(dg[k],dh[k]):
   stats['same_CEL_basename_pairs']+=1
   if i not in z[g][0] or j not in z[h][0]:continue
   stats['both_found_in_raw_archive_pairs']+=1
   match=z[g][0][i]==z[h][0][j]
   stats['decoded_CEL_bytes_equal_pairs' if match else 'decoded_CEL_bytes_disagree_pairs']+=1
   if y>=0 and w>=0 and y!=w:stats['both_binary_label_and_discordant']+=1
 out[g+':'+h]=dict(stats)
triple=set.intersection(*(set(k for (k,y) in m[g].values() if k) for g in series))
strict_triple=0
for k in triple:
 vals=[set(z[g][0][u] for u,(name,_) in m[g].items() if name==k and u in z[g][0]) for g in series]
 strict_triple+=bool(set.intersection(*vals))
print(json.dumps({'raw_source':file_urls,'archive_member_counts':{g:z[g][1] for g in series},'three_way_byte_equal_source_names':strict_triple,'strict_pairwise':out},indent=2,sort_keys=True))
