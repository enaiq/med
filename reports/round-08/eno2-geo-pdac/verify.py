#!/usr/bin/env python3
"""Check provenance and paired ENO2 comparisons of two public GEO array matrices."""
import argparse,csv,gzip,hashlib,io,json,re,urllib.request
from pathlib import Path
import numpy as np
from scipy.stats import ttest_rel

GEO='https://ftp.ncbi.nlm.nih.gov/geo/'
PUB='https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41392-020-0146-6/MediaObjects/'
S={
 'gse15471.gz':(GEO+'series/GSE15nnn/GSE15471/matrix/GSE15471_series_matrix.txt.gz','c0c2cc4b0f4104454e3aec7581f831f211e7e80d3a8fc8d7cd83981741bc4ca0'),
 'gse28735.gz':(GEO+'series/GSE28nnn/GSE28735/matrix/GSE28735_series_matrix.txt.gz','9cd41f43c4dd629d5580fb10ca5695a8190c9aa531474cd6e258157457809bc1'),
 'gpl570.gz':(GEO+'platforms/GPLnnn/GPL570/annot/GPL570.annot.gz','d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394'),
 'gpl6244.gz':(GEO+'platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz','99ee70f87e02c75ff1c8dc57b6c40c0482c7ef2760e004301315ac34344ac6dc'),
 'figure1.png':(PUB+'41392_2020_146_Fig1_HTML.png','2de051aeab01d3d7fae17443b680163453c2c9014187540c1160a5e0ade0085f'),
 'figure3.png':(PUB+'41392_2020_146_Fig3_HTML.png','20b09f9a678557593a1687f71b781a4a9182440e1e5b33f08d81597ce03d8ba5'),
 'article.pdf':('https://www.nature.com/articles/s41392-020-0146-6.pdf','854764609e105fa4044e185bb2c4495e0fa70edcefaf4a132c41e18d683ad87e')
}
def get(n,cache):
 u,h=S[n]; p=cache/n
 if p.is_file():b=p.read_bytes()
 else:
  with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=90) as r:b=r.read()
 if hashlib.sha256(b).hexdigest()!=h:raise ValueError('Unexpected source bytes '+n)
 if not p.is_file():p.write_bytes(b)
 return b

def fields(l):return next(csv.reader([l],delimiter='\t'))

def probes(b):
 m={}
 with gzip.GzipFile(fileobj=io.BytesIO(b)) as fh:
  for l in io.TextIOWrapper(fh,encoding='utf-8'):
   z=l.rstrip().split('\t')
   if len(z)<4:continue
   if z[2] in ('ENO2','ACTB') and not z[0].startswith('AFFX'):
    m[z[0]]=z[2]
 return m

def analyze(b,m,k):
 dat={};meta={}; source_groups={}
 with gzip.GzipFile(fileobj=io.BytesIO(b)) as fh:
  for l in io.TextIOWrapper(fh,encoding='utf-8'):
   if l.startswith(('!Sample_title\t','!Sample_platform_id\t','!Sample_data_processing\t')):
    v=fields(l);meta[v[0]]=v[1:]
    continue
   a=l.split('\t',1)[0].strip('"')
   if a in m: dat[a]=np.array([float(x.strip('"')) for x in l.rstrip().split('\t')[1:]])
 assert dat.keys()==m.keys(),(m.keys(),dat.keys())
 for i,s in enumerate(meta['!Sample_title']):
  if k=='GSE15471':
   q=re.fullmatch(r'([NT])(\d+)(_rep)?',s)
   assert q is not None,s
   tissue,person,rep=q.groups()
  else:
   q=re.fullmatch(r'human pancreatic (tumor|nontumor) tissue, patient sample (\d+)',s)
   assert q is not None,s
   tissue=('N' if q[1]=='nontumor' else 'T');person=q[2];rep=None
  source_groups.setdefault(person,{}).setdefault(tissue,[]).append((bool(rep),i))
 assert all(set(s)=={'N','T'} for s in source_groups.values())
 tg=next(p for p in m if m[p]=='ENO2')
 out={'platform':sorted(set(meta['!Sample_platform_id'])),
       'matrix_samples':len(meta['!Sample_title']),'paired_units':len(source_groups),
       'RMA_declared_in_sample_metadata':all('RMA' in x for x in meta['!Sample_data_processing']),
       'probes_in_matrix_and_annotation':m,'paired_t_tests':{}}
 for mode in ('retain_primary','average_technical_replicates'):
  def v(x):
   rows={}
   for kind in ['N','T']:
    rows[kind]=np.array([np.mean([x[i] for rep,i in row[kind] if mode=='average_technical_replicates' or not rep]) for row in source_groups.values()])
   n,t=rows['N'],rows['T']
   r=ttest_rel(t,n)
   return {'n':len(n),'mean_normal':float(n.mean()),'mean_tumor':float(t.mean()),
       'mean_of_paired_differences':float((t-n).mean()),'t':float(r.statistic),'p_two_sided':float(r.pvalue)}
  X=dat[tg]
  counts={'ENO2_RMA':v(X),'ENO2_exp2_RMA':v(np.exp2(X))}
  for p,Z in dat.items():
   if m[p]=='ACTB':
    counts[p]={'ENO2_minus_ACTB_on_log_scale':v(X-Z),
               'linear_ratio_exp2_of_log_difference':v(np.exp2(X-Z)),
               'sensitivity_direct_ratio_of_deposited_log_scores':v(X/Z)}
  out['paired_t_tests'][mode]=counts
 return out

def main():
 a=argparse.ArgumentParser(description=__doc__)
 a.add_argument('--cache',type=Path,default=Path('.eno2-source'))
 a=a.parse_args();a.cache.mkdir(exist_ok=True,parents=True)
 b={k:get(k,a.cache) for k in S}
 o={'doi':'10.1038/s41392-020-0146-6','sources':{k:{'url':u,'sha256':h} for k,(u,h) in S.items()}}
 for k,g in [(15471,570),(28735,6244)]:
  name=f'GSE{k}';o[name]=analyze(b[f'gse{k}.gz'],probes(b[f'gpl{g}.gz']),name)
 print(json.dumps(o,ensure_ascii=False,indent=2,allow_nan=False))

if __name__=='__main__': main()
