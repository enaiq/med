#!/usr/bin/env python3
"""Transport the published coefficient vector; hold signs fixed and disclose preprocessing alternatives."""
import collections,json,re,urllib.request
from pathlib import Path
from runpy import run_path
import numpy as np
from scipy.stats import rankdata
from openpyxl import load_workbook

v=run_path(str(Path(__file__).with_name('verify-nac.py')))
P,A,E='GSE25066','GSE20194','GSE32646'
sup='https://pmc-oa-opendata.s3.amazonaws.com/PMC13489880.1/Table1.xlsx'
a=v['args']()
def source(n,u):
 p=a.cache/n
 if not p.is_file() and a.download:
  p.parent.mkdir(parents=True,exist_ok=True);urllib.request.urlretrieve(u,p)
 return p
book=source('CCND1-Table1.xlsx',sup)
def coefficients():
 w=load_workbook(book,read_only=True,data_only=True)
 for s in reversed(w.worksheets):
  for row in s.iter_rows(max_row=8, values_only=True):
   title=[str(z or '').strip().lower() for z in row]
   ids=[i for i,z in enumerate(title) if z in ('gene','gene name','symbol','gene symbol','genes')]
   bs=[i for i,z in enumerate(title) if 'coefficient' in z]
   if len(ids)==len(bs)==1:
    genes={}
    passed=False
    for line in s.values:
     if line[ids[0]]==row[ids[0]] and line[bs[0]]==row[bs[0]]:passed=True;continue
     if passed and line[ids[0]] is not None:
      gene=str(line[ids[0]]).strip().upper()
      val=line[bs[0]]
      try:b=float(val)
      except (ValueError,TypeError):continue
      if gene not in ('(INTERCEPT)','INTERCEPT') and b!=0:genes[gene]=b
    if len(genes)==15:return s.title,genes
 raise ValueError('15 signed coefficients not found in the official workbook')
sheet,beta=coefficients()
box={g:v['parse'](source(g+'_series_matrix.txt.gz',v['URL'][g+'_series_matrix.txt.gz']),True) for g in (P,A,E)}
Y={g:v['labels'](g,box[g][2]) for g in box}
audit_sets=v['pair_summary'](P,A,box,Y)
raw=audit_sets[2]
raw_keep=~np.isin(np.arange(len(Y[A])),[j for i,j in raw if Y[P][i]>=0])
def group_key(title):
 return re.sub(r'R\d+$','',title.upper())
clus=[group_key(t) for t in box[A][1]['title'][0]]
kill={clus[j] for j in range(len(clus)) if not raw_keep[j]}
after_group_drop=np.array([k not in kill for k in clus])
firsts={}
for j,k in enumerate(clus):
 t=box[A][1]['title'][0][j]
 if k not in firsts or t.upper()==k:firsts[k]=j
rep_mask=np.isin(np.arange(len(clus)),list(firsts.values()))
def platform(g):
 n=g+'.annot.gz'
 return source(n,v['URL'][n])
def mapkeys(path):
 genes=collections.defaultdict(set)
 import gzip,csv
 with gzip.open(path,'rt',encoding='utf-8-sig',errors='replace') as stream:
  for l in stream:
   if l.startswith('!platform_table_begin'):break
  t=next(csv.reader([next(stream)],delimiter='\t')); j=next(i for i,name in enumerate(t) if name.lower()=='gene symbol')
  for line in stream:
   if line.startswith('!platform_table_end'):break
   row=line.rstrip('\n').split('\t')
   if len(row)>j:
    gene={s.strip().upper() for s in row[j].split('///') if s.strip()}
    if len(gene)==1 and next(iter(gene)) in beta:genes[next(iter(gene))].add(row[0])
 return genes
def qn(X):
    # Quantile normalization with tied source values assigned the mean target quantile.
    qi=np.argsort(X,axis=0,kind='stable')
    ss=np.take_along_axis(X,qi,axis=0); qq=ss.mean(1)
    ans=np.empty_like(X)
    for j in range(X.shape[1]):
        ends=np.nonzero(np.r_[ss[:-1,j]!=ss[1:,j],True])[0]+1
        starts=np.r_[0,ends[:-1]]
        tc=np.add.reduceat(qq,starts)/(ends-starts)
        ans[qi[:,j],j]=np.repeat(tc,ends-starts)
    return ans
def summary(s,y,mask):
 x=np.where(y>=0,1-y,-1)
 return {**v['known'](y[mask]),'non_pCR_AUC':v['auc'](s[mask],x[mask])}
plans={}
for g in (P,A,E):
 ids,m,o,x,p=box[g]
 platform_id='GPL570' if g==E else 'GPL96'
 genes=mapkeys(platform(platform_id))
 ix={name:i for i,name in enumerate(p)}
 probe_indices={k:sorted(ix[i] for i in genes.get(k,[]) if i in ix and np.isfinite(x[ix[i]]).all()) for k in beta}
 if not all(probe_indices.values()):
  raise ValueError(f'Coefficient genes not represented: {g}, {[k for k,ix in probe_indices.items() if not ix]}')
 # Keep treatment selection and ranking separate. No validation outcome enters a score.
 ok=np.isfinite(x).all(1)
 normx=x.copy();normx[ok]=qn(x[ok])
 masks={'all_source_binary_label_rows':Y[g]>=0}
 if g==A:
  masks.update({'training_CEL_filename_matched':~raw_keep,
   'exclude_exact_CEL_filename_matches':raw_keep,
   'all_title_groups_one_row':rep_mask,
   'exclude_linked_title_groups_one_row_per_group':after_group_drop&rep_mask})
 d={}
 for s4,arr in (('release_scale',x),('cohort_quantile_normalized',normx)):
  for agg in ('first_unambiguous_probe','mean_unambiguous_probes'):
   s=np.zeros(len(ids))
   for k,b in beta.items():
    pi=probe_indices[k]
    s+=b*(arr[pi[0]] if agg.startswith('first') else arr[pi].mean(0))
   d[s4+':'+agg]={k:summary(s,Y[g],m) for k,m in masks.items()}
 plans[g]={'non_pCR_binarization':'RD/nCR positive; all reported pCR rows negative','source_probe_counts_for_15_features':{k:len(w) for k,w in probe_indices.items()},'discrimination':d}
print(json.dumps({'supplement_URL':sup,'supplement_sheet':sheet,'supplement_sha256':v['digest'](book),
 'coefficient_count':len(beta),'positive_coefficients':sum(w>0 for w in beta.values()),
 'source_label_pCR_overlap_selection':{'GSE20194_exact_training_CEL_basename_matches':int(sum(~raw_keep)),
 'GSE20194_title_groups_removed_with_a_training_link':len(kill),'GSE20194_rows_removed_with_a_training_link_or_member':int(sum(~after_group_drop))},
 'publication_reported_AUC':{P:.823,A:.809,E:.876},
 'fixed_published_coefficients_transported_to_public_matrices':plans},indent=2,sort_keys=True,allow_nan=False))
