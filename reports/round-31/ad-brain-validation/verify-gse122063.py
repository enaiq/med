#!/usr/bin/env python3
"""Recompute donor-aware diagnostic summaries of public postmortem brain array records."""
from concurrent.futures import ThreadPoolExecutor
from urllib.request import Request,urlopen
from collections import Counter,defaultdict
from scipy.stats import mannwhitneyu,ttest_ind
import numpy as np
import csv,gzip,hashlib,io,json

GPL_ANNOT='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL16699&targ=self&form=text&view=data'
MATRIX='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122063/matrix/GSE122063_series_matrix.txt.gz'
GENES={'CCR5','CCL2','FCGR2A','ITGB2','TREM2','C3','MS4A4A'}
A='Alzheimer\'s disease'
V='Vascular dementia'
N='Control'
def get(u):
 with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=85) as r:
  return r.read()
def sha(b): return hashlib.sha256(b).hexdigest()
def agilent(raw):
 group={}
 head=None
 for b in io.BytesIO(raw):
  if b.startswith(b'ID\t'):
   head=b.decode().rstrip('\r\n').split('\t')
   continue
  if head is None or b.startswith(b'!'):continue
  a=b.decode().rstrip('\r\n').split('\t')
  if len(a)!=len(head):continue
  d=dict(zip(head,a))
  if d['GENE_SYMBOL'] in GENES and d['CONTROL_TYPE']=='FALSE':
   group[d['ID']]=(d['GENE_SYMBOL'],d['NAME'])
 return group
def read_geo(raw,probe):
 meta=defaultdict(list);table=False;n=0
 every=[];sel={}
 for b in gzip.GzipFile(fileobj=io.BytesIO(raw)):
  if b.startswith(b'!series_matrix_table_begin'):table=True;continue
  if b.startswith(b'!series_matrix_table_end'):break
  if not table:
   if b.startswith(b'!Sample'):
    row=next(csv.reader([b.decode()],delimiter='\t'))
    meta[row[0]].append(row[1:])
   continue
  a=b.split(b'\t',1)
  key=a[0].strip(b'"').decode()
  if key=='ID_REF':
   gs=next(csv.reader([b.decode()],delimiter='\t'))[1:]
   assert gs==meta['!Sample_geo_accession'][0];continue
  n+=1
  if n%11 and key not in probe:continue
  xx=np.fromstring(a[1].decode(),sep='\t',dtype=float)
  if xx.size!=len(gs) or not np.isfinite(xx).all():continue
  if not n%11:every.append(xx)
  if key in probe:sel[key]=xx
 subjects=[]
 for j,title in enumerate(meta['!Sample_title'][0]):
  f=dict(x[j].split(': ',1) for x in meta['!Sample_characteristics_ch1'])
  subjects.append((f['subject id'],f['brain region'],f['patient diagnosis']))
 assert n==58717 and len(subjects)==136
 return subjects,sel,np.stack(every).T,n
def num(z): return float(f'{float(z):.10g}')
def measures(x,y):
 m=mannwhitneyu(x,y,alternative='two-sided')
 return {'n_pos':len(x),'n_ctrl':len(y),'mean_diff':num(np.mean(x)-np.mean(y)),'score_higher_is_case_auc':num(m.statistic/(len(x)*len(y))),
         'Mann_Whitney_p_as_if_units_independent':num(m.pvalue),
         'Welch_p_as_if_units_independent':num(ttest_ind(x,y,equal_var=False).pvalue)}
def groupmean(X,subject,only_regions=None,collapse_to_donor=True):
 bucket=defaultdict(list)
 for i,(don,reg,dia) in enumerate(subject):
  if only_regions is not None and reg not in only_regions:continue
  bucket[don,reg,dia].append(i)
 b={k:np.mean(X[v]) for k,v in bucket.items()}
 if collapse_to_donor:
  d=defaultdict(list)
  for (don,reg,dia),v in b.items():d[don,dia].append(v)
  o={k:float(np.mean(v)) for k,v in d.items()}
 else:o={(dk,reg,dia):v for (dk,reg,dia),v in b.items()}
 return o
def split_measures(scores,subject,case):
 Y=np.asarray([s[-1] for s in subject])
 whole=measures(scores[Y==case],scores[Y==N])
 by_donor=groupmean(scores,subject)
 two=measures([v for k,v in by_donor.items() if k[-1]==case],[v for k,v in by_donor.items() if k[-1]==N])
 two_layers={}
 for reg in sorted({s[1] for s in subject}):
  i=[j for j,s in enumerate(subject) if s[1]==reg]
  z=groupmean(scores,subject,{reg},collapse_to_donor=False)
  two_layers[reg]={'raw_arrays':measures(scores[[j for j in i if Y[j]==case]],scores[[j for j in i if Y[j]==N]]),
      'donor_region':measures([v for k,v in z.items() if k[-1]==case],[v for k,v in z.items() if k[-1]==N])}
 return {'all_assay_rows':whole,'equal_donor_after_equal_region':two,'region_specific':two_layers}
def trace(X,subject):
 X=X-X.mean(axis=1,keepdims=True)
 X=X/np.linalg.norm(X,axis=1,keepdims=True)
 D=X@X.T
 np.fill_diagonal(D,-np.inf)
 types=[s[-1] for s in subject]
 p=np.array([s[0] for s in subject])
 reg=np.array([s[1] for s in subject])
 same=p[:,None]==p[None,:]
 def subset(legal):
  i=np.flatnonzero(legal)
  m=D[np.ix_(i,i)]
  group=same[np.ix_(i,i)]
  raw=i[np.argmax(m,axis=1)]
  clean=i[np.argmax(np.where(group,-np.inf,m),axis=1)]
  return {'rows':int(i.size),
          'left_out_row_closest_is_same_donor':int(np.sum(p[i]==p[raw])),
          'left_out_row_closest_is_same_donor_and_region':int(np.sum((p[i]==p[raw])&(reg[i]==reg[raw]))),
          'left_out_row_correct_diagnosis':sum(types[k]==types[t] for k,t in zip(i,raw)),
          'left_out_donor_correct_diagnosis':sum(types[k]==types[t] for k,t in zip(i,clean))}
 return {'three_labels':subset([True]*len(types)),'AD_vs_control':subset([y in (A,N) for y in types]),
         'profile_cosine_above_sample_mean_features':int(X.shape[1])}
def stats(subject):
 h=defaultdict(Counter)
 s=defaultdict(set)
 for don,reg,dia in subject:
  h[dia][(don,reg)]+=1
  s[dia].add(don)
 assert sum(len(x) for x in s.values())==len({a[0] for a in subject})
 return {k:{'donors':len(s[k]),'donor_region_count':len(h[k]),'assay_rows':sum(h[k].values()),
         'rows_per_donor_region':dict(Counter(h[k].values())),
         'rows_by_region':{r:sum(v for (d,b),v in h[k].items() if b==r) for r in sorted({k[1] for k in h[k]})}}
         for k in sorted(s)}
def main():
 with ThreadPoolExecutor() as ex:
  a,b=ex.map(get,(GPL_ANNOT,MATRIX))
 P=agilent(a)
 subjects,values,X,n=read_geo(b,P)
 tab={}
 for gene in sorted(GENES):
  bits=defaultdict(list); rows=[]
  for k,(g,probe) in P.items():
   if gene==g and k in values:
    bits[probe].append(values[k]);rows.append(k)
  assert bits,gene
  x=np.mean(np.asarray([np.mean(u,axis=0) for u in bits.values()]),axis=0)
  tab[gene]={'feature_rows':len(rows),'unique_named_probes':len(bits),'feature_ids':sorted(rows,key=int),
              'AD':split_measures(x,subjects,A),'VaD':split_measures(x,subjects,V)}
  # Probe collapsing sensitivity, with the same fixed score direction and aggregation.
  for name, mm in bits.items():
   Z=np.mean(mm,axis=0)
   tab[gene].setdefault('per_probe_donor_AD_vs_control_auc',{})[name]=split_measures(Z,subjects,A)['equal_donor_after_equal_region']['score_higher_is_case_auc']
 print(json.dumps({'source_annot_sha256':sha(a),'source_matrix_gzip_sha256':sha(b),'source_matrix_features':n,
   'tissue_unit_counts':stats(subjects),'nearest_profile_audit_not_paper_model':trace(X,subjects),
   'genes':tab},indent=2,sort_keys=True,ensure_ascii=False))
if __name__=='__main__':main()
