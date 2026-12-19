#!/usr/bin/env python3
"""Audit public breast NAC/pCR benchmark roles; output aggregates only."""
import argparse,csv,gzip,hashlib,itertools,json,re,urllib.request
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
PARENT='GSE25066'; A='GSE20194'; B='GSE20271'; C='GSE22093'; D='GSE23988'; E='GSE32646'
BASE=(PARENT,A,B,C,D,E); SUB=('GSE25055','GSE25065')
OUTCOME={PARENT:'pathologic_response_pcr_rd',A:'pcr_vs_rd',B:'pcr or rd',C:'pcr.v.rd',D:'pcr.v.rd',E:'pathologic response pcr ncr',**dict.fromkeys(SUB,'pathologic_response_pcr_rd')}
URL={g+'_series_matrix.txt.gz':f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz' for g in BASE+SUB}
URL.update({g+'.annot.gz':f'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/{g}/annot/{g}.annot.gz' for g in ('GPL96','GPL570')})
def args():
 a=argparse.ArgumentParser();a.add_argument('--cache',type=Path,default=Path('geo'));a.add_argument('--download',action='store_true');return a.parse_args()
def inputs(a):
 for n,u in URL.items():
  p=a.cache/n
  if not p.is_file():
   if not a.download:raise FileNotFoundError(p)
   p.parent.mkdir(parents=True,exist_ok=True)
   urllib.request.urlretrieve(u,p)
def row(z):return next(csv.reader([z],delimiter='\t'))
def digest(path):
 with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def field(s):return next(iter(s), '')
def parse(path,include_probes):
 with gzip.open(path,'rt',errors='replace') as f:
  m=defaultdict(list)
  for l in f:
   if l.startswith('!series_matrix_table_begin'):break
   if l.startswith('!Sample_'):
    k,*v=row(l);m[k[8:]].append(v)
  ids=row(next(f))[1:]
  assert m['geo_accession'][0]==ids
  obs=[{} for gsm in ids]
  for li in m['characteristics_ch1']:
   for i,s in enumerate(li):
    if ':' in s:
     k,v=s.split(':',1);obs[i][k.lower().strip()]=v.strip()
  if not include_probes:return ids,m,obs,np.empty((0,len(ids))),[]
  p=[];X=[]
  for l in f:
   if l.startswith('!series_matrix_table_end'):break
   name,vals=l.split('\t',1)
   y=np.fromstring(vals.strip().replace('NA','nan').replace('null','nan'), sep='\t')
   if y.size==len(ids):
    X.append(y);p.append(name.strip('"'))
  return ids,m,obs,np.array(X),p
def labels(g,obs):
 def enc(s):
  z=s.casefold().strip()
  if z=='pcr':return 1
  if z in ('rd','ncr'):return 0
  return -1
 return np.array([enc(v.get(OUTCOME[g],'')) for v in obs])
def filename(url):
 name=url.rsplit('/',1)[-1].lower()
 if not name.endswith('.cel.gz'):return ''
 return re.sub(r'^gsm[0-9]+_|^gsm[0-9]+(?=[.])','',name) if re.match(r'^gsm[0-9]+_.+',name) else ''
def key(g,t,s):
 t=t.upper().strip()
 if g==PARENT:
  s=s.upper()
  if 'ISPY-' in s:return 'ISPY:'+t
  if 'USO-' in s:return f'US{int(t)}' if t.isdigit() else ''
 elif g==A:t=t.removeprefix('BR_FNA_')
 else:t=t.removeprefix('BREAST CANCER ').removeprefix('TUMOR ')
 t=re.sub(r'[-_]', '', t)
 pat=re.fullmatch(r'(MDA|MEXICO|PERU|SPAIN|LBJ|US|M)(\d+)(R\d+)?',t)
 if not pat:return ''
 return pat[1]+str(int(pat[2]))
def names(g,m):
 return [key(g,t,s) for t,s in zip(m['title'][0],m['source_name_ch1'][0])]
def norm(X):
 x=X-X.mean(1,keepdims=True)
 x=x-x.mean(0,keepdims=True)
 n=np.linalg.norm(x,axis=0)
 return x/n
def fn_key(m):
 return [filename(u) for u in m['supplementary_file'][0]]
def known(y):
 return {'rows':len(y),'pCR':int(sum(y==1)),'RD':int(sum(y==0)),'missing_or_other':int(sum(y<0))}
def pair_summary(ga,gb,box,Y):
 da,db=box[ga],box[gb];ia,ma,_,xa,pa=da;ib,mb,_,xb,pb=db
 sp=sorted(set(pa)&set(pb));re1={p:i for i,p in enumerate(pa)};re2={p:i for i,p in enumerate(pb)}
 x=xa[[re1[p] for p in sp]];y=xb[[re2[p] for p in sp]]
 filt=np.isfinite(x).all(1)&np.isfinite(y).all(1)&(np.std(x,1)>1e-12)&(np.std(y,1)>1e-12)
 x=x[filt];y=y[filt];sc=norm(x).T@norm(y)
 rawa,rawb=fn_key(ma),fn_key(mb);ka,kb=names(ga,ma),names(gb,mb)
 ix1=defaultdict(list);ix2=defaultdict(list);ik1=defaultdict(list);ik2=defaultdict(list)
 for i,k in enumerate(rawa):
  if k:ix1[k].append(i)
 for j,k in enumerate(rawb):
  if k:ix2[k].append(j)
 for i,k in enumerate(ka):
  if k:ik1[k].append(i)
 for j,k in enumerate(kb):
  if k:ik2[k].append(j)
 raw={(i,j) for k in ix1.keys()&ix2.keys() for i in ix1[k] for j in ix2[k]}
 labels={(i,j) for k in ik1.keys()&ik2.keys() for i in ik1[k] for j in ik2[k]}
 best1=np.argmax(sc,axis=1);best2=np.argmax(sc,axis=0)
 candidates={(i,j) for i,j in enumerate(best1) if best2[j]==i and sc[i,j]>=.92}
 strict=raw|{(i,j) for i,j in labels&candidates}
 # Keep unlabeled strong expression matches separate from known same archival filename or source identity.
 s1,s2=Y[ga],Y[gb]
 def report(z):
  paired=sum(1 for i,j in z if s1[i]>=0 and s2[j]>=0)
  return {'pairs':len(z),'left_rows':len({i for i,j in z}),'right_rows':len({j for i,j in z}),
   'pCR_RD_labeled_pairs':paired,'outcome_discordant_among_labeled_pairs':sum(1 for i,j in z if s1[i]>=0 and s2[j]>=0 and s1[i]!=s2[j]),
   'residual_correlation_range':[round(float(min(sc[i,j] for i,j in z)),10),round(float(max(sc[i,j] for i,j in z)),10)] if z else []}
 return {'shared_informative_probe_count':int(sum(filt)),
  'same_archive_CEL_basename':report(raw),'source_label_and_reciprocal_correlation_ge_0_92':report(labels&candidates),
  'combined_evidence':report(strict),'expression_only_reciprocal_correlation_ge_0_92':report(candidates-strict),
  'left_maximum_R_residual':round(float(sc.max()),10)},strict,raw,sc
def auc(score,y):
 q=(y>=0)&np.isfinite(score);score=score[q];y=y[q];n1=int(sum(y==1));n0=int(sum(y==0))
 if n0*n1==0:return None
 return round(float((rankdata(score)[y==1].sum()-n1*(n1+1)/2)/(n0*n1)),10)
def match_pct(v,w,a):return (2*w-1)*a<=2*10000*v<(2*w+1)*a
def zhang():
 p=(6515,7878,6190,6933)
 fs=[]
 for tp in range(34):
  fn=33-tp
  for tn in range(34):
   fp=33-tn
   if not (tp+fp and tp+tn):continue
   v=[(tp+tn,66),(tp,33),(tp,tp+fp),(2*tp,2*tp+fp+fn)]
   if all(match_pct(a,b,c) for (a,c),b in zip(v,p)):fs.append([tp,fn,tn,fp])
 # 26/33 = 78.787878%, paper prints 78.78 (truncation)
 t=[]
 for tp in range(34):
  for tn in range(34):
   fn=33-tp;fp=33-tn
   if tp+fp==0 or tp+tn==0:continue
   v=[(tp+tn,66),(tp,33),(tp,tp+fp),(2*tp,2*tp+fn+fp)]
   if all((int(10000*a/c)==b if i==1 else match_pct(a,b,c)) for i,((a,c),b) in enumerate(zip(v,p))):
    t.append({'TP_FN_TN_FP':[tp,fn,tn,fp],'printed_recall_formula_percent':round(100*tp/(tp+tn),8),'standard_recall_percent':round(100*tp/(tp+fn),8)})
 return {'published_accuracy_recall_precision_F1_percent':[65.15,78.78,61.90,69.33],'balanced_stratified_test_n':66,
  'strict_rounding_solutions':fs,'recall_truncation_others_rounding_solutions':t,'source_unbalanced_majority_RD_accuracy':round(389/488,10)}
def main():
 a=args();inputs(a)
 box={g:parse(a.cache/(g+'_series_matrix.txt.gz'),g in BASE) for g in BASE+SUB};Y={g:labels(g,box[g][2]) for g in box}
 for g,(i,m,o,x,p) in list(box.items()):
  if g=='GSE20271':
   assert np.nanmedian(x)>25
   # MAS5 public linear intensity converted to adjacent log scale.
   box[g]=(i,m,o,np.log2(np.maximum(x,.01)),p)
 ids={g:set(box[g][0]) for g in box}
 info={g:known(y) for g,y in Y.items()}
 sets={g:{} for g in BASE}; seen={}
 for ga,gb in itertools.combinations(BASE,2):
  k,strict,raw,sc=pair_summary(ga,gb,box,Y)
  seen[ga+':'+gb]=k
  sets[ga][gb]=strict;sets[gb][ga]={(j,i) for i,j in strict}
  k['left_labeled_subset_also_right']=known(Y[ga][list(sorted({i for i,j in strict if Y[gb][j]>=0}))])
  k['right_labeled_subset_also_left']=known(Y[gb][list(sorted({j for i,j in strict if Y[ga][i]>=0}))])
 # Clinical-title families within MAQC, all-patient count and endpoint label pairing.
 k=names(A,box[A][1]);t=[re.sub(r'R\d+$','',v.upper().removeprefix('BR_FNA_')) for v in box[A][1]['title'][0]]
 group=defaultdict(list)
 for j,n in enumerate(t):group[n].append(j)
 out={'input_sha256':{n:digest(a.cache/n) for n in URL},'GEO_binary_outcomes':info,
 'GSE25066_official_super_series_check':{'both_children_intersect':len(ids[SUB[0]]&ids[SUB[1]]),'children_union_equals_parent':ids[SUB[0]]|ids[SUB[1]]==ids[PARENT]},
 'GSE20194_title_repeat_suffix_groups':{'groups':len(group),'multirow_groups':sum(len(z)>1 for z in group.values()),'both_pCR_RD_groups':sum(1 for z in group.values() if set(Y[A][z])>={0,1})},
 'pairs':seen,'Zhang_Li_2019_metric_check':zhang()}
 print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False))
if __name__=='__main__':main()
