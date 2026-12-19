#!/usr/bin/env python3
"""Recompute public GEO lung cohorts with no sample identifiers in the output."""
import argparse,csv,gzip,hashlib,json,re,urllib.request
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy import stats

GENES=['TRIP13','CAV1','CDH5','HLA-DRA','CCL4','HBZ','SPP1']
GEO=['GSE68465','GSE31210','GSE19188','GSE18842','GSE33532','GSE5350']
FILES={g+'.matrix.gz':f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/{g}'+('-GPL570' if g=='GSE5350' else '')+'_series_matrix.txt.gz' for g in GEO}
FILES['GPL96.soft.txt']='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL96&targ=self&form=text&view=full'
FILES['GPL570.annot.gz']='https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz'

def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def annotate(path):
 annotation=defaultdict(set)
 op=gzip.open if path.suffix=='.gz' else open
 with op(path,'rt',encoding='utf-8',errors='replace') as fh:
  for l in fh:
   if l.startswith('!platform_table_begin'):break
  titles=next(fh).rstrip('\r\n').split('\t')
  idx=[i for i,v in enumerate(titles) if v.lower()=='gene symbol'][0]
  for l in fh:
   if l.startswith('!platform_table_end'):break
   p=l.rstrip('\r\n').split('\t')
   if len(p)>idx and p[idx].strip() in GENES:annotation[p[idx].strip()].add(p[0])
 return annotation

def read_geo(p, probes, all_probes=False):
 meta={}; chars=defaultdict(list); exp={}
 with gzip.open(p,'rt',encoding='utf-8',errors='replace') as f:
  for line in f:
   if line.startswith('!series_matrix_table_begin'):break
   if not line.startswith('!Sample_'):continue
   k,*v=next(csv.reader([line],delimiter='\t'))
   if k=='!Sample_characteristics_ch1':
    keys={a.partition(': ')[0].lower() for a in v if ': ' in a}
    if len(keys)==1: chars[next(iter(keys))]=[a.partition(': ')[2] for a in v]
   elif k in ['!Sample_source_name_ch1','!Sample_title','!Sample_data_processing']:
    meta[k.replace('!Sample_','')]=v
  next(f)
  for l in f:
   probe=l.split('\t',1)[0].strip('"')
   if probe.startswith('!'):break
   if all_probes or probe in probes:
    v=np.fromstring(l.split('\t',1)[1].replace('null','nan').replace('NA','nan').strip(),sep='\t')
    if len(v)==len(meta['title']):exp[probe]=v
 return meta,chars,exp

def au(v, g):
 t=v[g]; c=v[~g]
 u=stats.mannwhitneyu(t,c,method='asymptotic').statistic
 return float(u/(len(t)*len(c)))

def test_details(x,y,paired=False):
 t=(stats.ttest_rel(x,y) if paired else stats.ttest_ind(x,y,equal_var=False))
 return {'n':[len(x),len(y)],'difference':float(np.mean(x)-np.mean(y)),'t':float(t.statistic),'df':float(t.df),'p':float(t.pvalue)}

def km(t,e,g):
 obs=ex=var=0.
 for x in sorted(set(t[e])):
  risk=t>=x; died=(t==x)&e
  n=np.sum(risk); n1=np.sum(risk&g); d=np.sum(died)
  if n>1:
   obs+=np.sum(died&g); ex+=d*n1/n
   var+=d*(n-d)*n1*(n-n1)/(n*n*(n-1))
 return float(stats.chi2.sf((obs-ex)**2/var,1)) if var else None

def details(g,d):
 m,c,x=d; src=m['source_name_ch1']; titles=m['title']
 if g=='GSE68465':tum=np.array([z.lower()=='lung adenocarcinoma' for z in c['disease_state']])
 elif g=='GSE31210':tum=np.array(['primary lung tumor' in z.lower() for z in src])
 elif g=='GSE33532':tum=np.array(['sub-sample' in z.lower() for z in titles])
 elif g=='GSE19188':tum=np.array([z.lower()=='tumor' for z in c['tissue type']])
 elif g=='GSE18842':tum=np.array([('tumor' in z.lower() or 'cancer' in z.lower()) and 'non' not in z.lower() for z in src])
 else:
  field=next((v for k,v in c.items() if any('adenocarcinoma' in z.lower() for z in v)),src)
  tum=np.array([('tumor' in z.lower() or 'adeno' in z.lower() or 'carcinoma' in z.lower()) and 'normal' not in z.lower() and 'non-tumor' not in z.lower() for z in field])
 return tum

def norms(a):
 q=np.log2(np.maximum(a,1)); q=q-np.mean(q,axis=1,keepdims=True)
 return q/np.linalg.norm(q,axis=1,keepdims=True)

def main():
 p=argparse.ArgumentParser()
 p.add_argument('--cache',type=Path,default=Path('geo'))
 p.add_argument('--download',action='store_true')
 p.add_argument('--skip-maqc',action='store_true')
 a=p.parse_args()
 use=[g for g in GEO if not (g=='GSE5350' and a.skip_maqc)]
 needed={k:v for k,v in FILES.items() if (not a.skip_maqc or k!='GSE5350.matrix.gz')}
 for name,url in needed.items():
  if not (a.cache/name).is_file():
   if not a.download:p.error(f'missing {a.cache/name}')
   a.cache.mkdir(parents=True,exist_ok=True)
   urllib.request.urlretrieve(url,a.cache/name)
 ann={n:annotate(a.cache/f) for n,f in [('96','GPL96.soft.txt'),('570','GPL570.annot.gz')]}
 probes=set.union(*(u for x in ann.values() for u in x.values()))
 data={g:read_geo(a.cache/(g+'.matrix.gz'),probes,all_probes=not a.skip_maqc and g in ['GSE68465','GSE5350','GSE31210']) for g in use}
 printout={'source_sha256':{k:sha(a.cache/k) for k in needed},'cohorts':{},'scores':{},'probe_annotation':{key:{g:sorted(x) for g,x in u.items()} for key,u in ann.items()}}
 flags={}
 for g,(m,c,x) in data.items():
  if g=='GSE5350':continue
  tum=flags[g]=details(g,data[g])
  record={'arrays':len(tum),'tumor':int(tum.sum()),'comparison':int((~tum).sum())}
  if g=='GSE68465':
   record['comparison_source']=dict(Counter(np.asarray(m['source_name_ch1'])[~tum]))
   record['comparison_title_prefixes']=dict(Counter(re.sub(r'\d.*','',v) for v in np.asarray(m['title'])[~tum]))
   record['tumor_disease_field']=dict(Counter(np.asarray(c['disease_state'])[tum]))
   tb=c['months_to_last_contact_or_death']
   times=np.asarray([float(z) if re.fullmatch(r'[0-9.]+',z) else np.nan for z in tb])
   sb=next(v for k,v in c.items() if 'vital' in k)
   complete=tum & np.isfinite(times) & np.isin(np.char.lower(np.array(sb,dtype=str)),['alive','dead'])
   record['tumor_complete_os']=int(complete.sum());record['tumor_os_ge_1month']=int(np.sum(complete&(times>=1)));record['comparison_complete_os']=int(np.sum((~tum)&np.isfinite(times)))
  if g=='GSE31210':
   matches=[]
   for i,z in enumerate(m['source_name_ch1']):
    if not tum[i] and (v:=re.search(r'\bKH\d+\b',z,re.I)) and v.group(0).upper() in m['title']:
     j=m['title'].index(v.group(0).upper())
     if tum[j]:matches.append([j,i])
   record['explicit_tumor_linked_lung_controls']=len(matches)
  if g=='GSE33532':
   patients=defaultdict(dict)
   for j,z in enumerate(m['title']):
    q=re.search(r'patient (\d+)',z,re.I)
    if q:
     group='tumor' if tum[j] else 'normal'
     patients[q[1]].setdefault(group,[]).append(j)
   record['distinct_source_patients']=len(patients)
   record['case_block_counts']=dict(Counter(f"{len(v.get('tumor',[]))}T+{len(v.get('normal',[]))}N" for v in patients.values()))
  printout['cohorts'][g]=record
  if np.sum(tum)==0 or np.sum(~tum)==0:continue
  key='96' if g=='GSE68465' else '570'
  for gene in GENES:
   pp=sorted(x for x in ann[key][gene] if x in data[g][2])
   vv={k:x[k] for k in pp}
   if pp:vv['mean_on_published_scale']=np.mean(np.array(list(vv.values())),axis=0)
   for k,v in vv.items():
    if not np.isfinite(v).all():continue
    u=au(v,tum); out={'auc_high_tumor':u,'auc_free_direction':max(u,1-u),'median_tumor':float(np.median(v[tum])),'median_comparison':float(np.median(v[~tum]))}
    if gene=='SPP1':
     out['welch_p_on_published_scale']=test_details(v[tum],v[~tum])['p']
     out['wilcoxon_rank_sum_p']=float(stats.mannwhitneyu(v[tum],v[~tum],alternative='two-sided').pvalue)
     if np.all(v>0):
      out['welch_p_after_log2']=test_details(np.log2(v[tum]),np.log2(v[~tum]))['p']
    if g=='GSE33532' and gene=='TRIP13':
     out['array_unpaired_welch']=test_details(v[tum],v[~tum])
     tv=np.array([np.mean(v[w['tumor']]) for w in patients.values() if len(w.get('tumor',[]))==4 and len(w.get('normal',[]))==1])
     nv=np.array([v[w['normal'][0]] for w in patients.values() if len(w.get('tumor',[]))==4 and len(w.get('normal',[]))==1])
     out['participant_paired_t']=test_details(tv,nv,True)
    if g=='GSE68465' and gene=='TRIP13':
     ev=np.char.lower(np.array(sb,dtype=str))=='dead'
     out['complete_os_median_split_p']=km(times[complete],ev[complete],v[complete]>np.median(v[complete]))
     rfield=next((v for k,v in c.items() if k=='clinical_treatment_adjuvant_rt'),None)
     if rfield:
      rad=complete & np.isin(np.char.lower(np.array(rfield,dtype=str)),['yes','1','received'])
      out['radiotherapy_n']=int(rad.sum())
      if rad.any():
       out['radiotherapy_median_own_cut_p']=km(times[rad],ev[rad],v[rad]>np.median(v[rad]))
       out['radiotherapy_median_full_cut_p']=km(times[rad],ev[rad],v[rad]>np.median(v[complete]))
       dropped=rad&(v!=np.median(v[rad]));out['radiotherapy_with_exact_median_dropped']={'n':int(dropped.sum()),'p':km(times[dropped],ev[dropped],v[dropped]>np.median(v[rad]))}
     dropped=complete&(v!=np.median(v[complete]));out['overall_with_exact_median_dropped']={'n':int(dropped.sum()),'p':km(times[dropped],ev[dropped],v[dropped]>np.median(v[complete]))}
    printout['scores'].setdefault(g,{}).setdefault(gene,{})[k]=out
 if not a.skip_maqc:
  m1,c1,x1=data['GSE5350']; m2,c2,x2=data['GSE68465']; m3,c3,x3=data['GSE31210']
  common=sorted(set(x1)&set(x2)&set(x3))
  X,Y,Z=(norms(np.array([u[k] for k in common]).T) for u in (x1,x2,x3))
  ix=np.asarray([m['title'] for m in [m1]][0])
  classifications=[]
  for j,ptext in enumerate(ix):
   s=re.search(r'(?:AFX[_\- ]*\d+|Site[_\- ]*\d+)[_\- ]*([ABCD])[_\- ]*\d+',ptext,re.I)
   if not s:s=re.search(r'\bSample\s*([ABCD])\b',m1['source_name_ch1'][j],re.I)
   classifications.append(s[1].upper() if s else '?')
  classifications=np.asarray(classifications)
  centroids=[]
  for s in 'ABCD':
   c=X[classifications==s].mean(axis=0); centroids.append(c/np.linalg.norm(c))
  centroids=np.array(centroids)
  def evaluate(q):
   rr=q@centroids.T
   return {'n':len(q),'median_r':{k:float(np.median(rr[:,j])) for j,k in enumerate('ABCD')},'nearest_centroid':dict(Counter('ABCD'[j] for j in np.argmax(rr,axis=1)))}
  printout['maqc']={'shared_probes':len(common),'controls_by_type':dict(Counter(classifications.tolist())),'director_comparisons':evaluate(Y[~flags['GSE68465']]),'director_tumors':evaluate(Y[flags['GSE68465']]),'true_lung_comparisons':evaluate(Z[~flags['GSE31210']]),'MAQC_same_assay_control':{s:evaluate(X[classifications==s]) for s in 'ABCD'}}
 print(json.dumps(printout,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False))

if __name__=='__main__':main()
