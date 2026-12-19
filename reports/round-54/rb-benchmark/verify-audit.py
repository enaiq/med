#!/usr/bin/env python3
"""Retinoblastoma array units, fixed-direction markers, and public subcohort checks."""
import argparse,csv,gzip,hashlib,itertools,json,re,sqlite3,tarfile,tempfile,urllib.request
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy import stats

GEO=('GSE24673','GSE110811','GSE58780','GSE208143','GSE97508','GSE125903','GSE166173')
BIOC='https://bioconductor.org/packages/release/data/annotation/src/contrib/hugene20sttranscriptcluster.db_8.8.0.tar.gz'
SRC={g+'_series_matrix.txt.gz':f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz' for g in GEO}
SRC.update({
 'GPL6244.annot.gz':'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz',
 **{g+'.soft.txt':f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=self&form=text&view=full' for g in ('GPL28718','GPL17077','GPL15207')},
 'hugene20.tar.gz':BIOC,
 'Sh-Fig4.jpg':'https://journal.gzzoc.org.cn/storage/upload/public/2026/01/05/893cd1dd84394e7491c11b8a4d7fabe32008006001143451648.jpg',
 'Sh-Fig7.jpg':'https://journal.gzzoc.org.cn/storage/upload/public/2026/03/12/39a07c0bbc72451084d7ce74150388642031988095456514048.jpg',
})
DIRECTION={g:1 for g in 'SALL1 DPP4 CDC20 HES6 FMN2 CLIC1 HSPA2'.split()}
DIRECTION.update({g:-1 for g in 'IRS1 ESRRB CCDC146 ZNF385B ANXA4'.split()})
PUBAUC={'IRS1':.857,'HSPA2':.921,'SALL1':.993,'CLIC1':.918,'HES6':.940,'FMN2':.969,'ESRRB':.983,'CCDC146':.947,'CDC20':.990,'DPP4':.965,'ZNF385B':.978,'ANXA4':.820}
PANEL4E={**DIRECTION,'SALL1':-1,'IRS1':1}
FIG7B={'Muller glia':47213,'Retinal cell':26220,'Endothelial':9553,'Goblet cell':3231,'Horizontal cell':2292,'Amacrine cell':877,'Cones':736,'Microglia':481}
OTHER=('RLBP1','RHO','MCM6','DTL','UBE2T','TOP2A','NUSAP1','CENPK','RRM2','PRAME')
WANTED=set(DIRECTION)|set(OTHER)

def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def fields(x):return next(csv.reader([x],delimiter='\t'))
def read_matrix(p, probes=None):
 meta=defaultdict(list)
 with gzip.open(p,'rt',encoding='utf-8',errors='replace') as f:
  for l in f:
   if l.startswith('!series_matrix_table_begin'):break
   if l.startswith(('!Series_','!Sample_')):
    k,*v=fields(l);meta[k.removeprefix('!')].append(v)
  keys=fields(next(f))[1:]
  assert keys==meta['Sample_geo_accession'][0]
  data={}
  for l in f:
   if l.startswith('!series_matrix_table_end'):break
   k,v=l.split('\t',1);k=k.strip('"')
   if probes is None or k in probes:
    s=np.fromstring(v.rstrip().replace('NA','nan').replace('null','nan'),sep='\t')
    if len(s)==len(keys):data[k]=s
 return keys,meta,data

def table(p):
 op=gzip.open if p.suffix=='.gz' else open
 with op(p,'rt',encoding='utf-8-sig',errors='replace') as f:
  for l in f:
   if l.startswith('!platform_table_begin'):break
  header=next(f).rstrip('\r\n').split('\t')
  for l in f:
   if l.startswith('!platform_table_end'):break
   row=l.rstrip('\r\n').split('\t')
   if len(row)>2:yield header,row

def site_map(p, byid=None):
 out=defaultdict(set); ids=defaultdict(set); sym_idx=None; eid_idx=None
 for header,row in table(p):
  if sym_idx is None:
   sym_idx=next((j for j,t in enumerate(header) if t.casefold().strip() in {'gene symbol','gene_symbol','symbol'}),-1)
   eid_idx=next((j for j,t in enumerate(header) if t.casefold().strip() in {'gene id','geneid','entrez gene id','entrez gene','entrez_gene_id','locuslink_id'}),-1)
  if byid:
   gene=byid.get(row[eid_idx].strip())
   if gene in WANTED:out[gene].add(row[0])
  else:
   if sym_idx<0 or len(row)<=sym_idx:continue
   gene=row[sym_idx].strip()
   if gene in WANTED:
    out[gene].add(row[0])
    if eid_idx>=0 and len(row)>eid_idx and row[eid_idx].strip().isdigit():ids[gene].add(row[eid_idx].strip())
 return out,ids

def bioc(p,byid):
 with tarfile.open(p,'r:gz') as f, tempfile.NamedTemporaryFile() as q:
  member=next(x for x in f if x.name.endswith('.sqlite'));q.write(f.extractfile(member).read());q.flush()
  with sqlite3.connect(q.name) as db:
   schema={k:[x[1] for x in db.execute(f'PRAGMA table_info({k})')] for k, in db.execute("select name from sqlite_master where type='table'")}
   if 'gene_id' in schema.get('probes',[]):query='SELECT probe_id,gene_id FROM probes'
   elif 'genes' in schema:query='SELECT p.probe_id, g.gene_id FROM probes p INNER JOIN genes g ON p._id=g._id'
   else:raise ValueError(schema)
   parsed=defaultdict(set)
   for probe,gid in db.execute(query):
    if gid is not None:parsed[str(probe)].add(str(gid))
   out=defaultdict(set)
   for probe,ids in parsed.items():
    if len(ids)==1 and (v:=byid.get(next(iter(ids)))):out[v].add(probe)
 return out

def metadata(g,b):
 ids,m,_=b
 source=m['Sample_source_name_ch1'][0];title=m['Sample_title'][0]
 r={'array_n':len(ids)}
 label=[]
 for k in m['Sample_characteristics_ch1']:
  d=Counter(k)
  if 0<len(d)<=8:label.append(dict(d))
 if g=='GSE24673':
  groups=[re.sub(r'_TR\d+$','',t) for t in title]
  sel=np.array([s.startswith('Retinoblastoma') for s in source])
  r['tumor_technical_group_cardinalities']=dict(Counter(Counter(x for x,v in zip(groups,sel) if v).values()))
  r['adult_retina_source_n']=sum('healthy adult' in s for s in source)
  r['GEO_primary_cultured_cell_n']=sum(len([v for v in row if v=='cell type: primary cultured cells']) for row in m['Sample_characteristics_ch1'])
  r['treated_tumor_specimens']=len({x for x,s in zip(groups,source) if s=='Retinoblastoma -Chemotreated'})
  r['untreated_tumor_specimens']=len({x for x,s in zip(groups,source) if s=='Retinoblastoma -NO Chemotreated'})
 elif g=='GSE110811':
  groups=[t.split()[-1] for t in title]; sel=np.array([s=='Retinoblastoma' for s in source])
  r['matched_normal_retina']=sum(s=='Matched normal retina' for s in source)
  r['matched_retinocytoma']=sum(s=='Matched retinocytoma' for s in source)
  r['same_key_match_normal_to_tumor']=len({k for k,s in zip(groups,source) if s=='Matched normal retina'}&{k for k,s in zip(groups,source) if s=='Retinoblastoma'})
  r['same_key_match_retinocytoma_to_tumor']=len({k for k,s in zip(groups,source) if s=='Matched retinocytoma'}&{k for k,s in zip(groups,source) if s=='Retinoblastoma'})
 elif g=='GSE58780':
  groups=[re.split(r'(?:_REP[0-9]+)?\s+',t)[0] for t in title]; sel=np.array([t.startswith('RB') for t in title])
  # The specimen label precedes the replicate suffix and the suffix precedes '(expression)'.
  groups=[re.sub(r'_REP[0-9]+','',t.split()[0]) for t in title]
  r['tumor_group_cardinalities']=dict(Counter(Counter(x for x,v in zip(groups,sel) if v).values()))
  batches=m['Sample_characteristics_ch1'][1]
  r['all_repeated_specimens_cross_batch']=all(len({y for z,y in zip(groups,batches) if z==q})>1 for q,n in Counter(groups).items() if n>1)
  r['fetal_normal_retina_n']=int((~sel).sum())
 elif g=='GSE208143':
  groups=[re.sub(r' replicate\d+$','',t) for t in title];sel=np.array(['Retinoblastoma tumor'==s for s in source])
  r['tumor_technical_group_cardinalities']=dict(Counter(Counter(x for x,v in zip(groups,sel) if v).values()))
  r['pediatric_control_technical_group_cardinalities']=dict(Counter(Counter(x for x,v in zip(groups,sel) if not v).values()))
 elif g in ('GSE97508','GSE125903'):
  groups=list(title);sel=np.array([s in ('RB primary tumor','Retinoblastoma') for s in source])
  age=[d for d in m['Sample_characteristics_ch1'] if d[0].lower().startswith('age:')][0]
  vals=[float(re.search(r'[0-9.]+',v)[0])*(12 if 'year' in v else 1) for v in age]
  for lab,sx in [('tumor',sel),('control',~sel)]:
   vv=np.array(vals)[sx]
   r[lab+'_age_months_range']=[float(vv.min()),float(vv.max())]
   r[lab+'_age_adult_or_more']=int(np.sum(vv>=216))
 elif g=='GSE166173':
  groups=[re.search(r'\d+(?:months|years)',t)[0] if re.search(r'\d+(?:months|years)',t) else t for t in title]
  sel=np.array(['Retinoblastoma [scRNA-seq]' in t for t in title])
  r['fetal_or_embryonic_retina']=sum('PCW_Retina' in t for t in title)
  r['paired_sample_count']=sum('Normal_Tissue' in t for t in title)+int(sel.sum())
  r['affected_children_with_both_tissues']=len({y for y,f in zip(groups,sel) if f}&{y for y,f,t in zip(groups,sel,title) if 'Normal_Tissue' in t})
  r['tissue_field_marks_both_affected_eye_areas_retinoblastoma']=sum(s=='Retinoblastoma' for s in source)
 else:raise ValueError(g)
 r['tumor_labeled_arrays']=int(sel.sum());r['case_source_groups_of_labeled_tumors']=len({k for k,q in zip(groups,sel) if q})
 return r,np.array(groups),sel

def auc(t,c):return float(stats.mannwhitneyu(t,c,method='asymptotic').statistic/(len(t)*len(c)))
def exact(t,c):
 pool=np.r_[t,c]; ranks=stats.rankdata(pool); n=len(t);m=len(c)
 u=float(np.sum(ranks[:n])-n*(n+1)/2)
 if n+m>15:return None
 if n>m:ranks=ranks[::-1];n,m=m,n;u=n*m-u
 d=abs(u-n*m/2)
 vals=[abs(float(np.sum(ranks[list(z)])-n*(n+1)/2)-n*m/2) for z in itertools.combinations(range(len(ranks)),n)]
 return sum(q+1e-10>=d for q in vals)/len(vals)

def compare(g,b,a,gr,sel):
 ids,m,x=b
 source=m['Sample_source_name_ch1'][0]
 allow=np.asarray([s!='Matched retinocytoma' for s in source]) if g=='GSE110811' else np.ones(len(ids),dtype=bool)
 cases=np.asarray(sorted(set(gr[sel&allow])));ctrl=np.asarray(sorted(set(gr[~sel&allow])))
 out={}
 for name,d in sorted(a.items()):
  ps=sorted(x.keys()&d)
  if not ps:continue
  y=np.mean([x[p] for p in ps],axis=0)
  if not np.isfinite(y).all():continue
  t=np.asarray([y[sel&(gr==v)].mean() for v in cases]);c=np.asarray([y[(~sel)&allow&(gr==v)].mean() for v in ctrl])
  direction=DIRECTION.get(name,1)
  o={'probe_n':len(ps),'published_direction':DIRECTION.get(name),'array_n':[int(sel.sum()),int(np.sum((~sel)&allow))],'case_n':[len(t),len(c)],
   'array_auc_in_fixed_direction':auc(direction*y[sel],direction*y[(~sel)&allow]),
   'case_auc_in_fixed_direction':auc(direction*t,direction*c),'case_rank_exact_two_sided_p':exact(direction*t,direction*c),
   'case_mean_difference_on_published_expression_scale':float(np.mean(t)-np.mean(c))}
  if g=='GSE110811':
   pairs=sorted(set(cases)&set(ctrl))
   u=np.array([direction*(y[sel&(gr==v)].mean()-y[(~sel)&allow&(gr==v)].mean()) for v in pairs])
   o.update({'paired_in_published_direction':int(np.sum(u>0)),'paired_against':int(np.sum(u<0)),'paired_equal':int(np.sum(u==0)),'paired_mean_difference_in_fixed_direction':float(u.mean())})
  out[name]=o
 return out

def r_check(b,groups,sel):
 x=b[2]; rr=np.array(list(x.values())).T
 keep=np.isfinite(rr).all(axis=0)
 z=rr[:,keep];z=z-z.mean(axis=0)
 product=np.corrcoef(z)
 inside=[];outside=[]
 for i,j in itertools.combinations(np.flatnonzero(sel),2):
  (inside if groups[i]==groups[j] else outside).append(product[i,j])
 return {'within_case_pair_n':len(inside),'between_case_pair_n':len(outside),'within_case_residual_pearson_range':[float(min(inside)),float(max(inside))],'between_case_residual_pearson_range':[float(min(outside)),float(max(outside))]}

if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('--cache',type=Path,default=Path('geo'));parser.add_argument('--download',action='store_true');a=parser.parse_args()
 for k,u in SRC.items():
  if not (a.cache/k).is_file():
   if not a.download:parser.error(f'missing {a.cache/k}')
   a.cache.mkdir(parents=True,exist_ok=True);urllib.request.urlretrieve(u,a.cache/k)
 m={g:read_matrix(a.cache/(g+'_series_matrix.txt.gz')) for g in GEO}
 gn,eid=site_map(a.cache/'GPL6244.annot.gz')
 inverse={next(iter(k)):g for g,k in eid.items() if len(k)==1}
 ann={'GSE24673':gn,'GSE110811':bioc(a.cache/'hugene20.tar.gz',inverse),'GSE58780':site_map(a.cache/'GPL28718.soft.txt',inverse)[0],'GSE208143':site_map(a.cache/'GPL17077.soft.txt')[0],'GSE97508':site_map(a.cache/'GPL15207.soft.txt')[0]}
 R={g:metadata(g,b) for g,b in m.items()}
 q={g:compare(g,m[g],d,R[g][1],R[g][2]) for g,d in ann.items()}
 c={g:r_check(m[g],R[g][1],R[g][2]) for g in ('GSE24673','GSE58780','GSE208143')}
 j={'source_sha256':{k:sha(a.cache/k) for k in SRC},'cohorts':{g:y[0] for g,y in R.items()},
 'replicate_signal_checks':c,
 'published_figure_4':{'fixed_direction_from_results_and_panel_D':DIRECTION,'visually_read_box_direction_panel_E':PANEL4E,'AUC_from_panel_C':PUBAUC,'directional_disagreements':sorted(k for k,a in PANEL4E.items() if a!=DIRECTION[k]),'published_tuning_accuracy_for_16_features':.981},
 'fixed_direction_recalculation':q,
 'publication_units':{'array_n_reported':[96,8],'healthy_fetal_n':3,'matched_affected_eyes_normal_regions_n':3,'healthy_adult_culture_labeled_n':2,'maximum_tumor_source_n_from_three_articles':sum(R[g][0]['case_source_groups_of_labeled_tumors'] for g in ('GSE24673','GSE110811','GSE58780'))},
 'single_cell_article_figure_7':{'visual_cell_type_counts':FIG7B,'total_cells':sum(FIG7B.values()),'min_exact_paired_two_sided_two_affected_children':.5,'min_exact_rank_sum_two_sided_two_tumor_vs_nine_fetal_donors':2/55,'min_exact_rank_sum_two_sided_two_tumor_vs_all_other_libraries_even_if_independent':2/78}}
 print(json.dumps(j,indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False))
