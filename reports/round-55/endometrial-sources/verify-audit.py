#!/usr/bin/env python3
"""Audit public endometrial contrasts, sample-layer provenance and printed model tables."""
import argparse,csv,gzip,hashlib,itertools,io,json,re,tarfile,urllib.request,xml.etree.ElementTree as ET
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy import stats

GEO=('GSE39099','GSE17025','GSE63678','GSE106191','GSE115810','GSE56087','GSE3678')
SRC={g+'_series_matrix.txt.gz':f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz' for g in GEO}
PLATFORMS=('GPL570','GPL571','GPL96')
SRC.update({x+'.annot.gz':f'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/{x}/annot/{x}.annot.gz' for x in PLATFORMS})
SRC.update({'ANN.xml':'https://pmc-oa-opendata.s3.amazonaws.com/PMC9222484.1/PMC9222484.1.xml',
 'Wang-Fig1.jpg':'https://html.rhhz.net/JLDXXBYXB/html/PIC/jldxxbyxb-46-4-804-1.jpg',
 'GSE56087.raw.tar':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE56nnn/GSE56087/suppl/GSE56087_RAW.tar'})
ANN_UP='MMP12 MMP9 ADAMDEC1'.split()
ANN_DOWN='OGN FOXL2 IGFBP4 DCHS1 ENPP2 ALDH1A2 ADAMTS5 MXRA8 EFEMP1 EFS ENPEP'.split()
HUB='CDC20 AURKA CCNB1 DTL CEP55 CDK1 KIF11 MELK CCNB2 BUB1'.split()
COX='COX7A1 CDO1 DDIT4 DDR2 IDO1 LCN2 NR2F2 RRM2 SLC6A14 CCL20 SFRP4 OSR2'.split()
GENES=set(ANN_UP+ANN_DOWN+HUB+COX+['DEPDC1','CXCL8','CKMT1A','CKMT1B','IL33'])
ALIASES={'IL8':'CXCL8','CKMT1':'CKMT1A','CKMT1A':'CKMT1A','CKMT1B':'CKMT1B'}
SIGN={k:1 for k in ANN_UP+HUB+['DEPDC1','CXCL8','CKMT1A','IL33']}
SIGN.update({k:-1 for k in ANN_DOWN+['COX7A1','LCN2','CCL20']})

def fields(l):return next(csv.reader([l],delimiter='\t'))
def sha(path):
 with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def ann(path):
 out=defaultdict(set);multi=defaultdict(set)
 with gzip.open(path,'rt',encoding='utf-8-sig',errors='replace') as f:
  for l in f:
   if l.startswith('!platform_table_begin'):break
  h=fields(next(f)); k=next(i for i,s in enumerate(h) if s.casefold()=='gene symbol')
  for l in f:
   if l.startswith('!platform_table_end'):break
   r=l.rstrip('\r\n').split('\t')
   if len(r)<=k:continue
   v={ALIASES.get(z.strip(),z.strip()) for z in r[k].split('///')}
   for p in v&GENES:
    (out if len(v)==1 else multi)[p].add(r[0])
 return out,multi

def mat(path,wants=None):
 m=defaultdict(list);x={}
 with gzip.open(path,'rt',encoding='utf-8',errors='replace') as f:
  for l in f:
   if l.startswith('!series_matrix_table_begin'):break
   if l.startswith(('!Series_','!Sample_')):
    k,*v=fields(l);m[k.removeprefix('!')].append(v)
  ids=fields(next(f))[1:]
  assert m['Sample_geo_accession'][0]==ids
  for l in f:
   if l.startswith('!series_matrix_table_end'):break
   k,row=l.split('\t',1);k=k.strip('"')
   if wants is None or k in wants:
    v=np.fromstring(row.replace('null','nan').replace('NA','nan').strip(),sep='\t')
    if len(v)==len(ids):x[k]=v
 return ids,m,x

def values(m,name):
 return np.array(m[name][0],dtype=str)

def hist(m, prefix):
 p=prefix.lower().rstrip(':')+':'
 for r in m['Sample_characteristics_ch1']:
  if any(s.lower().startswith(p) for s in r):
   return np.asarray([v.split(':',1)[1].strip() if v.lower().startswith(p) else '' for v in r],dtype=str)
 raise KeyError(prefix)

def get_tranche(sample_date):
 return sorted(Counter(sample_date).items())

def keys106191(m):
 r=[]
 for s in values(m,'Sample_supplementary_file'):
  z=re.search(r'/GSM[0-9]+_([0-9]{2,4})-([CH])\d+-',s)
  q=re.search(r'/GSM[0-9]+_(EN[0-9]+)T[UT]\d+',s)
  r.append(z[1] if z else q[1] if q else '')
 return np.array(r,dtype=str)

def src_masks(g,m):
 s=values(m,'Sample_source_name_ch1')
 if g=='GSE39099':
  return {'atypical_hyperplasia_pool':s=='Atypical endometrial hyperplasia','normal_pool':s=='Normal endometrium','early_pool':s=='Early stage endometrial cancer','late_pool':s=='Advanced stage endometrial cancer'}
 if g=='GSE17025':
  h=hist(m,'histology')
  return {'endometrioid_79':h=='endometrioid','papillary_serous_12':h=='papillary serous','normal_source_label_12':np.char.startswith(s,'NL_'),'strict_atrophic_3':h=='atrophic endometrium','Wang_printed_control_12':np.isin(values(m,'Sample_geo_accession'),[f'GSM{i}' for i in range(425927,425939)])}
 if g=='GSE63678':
  return {'endometrial_tumor':s=='endometrial cancer tissue/cells','endometrial_normal':s=='normal endometrial tissue/cells'}
 if g=='GSE106191':
  return {'early_upload_carcinoma':s=='endometrial Cancer tissue.','later_upload_carcinoma':s=='Carcinoma','later_upload_hyperplasia':s=='Hyperplasia'}
 if g=='GSE115810':
  return {'tumor':np.char.startswith(s,'endometrium cancer'),'normal':s=='endometrium control'}
 if g=='GSE56087':
  return {'tumor':s=='endometrial tumor','adjacent':s=='adjacent normal tissue'}
 return {}

def auc(t,c):
 return float(stats.mannwhitneyu(t,c,method='asymptotic').statistic/(len(t)*len(c)))

def stage_contrast(vals,masks):
 x={k:float(vals[q][0]) for k,q in masks.items()}
 t=np.array([x['early_pool'],x['late_pool']]);normal=x['normal_pool']
 df=1; s=np.std(t,ddof=1);tst=(t.mean()-normal)/(s*np.sqrt(1+1/2)) if s else np.nan
 return {'release_log2_intensity':x,'early_minus_normal':x['early_pool']-normal,'late_minus_normal':x['late_pool']-normal,'mean_carcinoma_pools_minus_normal':float(t.mean()-normal),'mean_carcinoma_pools_minus_hyperplasia':float(t.mean()-x['atypical_hyperplasia_pool']),'unmoderated_equal_variance_t_p_at_df1_for_two_carcinoma_pools_vs_one_normal_pool':float(2*stats.t.sf(abs(tst),df)) if np.isfinite(tst) else None}

def compare(t,c,dir):
 u=auc(t,c); p=stats.mannwhitneyu(t,c,alternative='two-sided',method='asymptotic').pvalue
 return {'n':[len(t),len(c)],'auc_high_tumor':u,'fixed_auroc':u if dir==1 else 1-u,'difference_on_analysis_scale':float(np.mean(t)-np.mean(c)),'nominal_wilcoxon_p':float(p)}
 
def paired(v,m,tm,cm,key):
 ob={k:(int(np.flatnonzero((key==k)&tm)[0]),int(np.flatnonzero((key==k)&cm)[0])) for k in sorted(set(key[tm])&set(key[cm])-{''}) if k}
 y=np.array([v[t]-v[c] for t,c in ob.values()])
 if not len(y):return {'paired_n':0}
 z=stats.ttest_1samp(y,0) if len(y)>1 else None
 return {'paired_n':len(y),'positive':int(np.sum(y>0)),'negative':int(np.sum(y<0)),'ties':int(np.sum(y==0)),'mean_difference':float(y.mean()),'paired_t_p':float(z.pvalue) if z is not None and np.isfinite(z.pvalue) else None}

def paired_rnaseq(path,ids,meta,masks):
 x=np.full((len(GENES),len(ids)),np.nan);genes=sorted(GENES)
 pmap={g:i for i,g in enumerate(genes)}
 with tarfile.open(path,'r:') as t:
  for member in t:
   if not member.isfile():continue
   gsm=Path(member.name).name.split('_',1)[0]
   if gsm not in ids:continue
   j=ids.index(gsm)
   with gzip.open(t.extractfile(member),'rt') as f:
    rd=csv.DictReader(f,delimiter='\t')
    for row in rd:
     g=ALIASES.get(row['gene_short_name'],row['gene_short_name'])
     if g in pmap:
      i=pmap[g];val=float(row['FPKM'])
      x[i,j]=val if not np.isfinite(x[i,j]) else x[i,j]+val
 d={}
 key=hist(meta,'sample donor'); t=masks['tumor'];c=masks['adjacent']
 for g,v in zip(genes,x):
  if not np.isfinite(v).all():continue
  u=np.log2(v+.01)
  d[g]={**compare(u[t],u[c],SIGN.get(g,1)),'matched_pathology_pairs':paired(u,meta,t,c,key)}
 return d

def align_cn(ids,m,masks):
 i=np.asarray(ids)
 map_={'GSE17025_Zhao_all_91_tumor':(425837,425926),'GSE17025_Wang_79_tumor':(425837,425915),'GSE17025_Wang_12_control_printed':(425927,425938),'GSE63678_Wang_7_tumor_printed':(1555085,1555091),'GSE63678_Wang_5_control_printed':(1555092,1555096)}
 key={}
 for name,(a,b) in map_.items():
  if not i[0].startswith('GSM4258') and not i[0].startswith('GSM1555'):continue
  q=np.isin(i,[f'GSM{x}' for x in range(a,b+1)])
  if q.any():key[name]={'archive_group_breakdown':{k:int(np.sum(v&q)) for k,v in masks.items() if np.sum(v&q)},'exists':int(np.sum(q)),'printed_total':b-a+1}
 return key

def get_tables(path):
 x=ET.parse(path)
 tables=[]
 for t in x.findall('.//table-wrap'):
  rows=[]
  for e in t.findall('.//tr'):
   rr=[' '.join(''.join(p.itertext()).split()) for p in list(e) if p.tag in ('th','td')]
   rows.append(rr)
  tables.append(rows)
 t1,t2=tables[:2]
 numerics=[]
 for row in t2:
  r=[int(v) for v in row if v.isdigit()]
  if len(r)==6:numerics.append(r)
 assert len(numerics)==2,numerics
 cols=[numerics[0][i]+numerics[1][i] for i in range(6)]
 specs={}
 for i,label in zip((0,2,4),('training','test','validation')):
  tn,fn=numerics[0][i:i+2];fp,tp=numerics[1][i:i+2]
  specs[label]={'n_positive':tp+fn,'n_negative':tn+fp,'TN_FN_FP_TP':[tn,fn,fp,tp],
  'accuracy':(tp+tn)/(tp+tn+fp+fn),'always_cancer_accuracy':(tp+fn)/(tp+tn+fp+fn),'specificity':tn/(tn+fp),'sensitivity':tp/(tp+fn),'balanced_accuracy':.5*(tn/(tn+fp)+tp/(tp+fn)),
  'specificity_95pct_CP_lower':float(stats.beta.ppf(.025,tn,fp+1)) if tn else 0.}
 return {'printed_table_1_cells':t1,'printed_table_2_cells':t2,'cohort_confusion_sensitivity':specs,'true_label_column_totals':cols}

def main():
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=Path('geo'));p.add_argument('--download',action='store_true');a=p.parse_args()
 for name,u in SRC.items():
  if not (a.cache/name).is_file():
   if not a.download:p.error(f'missing {a.cache/name}')
   a.cache.mkdir(parents=True,exist_ok=True);urllib.request.urlretrieve(u,a.cache/name)
 pp={g:ann(a.cache/(g+'.annot.gz')) for g in PLATFORMS}
 assays={};case={};vals={}; maps={}; colids={}
 for g in GEO:
  path=a.cache/(g+'_series_matrix.txt.gz')
  platform={'GSE115810':'GPL96','GSE63678':'GPL571'}.get(g,'GPL570')
  w=pp[platform][0]; mixed=pp[platform][1]
  selected={z for probes in itertools.chain(w.values(),mixed.values()) for z in probes}
  ids,m,x=mat(path,selected);colids[g]=ids
  masks=src_masks(g,m);maps[g]=(m,masks)
  y={'arrays_n':len(ids),'series_title':m['Series_title'][0][0],'analysis_categories':{k:int(v.sum()) for k,v in masks.items()}}
  if g in ('GSE17025','GSE63678'):
   y['Wang_Jilin_printed_ranges']=align_cn(ids,m,masks)
  if g=='GSE17025':
   y['normal_histology']=dict(Counter(hist(m,'histology')[masks['normal_source_label_12']].tolist()))
   s=values(m,'Sample_source_name_ch1')
   y['declared_title_or_source_suffix_by_group']={k:dict(Counter(z.rsplit('_',1)[-1] for z in s[v])) for k,v in masks.items()}
  if g=='GSE39099':
   y['pool_donors_each']=10
   X=np.asarray([[1,0],[1,1],[1,1]])
   y['exclusive_stage_contrast_residual_df']=2-int(np.linalg.matrix_rank(np.eye(2)))
   y['both_carcinoma_pools_combined_residual_df']=3-int(np.linalg.matrix_rank(X))
   y['Wang_Zunyi_reported_total_and_corresponding_array_totals']={'reported_patients_tumor_normal':[111,22],'released_arrays_tumor_normal':[93,13],'excluded_atypical_hyperplasia_pool_count':1}
  if g=='GSE63678':
   y['tissue_category_counts_all_three_organs']=dict(Counter(values(m,'Sample_source_name_ch1').tolist()))
   y['GEO_hybridization_text_claim_Drosophila_genome_array_count']=sum('Drosophila Genome Array' in x for x in values(m,'Sample_hyb_protocol'))
  if g=='GSE106191':
   key=keys106191(m);s=values(m,'Sample_submission_date')
   q=masks['early_upload_carcinoma']|masks['later_upload_hyperplasia']
   y['submission_tranche_by_histology_label']={k:dict(Counter(s[v].tolist())) for k,v in masks.items()}
   y['direct_CEL_filename_case_key_count_by_type']={k:len(set(key[v])-set([''])) for k,v in masks.items()}
   hk=set(key[masks['later_upload_hyperplasia']])-set([''])
   y['filename_matched_hyperplasia']={k:len(hk&set(key[v])) for k,v in masks.items() if 'carcinoma' in k}
   y['filename_matched_hyperplasia_any_carcinoma']=len(hk&set(key[~masks['later_upload_hyperplasia']]))
   X=np.column_stack([np.ones(int(q.sum())),masks['early_upload_carcinoma'][q],s[q]==sorted(set(s[q]))[0]])
   y['PLOS_28_vs_33_upload_tranche_and_status_plus_intercept_rank']=int(np.linalg.matrix_rank(X))
   y['PLOS_28_vs_33_design_columns']=int(X.shape[1])
  if g=='GSE56087':
   donors=hist(m,'sample donor')
   y['verified_matched_donor_keys_n']=len(set(donors[masks['tumor']])&set(donors[masks['adjacent']]))
   y['FPKM_expression_location']='GSE56087_RAW.tar, one public FPKM table per GSM'
   case[g]=paired_rnaseq(a.cache/'GSE56087.raw.tar',ids,m,masks)
  assays[g]=y
  if g not in ('GSE39099','GSE17025','GSE106191','GSE63678','GSE115810'):continue
  gene_result={}
  for gene in sorted(GENES):
   probes=sorted(w[gene]&x.keys())
   extra=sorted(mixed[gene]&x.keys())
   if not probes and not extra:continue
   v=[]
   for probe in probes:
    u=x[probe]
    if np.isfinite(u).all() and (g not in ('GSE17025','GSE39099') or np.all(u>0)):
     v.append(np.log2(u) if g in ('GSE17025','GSE39099') else u)
   a0={'unambiguous_probes_used':len(v),'annotation_ambiguous_probe_count':len(extra)}
   if not v:
    gene_result[gene]=a0;continue
   v0=np.mean(v,axis=0); direction=SIGN.get(gene,1)
   a0['fixed_high_for_tumor']=direction==1
   names=[(q,r) for q,r in {
    'GSE17025':[('endometrioid_79','normal_source_label_12'),('endometrioid_79','strict_atrophic_3'),('endometrioid_79','Wang_printed_control_12'),('papillary_serous_12','normal_source_label_12')],
    'GSE106191':[('early_upload_carcinoma','later_upload_hyperplasia'),('later_upload_carcinoma','later_upload_hyperplasia')],
    'GSE63678':[('endometrial_tumor','endometrial_normal')],
    'GSE115810':[('tumor','normal')],'GSE39099':[]}[g]]
   for t,c in names:
    a0[t+' vs '+c]=compare(v0[masks[t]],v0[masks[c]],direction)
    if g=='GSE106191':
     a0[t+' vs '+c]['filename_verified_pairs']=paired(v0,m,masks[t],masks[c],keys106191(m))
   if g=='GSE39099':
    a0['pool_contrasts']=stage_contrast(v0,masks)
    if len(v)>1:a0['pool_contrasts_per_unambiguous_probe']={k:stage_contrast(u,masks) for k,u in zip(probes,v)}
   gene_result[gene]=a0;vals.setdefault(g,{})[gene]=v0
  case[g]=gene_result
 # Unweighted, published-direction marker vote; median reference of each cohort.
 diagnostic={}
 direction={**dict.fromkeys(ANN_UP,1),**dict.fromkeys(ANN_DOWN,-1)}
 for g, vp in vals.items():
  if g=='GSE39099':continue
  _,mask=maps[g]
  use=np.logical_or.reduce(list(mask.values()))
  score=np.zeros(len(use)); used=[]
  for k,dir in direction.items():
   if k in vp:
    z=dir*vp[k];score+=(z>np.median(z[use]));used.append(k)
  tests={'GSE106191':[('early_upload_carcinoma','later_upload_hyperplasia'),('later_upload_carcinoma','later_upload_hyperplasia')],
         'GSE17025':[('endometrioid_79','normal_source_label_12'),('endometrioid_79','strict_atrophic_3'),('endometrioid_79','Wang_printed_control_12'),('papillary_serous_12','normal_source_label_12')],
         'GSE63678':[('endometrial_tumor','endometrial_normal')],'GSE115810':[('tumor','normal')]}
  for t,c in tests[g]:
   diagnostic[g+':'+t+' vs '+c]={'used_genes':used,**compare(score[mask[t]],score[mask[c]],1)}
 y={'input_sha256':{k:sha(a.cache/k) for k in SRC},'GEO':assays,'fixed_marker_scores':case,
    'illustrative_ANN_unweighted_signed_median_vote_not_original_NN':diagnostic,'Genes_2022_public_tables': get_tables(a.cache/'ANN.xml')}
 print(json.dumps(y,indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False))
if __name__=='__main__':main()
