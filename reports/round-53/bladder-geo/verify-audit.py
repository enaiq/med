#!/usr/bin/env python3
"""Recompute public bladder GEO provenance and published SRS, emitting only aggregates."""
import argparse,csv,gzip,hashlib,itertools,json,re,urllib.request
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy import stats

GEO=('GSE13507','GSE19423','GSE37815')
ABERRANT='GSM340542'
SRS={'AURKA':.0089,'DHCR24':.1233,'EPHA3':.3092,'IRF5':.0851,'MYC':.0003,'SORBS2':.0003,'STK40':.0003,'TGFB1I1':.0003}
HOME={'TSHZ3','ZFHX4','ZEB2','MEIS1','ISL1','HOXC4'}
GEOURL={g+'.matrix.gz':f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz' for g in GEO}
URL={
 **GEOURL,
 'ArrayExpress13507.sdrf.txt':'https://www.ebi.ac.uk/biostudies/files/E-GEOD-13507/E-GEOD-13507.sdrf.txt',
 'ArrayExpress37815.sdrf.txt':'https://www.ebi.ac.uk/biostudies/files/E-GEOD-37815/E-GEOD-37815.sdrf.txt',
 'GSE13507.illumina_raw.txt':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE13nnn/GSE13507/suppl/GSE13507_illumina_raw.txt',
 'GSE37815.non-normalized.txt.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE37nnn/GSE37815/suppl/GSE37815_non-normalized.txt.gz',
 'SRS-Fig4.jpg':'https://html.rhhz.net/ZLFZYJ/html/PIC/zlfzyj-50-4-384-4.jpg',
 'H-Fig7.jpg':'https://pmc-oa-opendata.s3.amazonaws.com/PMC8334560.1/fmolb-08-688298-g007.jpg',
 'GPL6102.annot.gz':'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6102/annot/GPL6102.annot.gz',
}

def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def fields(l):return next(csv.reader([l],delimiter='\t'))

def matrix(p):
 m=defaultdict(list)
 with gzip.open(p,'rt',encoding='utf-8',errors='replace') as f:
  for l in f:
   if l.startswith('!series_matrix_table_begin'):break
   if l.startswith('!Sample_'):
    k,*v=fields(l);m[k.removeprefix('!Sample_')].append(v)
  names=fields(next(f))[1:]
  assert names==m['geo_accession'][0]
  out={}
  for l in f:
   if l.startswith('!series_matrix_table_end'):break
   k,v=l.split('\t',1)
   out[k.strip('"')]=np.fromstring(v.replace('null','nan').replace('NA','nan').rstrip(),sep='\t')
 return names,m,out

def ebi(p):
 with p.open(encoding='utf-8-sig') as f:
  d=csv.reader(f,delimiter='\t'); cols=next(d)
  for r in d:
   if r[0].split()[0]==ABERRANT:
    return {'original_control_title':next((x for x in r if re.match(r'^Control C\d+',x)),None),'human':any(x=='Homo sapiens' for x in r),'normal_bladder':any('normal bladder mucosae'==x.lower().strip() for x in r),'array_reference':next((v for v in r if v=='A-MEXP-930'),None)}
 raise ValueError('target missing in EBI material')

def map_phen(m,i):
 v={}
 for col in m['characteristics_ch1']:
  if ':' in col[i]:
   k,w=col[i].split(':',1); v[k.strip().lower()]=w.strip()
 return v

def get_group(m):
 a=np.asarray(m['source_name_ch1'][0],dtype=object)
 return a

def srs_probe(p,G):
 with gzip.open(p,'rt',encoding='utf-8-sig',errors='replace') as f:
  for l in f:
   if l.startswith('!platform_table_begin'):break
  cols=fields(next(f))
  si=next(i for i,k in enumerate(cols) if k.lower() in ('gene symbol','symbol'))
  o=defaultdict(list)
  for l in f:
   if l.startswith('!platform_table_end'):break
   v=fields(l)
   if len(v)>si and v[si].strip() in G:o[v[si].strip()].append(v[0])
 return {k:sorted(v) for k,v in o.items()}

def subsets(d):
 ids={g:set(v[0]) for g,v in d.items()}
 result={}
 for g,h in itertools.combinations(d,2):
  a,b=d[g],d[h];gix={s:i for i,s in enumerate(a[0])};hix={s:i for i,s in enumerate(b[0])}
  overlap=sorted(ids[g]&ids[h]);ii=[gix[s] for s in overlap];jj=[hix[s] for s in overlap]
  common=sorted(a[2].keys()&b[2].keys())
  assert len(common)>40000
  same=sum(int(np.sum(a[2][k][ii]==b[2][k][jj])) for k in common)
  res={'A_arrays':len(a[0]),'B_arrays':len(b[0]),'shared_GSM':len(overlap),'union_GSM':len(ids[g]|ids[h]),'shared_probe_rows':len(common),'equal_numeric_cells':same,'paired_numeric_cells':len(common)*len(overlap),'common_source_breakdown':dict(Counter(a[1]['source_name_ch1'][0][i] for i in ii))}
  exact0=0
  for x,y in zip(ii,jj):
   if map_phen(a[1],x)==map_phen(b[1],y):exact0+=1
  res['shared_exact_characteristics']=exact0
  result[g+'_'+h]=res
 return result

def raw_extract(path,want):
 op=gzip.open if path.suffix=='.gz' else open
 with op(path,'rt',encoding='utf-8-sig',errors='replace') as f:
  labels=fields(next(f));barcodes=fields(next(f))
  assert labels[0]=='GEO ACCESSIONS' and barcodes[0]=='PROBE_ID'
  # Illumina layout has unique sample headings within the expression-valued block.
  hits={x:labels.index(x) for x in sorted(want) if x in labels}
  b={x:barcodes[j] for x,j in hits.items()}
  out={}
  for l in f:
   v=l.rstrip('\r\n').split('\t')
   if len(v)>max(hits.values()) and v[0]:
    try:out[v[0]]=np.array([float(v[j]) for j in hits.values()])
    except ValueError:continue
 return b,out

def raw_pair(cache,want):
 a,x=raw_extract(cache/'GSE13507.illumina_raw.txt',want)
 b,y=raw_extract(cache/'GSE37815.non-normalized.txt.gz',want)
 probes=sorted(x.keys()&y.keys())
 assert sorted(a)==sorted(b) and ABERRANT in a
 i=sorted(a).index(ABERRANT)
 dif=np.array([x[k]-y[k] for k in probes])
 return {'parent_probe_rows':len(x),'child_probe_rows':len(y),'common_probe_rows':len(probes),'same_CEL_or_chip_internal_id':sum(a[k]==b[k] for k in a),'compared_shared_arrays':len(a),'identical_values':int(np.sum(dif==0)),'paired_values':dif.size,'max_absolute_difference':float(np.max(np.abs(dif))),'GSM340542_equal_values':int(np.sum(dif[:,i]==0)),'GSM340542_identical_chip_id':a[ABERRANT]==b[ABERRANT]}

def logrank(t,e,g):
 O=E=V=0.
 for tim in np.unique(t[e]):
  r=t>=tim; event=(t==tim)&e; n=np.sum(r); n1=np.sum(r&g); d=np.sum(event)
  if n>1:
   O+=np.sum(event&g); E+=d*n1/n; V+=d*(n-d)*n1*(n-n1)/(n*n*(n-1))
 return float(stats.chi2.sf((O-E)**2/V,1)) if V else None

def timed_auc(t,e,sc,grid):
 result={};surv=1.; g0={}
 for v in np.unique(t):
  g0[v]=surv
  surv*=1.-np.sum((t==v)&~e)/np.sum(t>=v)
 for j in grid:
  a=(t<j)&e;b=t>j
  if not a.any() or not b.any():result[str(j)]=None;continue
  cases=sc[a]; ctr=sc[b];w=np.array([1/g0[v] for v in t[a]])
  v=np.mean((cases[:,None]>ctr[None,:])+.5*(cases[:,None]==ctr[None,:]),axis=1)
  result[str(j)]=float(np.average(v,weights=w))
 return result

def srs_analyses(mats,ann):
 ids,m,x=mats['GSE13507']; keys=set(SRS)
 vv={gene:np.mean(np.array([x[p] for p in ann[gene] if p in x]),axis=0) for gene in sorted(keys)}
 assert all(np.isfinite(a).all() for a in vv.values())
 src=get_group(m); phen=[map_phen(m,i) for i in range(len(ids))]
 primary=src=='Primary bladder cancer'
 t=np.array([float(z['survival month']) if 'survival month' in z else np.nan for z in phen]); e=np.array([z.get('overall survival','').lower()=='death' for z in phen]); c=np.array([z.get('cancer specific survival','').lower()=='death' for z in phen])
 therapy=np.isin(ids,mats['GSE19423'][0]); meth=np.isin(ids,mats['GSE37815'][0])
 result={'scoring_formula_coefficients':SRS,'probe_counts':{g:len([p for p in ann[g] if p in x]) for g in keys},'source_primary_n':int(primary.sum()),'source_n_with_os':int(np.sum(primary&np.isfinite(t))),'source_primary_deaths_os':int(np.sum(primary&e))}
 for scorelabel,mat in {'published_log2_values':vv,'gene_z_scores_sensitivity':{k:(v-v[primary].mean())/v[primary].std(ddof=1) for k,v in vv.items()}}.items():
  scores=np.sum([SRS[k]*v for k,v in mat.items()],axis=0)
  months=np.arange(13)*12
  pubhi=[68,50,30,25,18,15,11,7,6,4,3,1,0]
  publo=[97,87,73,58,51,39,31,22,16,13,8,2,0]
  median=float(np.median(scores[primary]))
  midpoint_top68=float(np.mean(np.sort(scores[primary])[-69:-67]))
  main={}
  for label,cut in [('validation_median',median),('impose_published_68_high_via_same_score_ranking',midpoint_top68)]:
   q=scores>cut
   hi=[int(np.sum(primary&q&(t>=v))) for v in months]
   lo=[int(np.sum(primary&~q&(t>=v))) for v in months]
   main[label]={'high_at_risk':hi,'low_at_risk':lo,'risk_count_L1_distance_from_publication':sum(abs(a-b) for a,b in zip(pubhi+publo,hi+lo)),'logrank_p':logrank(t[primary],e[primary],q[primary])}
  result[scorelabel+':Figure4A']={'published_at_risk_high':pubhi,'published_at_risk_low':publo,'published_P':.039,'geo_score_median_ties':int(np.sum(scores[primary]==median)),'minimum_ties_required_for_published_high_if_validation_median':int(len(scores[primary])-pubhi[0]-(len(scores[primary])-1)//2),'checks':main}
  for outcome,events in [('OS',e),('CSS_endpoint_sensitivity',c)]:
   for mode,sub in [('all_primary',primary),('after_removing_both_overlapping_subseries',primary&~(therapy|meth)),('BCG_shared_subseries',primary&therapy),('methylation_shared_subseries',primary&meth)]:
    r=sub&np.isfinite(t);fi=mode+':'+outcome+':'+scorelabel;ct=float(np.median(scores[primary]));gr=scores>ct
    result[fi]={'n':int(np.sum(r)),'deaths':int(np.sum(r&events)),'fixed_GSE13507_cut_high_n':int(np.sum(gr&r)),'fixed_GSE13507_cut_logrank_p':logrank(t[r],events[r],gr[r]),'ipcw_auc':timed_auc(t[r],events[r],scores[r],[12,36,60]),'risk_counts_fixed_median':[[int(np.sum(r&gr&(t>=j))),int(np.sum(r&~gr&(t>=j)))] for j in range(0,151,25)]}
 return result

def contrast(mats,ann):
 result={}
 for geo in ['GSE13507','GSE37815']:
  g,m,x=mats[geo];src=get_group(m)
  b=np.isin(src,['Normal bladder mucosae','Bladder mucosae surrounding cancer'])|np.isin(g,[ABERRANT])
  t=np.isin(src,['Primary bladder cancer','Recurrent non-muscle invasive tumor'])
  own=np.array([x=='Normal bladder mucosae' or s==ABERRANT for x,s in zip(src,g)])
  strict=np.array([x=='Normal bladder mucosae' for x in src])
  for mode,i,j in [('mix_surrounding_and_normal',t,b),('normal_only_with_cross_archive_repair',t,own),('drop_inconsistent_GEO_label',t,strict)]:
   result[geo+':'+mode]={'n_tumor':int(np.sum(i)),'n_comparator':int(np.sum(j)),'gene_mean_log2_difference':{k:float(np.mean(y[i])-np.mean(y[j])) for k in sorted(HOME) if (av:=[x[p] for p in ann.get(k,[]) if p in x]) and (y:=np.mean(av,axis=0)).size}}
 return result

def main():
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=Path('geo'));p.add_argument('--download',action='store_true');p.add_argument('--skip-raw',action='store_true');a=p.parse_args()
 needed={k:v for k,v in URL.items() if not (a.skip_raw and ('raw.txt' in k or 'non-normalized' in k))}
 for name,url in needed.items():
  if not (a.cache/name).is_file():
   if not a.download:p.error(f'missing {a.cache/name}')
   a.cache.mkdir(parents=True,exist_ok=True);urllib.request.urlretrieve(url,a.cache/name)
 d={g:matrix(a.cache/(g+'.matrix.gz')) for g in GEO}
 ep={k:ebi(a.cache/k) for k in needed if 'ArrayExpress' in k}
 record={}
 for g,(ids,m,x) in d.items():
  r={'arrays':len(ids),'probe_rows':len(x),'original_source_field':dict(Counter(m['source_name_ch1'][0]))}
  if ABERRANT in ids:
   i=ids.index(ABERRANT)
   for k in ['title','source_name_ch1','organism_ch1','platform_id','data_row_count','data_processing','characteristics_ch1','last_update_date']:
    r['public_GSM340542_'+k]=[col[i] for col in m[k] if col[i]]
  record[g]=r
 ann=srs_probe(a.cache/'GPL6102.annot.gz',set(SRS)|HOME)
 pub={'SRS_printed_AUC_12_36_60':[.665,.665,.613],'Dong_fig7_printed_high_and_low':{'GSE13507':[97,108],'GSE19423':[22,26],'GSE37815':[10,14]},'Dong_accession_eligible_complete_OS':{g:sum(x.get('overall survival','') in ('death','survival') and 'survival month' in x for i in range(len(m[0])) if (x:=map_phen(m[1],i))) for g,m in d.items()},'unpaired_Fisher_p':float(stats.fisher_exact([[10,0],[0,5]]).pvalue),'paired_exact_two_sided_p':float(stats.binomtest(5,5,.5).pvalue),'paired_exact_one_sided_p':float(stats.binomtest(5,5,.5,alternative='greater').pvalue)}
 out={'source_sha256':{k:sha(a.cache/k) for k in needed},'GEO':record,'overlap':subsets(d),'older_EBI_snapshot_for_GSM340542':ep,'publication_return_checks':pub,'SRS':srs_analyses(d,ann),'homeobox_tissue_contrast_sensitivity':contrast(d,ann)}
 if not a.skip_raw:out['illumina_raw_pair']=raw_pair(a.cache,set(d['GSE37815'][0]))
 print(json.dumps(out,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False))

if __name__=='__main__':main()
