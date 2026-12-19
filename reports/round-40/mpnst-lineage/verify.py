#!/usr/bin/env python3
"""Aggregate audit of MPNST tissue labels, survival figures, and original journal tables."""
import argparse,collections,csv,gzip,hashlib,io,json,re,tarfile,urllib.request
from pathlib import Path
from lxml import etree,html
from PIL import Image
import numpy as np
from scipy import ndimage
from scipy.stats import chi2,chi2_contingency,ttest_ind,ttest_rel,wilcoxon,mannwhitneyu
BASE=Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
norm=lambda t:' '.join(t.split())
def xml(b):return etree.fromstring(b,parser=etree.XMLParser(resolve_entities=False,no_network=True))
def cma(b):
 q=html.fromstring(b,parser=html.HTMLParser(encoding='utf-8'))
 s=''.join(q.xpath('//script[contains(text(),"xmlData:")]/text()'))
 m=re.search(r'xmlData:("(?:\\.|[^"\\])*")',s)
 return xml(json.loads(m[1]).encode())
def stable(s,b):
 if s=='yuan-cn.html':return norm(''.join(cma(b).xpath('//abstract[1]//text()'))).encode()
 if s=='yuan-pmc.xml':
  q=xml(b);return '\n'.join(norm(''.join(t.itertext())) for t in q.xpath('//table-wrap|//body//p')).encode()
 return b
def get(cache,s,offline):
 f=cache/s['file']
 if not f.exists():
  if offline:raise FileNotFoundError(f)
  r=urllib.request.Request(s['url'],headers={'User-Agent':'Mozilla/5.0 public-data reproducibility audit'})
  with urllib.request.urlopen(r,timeout=65) as h: by=h.read()
  cache.mkdir(parents=True,exist_ok=True);f.write_bytes(by)
 by=f.read_bytes()
 if sha(by)!=s['sha256'] and (not s.get('content_sha256') or sha(stable(s['file'],by))!=s['content_sha256']):
  raise ValueError('Source digest changed: '+s['file'])
 return by
def matrix(b,wanted=()):
 meta={};y={}
 with gzip.open(io.BytesIO(b),'rt') as f:
  rr=csv.reader(f,delimiter='\t')
  for row in rr:
   if not row:continue
   if row[0]=='!series_matrix_table_begin':break
   if row[0].startswith('!Sample_'):meta.setdefault(row[0],[]).append(row[1:])
  if wanted:
   for row in rr:
    if row and row[0] in wanted:y[row[0]]=[float(v) for v in row[1:]]
 return meta,y
def rfloat(x):return round(float(x),11)
def groups(meta):
 return meta['!Sample_source_name_ch1'][0]
def diffuse_pair(a,b):
 c1=a-b
 d=(a[:,:,0]-a[:,:,1]>80)&(a[:,:,0]-a[:,:,2]>80)
 return d
def lr(a,ticks):
 cut=np.median([q[0] for q in a]);g=[bool(x>cut) for x,e,t in a];O=E=var=0.;s=np.ones(2);steps=[]
 for t in sorted({t for x,e,t in a if e}):
  n=np.array([sum(T>=t and G==c for (x,e,T),G in zip(a,g)) for c in (True,False)],dtype=int)
  d=np.array([sum(T==t and e and G==c for (x,e,T),G in zip(a,g)) for c in (True,False)],dtype=int)
  rr=n.sum();ev=d.sum();O+=d[0];E+=ev*n[0]/rr
  if rr>1:var+=ev*n[0]*n[1]*(rr-ev)/(rr*rr*(rr-1))
  s-=np.divide(s*d,n,out=np.zeros(2),where=n!=0)
  steps.append([t,*[rfloat(x) for x in s]])
 out={'n_high_low':[int(sum(g)),len(g)-int(sum(g))],
      'n_event_high_low':[int(sum((e>0) and G==c for (x,e,t),G in zip(a,g))) for c in (True,False)],
      'two_sided_logrank_p':rfloat(chi2.sf((O-E)**2/var,1)),
      'n_risk_high_low':[[sum(T>=t and G==c for (x,e,T),G in zip(a,g)) for t in ticks] for c in (True,False)],
      'KM_steps':steps}
 out['median_high_low_months']=[next((q[0] for q in steps if q[i]<=0.5),None) for i in (1,2)]
 return out
def cdk(raw):
 p=[]
 with gzip.open(io.BytesIO(raw['GPL2986-annot.gz']),'rt') as f:
  for a in csv.reader(f,delimiter='\t'):
   if len(a)>3 and (a[2] in ('CDK1','CDC2') or '983' in a[3].split('///')):p.append(a[0])
 assert p==['123400']
 h,d=matrix(raw['GSE66743-matrix.gz'],p)
 stat=next(v for v in h['!Sample_characteristics_ch1'] if v[0].startswith('status of disease '))
 n=collections.Counter()
 def cns(horizon,OS):
  x=[]
  for label,status,v in zip(groups(h),stat,d[p[0]]):
   if not label.startswith('malignant'):continue
   if status.endswith('ND'):cat='ND'
   elif status.endswith('Alive'):cat='Alive'
   elif 'Alive with disease' in status:cat='Alive_with_disease'
   elif 'Dead of disease' in status:cat='Dead_of_disease'
   elif 'Dead other cause' in status:cat='Dead_of_other_cause'
   else:raise ValueError('Unknown archived category')
   if horizon==60 and not OS:n[cat]+=1
   if cat=='ND':continue
   if cat=='Alive':x.append((v,0,horizon))
   else:
    t=int(re.findall(r'\d+',status)[-1])
    e=(cat=='Dead_of_disease' or (cat=='Dead_of_other_cause' and OS))
    x.append((v,int(e),t))
  return x
 ticks=list(range(0,121,12))
 rec={('DSS' if not m else 'OS')+f'_alive_at_{t}_months':lr(cns(t,m),ticks) for t in (60,120) for m in (False,True)}
 fig=Image.open(io.BytesIO(raw['cdk-fig2.jpg']))
 assert fig.size==(3853,3388)
 pictured=[[14,10,4,4,4,4,4,4,4,4,4],[15,14,14,13,13,12,12,12,12,12,12]]
 # These integers are the transcribed red/blue labels of the bundled publisher raster.
 assert rec['DSS_alive_at_120_months']['n_risk_high_low']==pictured
 assert rec['DSS_alive_at_60_months']['median_high_low_months']==[19,None]
 assert rec['DSS_alive_at_60_months']['two_sided_logrank_p']==rec['DSS_alive_at_120_months']['two_sided_logrank_p']
 assert dict(n)=={'Alive':16,'Dead_of_disease':11,'Alive_with_disease':1,'Dead_of_other_cause':1,'ND':1}
 out={'GEO_matrix_rows_by_type':dict(collections.Counter(groups(h))),
      'source_5yr_status_counts':dict(n),'GPL2986_single_CDK1_probe':p[0],
      'figure2h_published_p':.009,'figure2h_published_n_risk':pictured,'risk_tick_months':ticks,
      'Section_2_3_print_n_high_low':[16,13], 'Figure_2h_results':rec}
 # Source metadata repeats with both classes.
 m,_=matrix(raw['GSE145064-matrix.gz'])
 ids=m['!Sample_characteristics_ch1'][1]
 gp={k:collections.Counter(x for x,l in zip(ids,groups(m)) if l==k) for k in set(groups(m))}
 assert len(set(ids))==15 and len(set(gp['MPNST'])&set(gp['PNF']))==10
 fd=np.asarray(Image.open(io.BytesIO(raw['cdk-fig3.jpg'])).convert('RGB'),dtype=np.int16)
 assert fd.shape==(2428,3854,3)
 count={}
 for label,bounds,c in [('PNF',[1005,1230,200,544],2),('MPNST',[1245,1450,200,544],0)]:
  x0,x1,y0,y1=bounds; a=fd[y0:y1,x0:x1]
  m=(a[:,:,c]-a[:,:,1]>80)&(a[:,:,c]-a[:,:,2-c]>80)
  er=ndimage.binary_erosion(m,iterations=3)
  z,_=ndimage.label(er)
  size=np.bincount(z.ravel())[1:]
  count[label]={'window_xy':bounds,'colored_marker_components':int(np.count_nonzero(size>=5))}
 assert {k:v['colored_marker_components'] for k,v in count.items()}=={'PNF':21,'MPNST':25}
 out['GSE145064_shared_patient_count']=10
 out['GSE145064_unique_patient_n']=15
 out['GSE145064_patients_in_each_category']={k:len(v) for k,v in gp.items()}
 out['GSE145064_libraries_in_each_category']={k:sum(v.values()) for k,v in gp.items()}
 out['GSE145064_library_counts_per_patient_by_category']={k:dict(collections.Counter(v.values())) for k,v in gp.items()}
 out['Figure3b_color_marker_counts']=count
 return out
def audit_pair(raw):
 h,_=matrix(raw['GSE141438-matrix.gz'])
 by={}
 with tarfile.open(fileobj=io.BytesIO(raw['GSE141438-raw.tar'])) as z:
  for f in z.getmembers():
   with gzip.open(io.BytesIO(z.extractfile(f).read()),'rt') as k:
    rr=[v.strip().split('\t') for v in k]
   cd=[int(v[1]) for v in rr if v[0]=='CDK1'];assert len(cd)==1
   by[f.name.split('_')[0]]=float(np.log2(1+1e6*cd[0]/sum(int(v[1]) for v in rr[4:])))
 p={}
 for t,l,k in zip(h['!Sample_title'][0],groups(h),h['!Sample_geo_accession'][0]):
  if l not in ('Tumor','Adjacent Normal'):continue
  j=re.sub('[NT]','',t.split()[0].split('_')[1]);p.setdefault(j,{})[l]=by[k]
 xs=[p[k]['Tumor'] for k in sorted(p)];ys=[p[k]['Adjacent Normal'] for k in sorted(p)]
 assert len(xs)==len(ys)==7 and all(x>y for x,y in zip(xs,ys))
 types=[k for k,l in zip(h['!Sample_characteristics_ch1'][0],groups(h)) if l=='Adjacent Normal']
 return {'GEO_libraries_by_category':dict(collections.Counter(groups(h))),'distinct_adjacent_tissue_by_label':dict(collections.Counter(types)),'paired_n':len(xs),'more_in_tumor_n':sum(x>y for x,y in zip(xs,ys)),'units':'log2(1+unstranded CPM)','paired_t_p':rfloat(ttest_rel(xs,ys).pvalue),'independent_t_p':rfloat(ttest_ind(xs,ys).pvalue),'paired_Wilcoxon_exact_p':rfloat(wilcoxon(xs,ys,method='exact').pvalue),'Mann_Whitney_exact_p':rfloat(mannwhitneyu(xs,ys,method='exact').pvalue)}
def yuan(raw):
 q=xml(raw['yuan-pmc.xml'])
 tt={t.get('id'):[[norm(''.join(c.itertext())) for c in r] for r in t.xpath('.//tr')] for t in q.xpath('//table-wrap')}
 ct=norm(''.join(cma(raw['yuan-cn.html']).xpath('//abstract[1]//text()')))
 assert all(x in ct for x in ('140例','男性66例','女性74例','56.4%','48.6%','42.9%','49.3%'))
 w=q.xpath('//body//p')
 sign=next(norm(''.join(x.itertext())) for x in w if 'higher tendency' in norm(''.join(x.itertext())))
 assert 'S-100 positive' in sign
 find=lambda i,k:next(a for a in tt[i] if a[0]==k)
 gf=find('T3','GFAP');assert gf==['GFAP','13 (91.9)','8 (8.1)','25 (78.1)','7 (21.9)','0.200']
 mv=next(a for a in tt['T5'] if len(a)>2 and a[1]=='0.236')
 assert mv[:4]==['Positive','0.236','0.081–0.669','0.008*']
 fullsize=[find('T1',k) for k in ('< 5 cm','5–10 cm','> 10 cm')]
 sz=sum(int(r[1]) for r in fullsize)
 assert sz==179
 cand=[k for k in range(160) if abs(100*k/159-20.8)<.05]
 assert cand==[33]
 tfs=next(a for a in tt['T2'] if len(a)>2 and a[1:3]==['140','42.0'])
 md=find('T2','Median Time (months)')
 assert md[3]=='18.2' and md[6]=='57.0' and tfs[-2:]==['54.0','45.0']
 fig3=np.asarray(Image.open(io.BytesIO(raw['yuan-fig3.jpg'])).convert('RGB'),dtype=int)
 assert fig3.shape==(677,650,3)
 roi=fig3[540:623,130:210]; mark=(roi[:,:,0]-roi[:,:,1]>70)&(roi[:,:,0]-roi[:,:,2]>70)
 red_y=540+int(mark.sum(axis=1).argmax())
 assert red_y==585
 return {'English_table_1_size_rows':fullsize,'English_table_1_reported_size_sum':sz,'English_table_1_unique_integer_20_8_percent':cand,
         'English_table_1_AJCC_II':find('T1','II'),'English_table_1_AJCC_II_recalc_percent':round(100*50/159,5),
         'English_table_2_140_TFS_12_24_36_60_month_percent':[42.0,40.0,40.0,34.0],'English_table_2_TFS_print_median':18.2,'KM_upper_bound_same_TFS_median_months':12,
         'English_table_5_S100_TFS_HR_CI_p':mv[1:4],'English_text_S100_direction_is_opposite':True,'Figure3E_positive_curve_plateau_raw_y':red_y,
         'English_table_3_GFAP_print':gf,'English_table_3_GFAP_fraction_recalculated':[rfloat(13/21),rfloat(8/21)],
         'English_table_3_GFAP_Pearson_P':rfloat(chi2_contingency([[13,8],[25,7]],correction=False).pvalue),
         'English_140_3yr_5yr_OS':[54.0,45.0],'Chinese_140_3yr_5yr_OS':[56.4,48.6],'Bilingual_140_Male_Female':[66,74]}
def main(raw):
 b=json.loads(raw['kolberg-bioc.json'])
 txt=' '.join(p['text'] for a in b for d in a['documents'] for p in d['passages'] if 'text' in p)
 assert '125 (±6) months' in txt and 'disease-specific survival' in txt.casefold().replace('‐','-')
 return {'Liu_2024_CDK1':cdk(raw),'Paired_control_GSE141438':audit_pair(raw),'Yuan_2017_bilingual':yuan(raw),
         'Kolberg_2015_original_gene_expression_followup_sample_n':29,'Kolberg_2015_original_median_followup_months':125}
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=BASE/'cache');p.add_argument('--offline',action='store_true');p.add_argument('--out',type=Path)
 a=p.parse_args(); spec=json.loads((BASE/'sources.json').read_text())['inputs']
 out=json.dumps(main({s['file']:get(a.cache,s,a.offline) for s in spec}),ensure_ascii=False,sort_keys=True,indent=2)+'\n'
 if a.out:a.out.write_text(out)
 else:print(out,end='')
