#!/usr/bin/env python3
"""Reproduce the CRC accession linkage and the hLife Fig. 2A sensitivity analysis.

Requirements: Python 3.10+, NumPy and SciPy. Public files are downloaded on demand.
python verify.py --raw --publications
python verify.py --crosswalk > sample-crosswalk.csv
python verify.py --rank-only
The C-index source values come from figure2a-cindex.csv, the 63-row transcription
of the publisher's high-resolution image. Printed values, not patient predictions.
The raw option downloads six complete publicly deposited compressed CEL files.
"""
import argparse
import concurrent.futures as cf
import csv, gzip, io, json, hashlib, time, urllib.request as u
from decimal import Decimal
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
def get(url, tries=3):
 for j in range(tries):
  try:
   with u.urlopen(u.Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=22) as r:return r.read()
  except Exception:
   if j==tries-1:raise
   time.sleep(.4*j)

def sha(b):return hashlib.sha256(b).hexdigest()
def url(a):
 n=a.split('-')[0]
 return f'https://ftp.ncbi.nlm.nih.gov/geo/series/{n[:-3]}nnn/{n}/matrix/{a}_series_matrix.txt.gz'
def full_mat(a, read=True):
 raw=get(url(a)); rows={}; keys=[]; data=[]
 for r in csv.reader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(raw)),encoding='utf-8',errors='replace'),delimiter='\t'):
  if not r:continue
  k=r[0]
  if k=='!series_matrix_table_end' or (k=='!series_matrix_table_begin' and not read):break
  if k.startswith(('!Sample_','!Series_')): rows.setdefault(k,[]).append(r[1:])
  elif k and (not k.startswith('!') and k!='ID_REF'):
   keys.append(k);data.append(r[1:])
 return rows,keys,data,sha(raw)
def unpack(m):
 k,ks,ds,sh=m; g=k['!Sample_geo_accession'][0]
 ch={}
 for rr in k.get('!Sample_characteristics_ch1',[]):
  parts=[z.split(':',1) if ':' in z else ('',z) for z in rr]
  for i,(key,v) in enumerate(parts):
   if key: ch.setdefault(key.lower(),{}).update({g[i]:v.strip()})
 return dict(gsms=g,ch=ch,fields=k,probes=ks,ds=ds,sha=sh)

ALIASES={'moffitt':'GSE17536','vanderbilt':'GSE17537','parent_human':'GSE17538-GPL570',
         'parent_mouse':'GSE17538-GPL1261','repeat':'GSE29621','separate_GSE16125':'GSE16125-GPL5175'}
OS_T='overall survival follow-up time'
OS_E='overall_event (death from any cause)'
REPORT_N={'GSE16125':32,'GSE17536':172,'GSE17537':55,'GSE17538':227,'GSE29621':65,'GSE39582':528}
FIG={
 'hlife_figure2_publisher_hi': ('https://ars.els-cdn.com/content/image/1-s2.0-S2949928325000100-gr2_lrg.jpg','1ce0611890e9e3c260a00a38445626aae28f381b52100732b62aa3d9ef13eb18'),
 'hlife_xml': ('https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC13681501.1/PMC13681501.1.xml','153331def9304eac4c816b5423f260b32e550e72c98bd4abb3dfb10aac5a565f'),
 'justc_version_of_record_pdf': ('https://justc.ustc.edu.cn/en/article/pdf/preview/10.52396/JUSTC-2022-0185.pdf','8441b2162aefd1ab5e6f7fb9a732875d3bdba8c49a92536c8d16d63b7c0e9792'),
}
RAW=[["GSM734111","GSM437213","5da6556186d4f9825aa850b8f794bd82454bfa85cd27021268a2d6f9a1332b0d"],["GSM734143","GSM437126","9e6701ffc6441067048ec0af3e4c26b73985fff5cc0229862772c01dfb1ef230"],["GSM734175","GSM437176","50dd5c40a09b4767a3dfe3c1efe434977b792766bd25e74ee7c77ce4b8fb4a4b"]]

def verify_figure_bytes():
 def one(it):
  name,(url,expected)=it
  raw=get(url);digest=sha(raw)
  assert digest==expected,(name,digest)
  return name,dict(bytes=len(raw),sha256=digest,url=url)
 with cf.ThreadPoolExecutor(4) as p:return dict(p.map(one,FIG.items()))

def sampleurl(g):
 return f'https://ftp.ncbi.nlm.nih.gov/geo/samples/{g[:-3]}nnn/{g}/suppl/{g}.CEL.gz'

def raw_entry(k):
 l,r,expected=k
 src=[get(sampleurl(j)) for j in (l,r)]
 dat=[gzip.decompress(q) for q in src]
 assert dat[0]==dat[1] and sha(dat[0])==expected
 return dict(gse29621=l,gse17536=r,urls=[sampleurl(k) for k in (l,r)],
             compressed_bytes=list(map(len,src)),compressed_sha256=list(map(sha,src)),
             raw_bytes=len(dat[0]),raw_sha256=expected,raw_bytes_equal=True)

def positive(x):
 try:return float(x)>0
 except (ValueError,TypeError):return False

def eligible(z,t,e,events):
 keys=z['ch']
 return {g for g in z['gsms'] if positive(keys.get(t,{}).get(g)) and keys.get(e,{}).get(g,'').lower() in events}

def scientific():
 with cf.ThreadPoolExecutor(7) as p:
  jobs={k:p.submit(full_mat,val,k in ('moffitt','vanderbilt','parent_human','repeat')) for k,val in ALIASES.items()}
  data={k:unpack(t.result()) for k,t in jobs.items()}
 m,v,h,x,r,s=(data[k] for k in ALIASES)
 mset,vset,hset,xset,rset,sset=map(lambda a:set(a['gsms']),(m,v,h,x,r,s))
 assert len(mset)==177 and len(vset)==55 and len(hset)==238 and len(xset)==6
 assert not(mset&vset) and not(xset&hset) and (mset|vset)<=hset
 extra=sorted(hset-(mset|vset))
 assert len(extra)==6 and set(extra)==set(h['ch']['adenoma type'])
 eligible_m=eligible(m,OS_T,OS_E,{'no death','death'})
 eligible_v=eligible(v,OS_T,OS_E,{'no death','death'})
 eligible_h=eligible(h,OS_T,OS_E,{'no death','death'})
 assert eligible_m==mset and eligible_v==vset and eligible_h==(mset|vset)
 eligible_r=eligible(r,'overall survival (os)','os event',{'alive','dead'})
 eligible_s=eligible(s,'survival','status',{'0','1'})
 assert len(eligible_r)==65 and len(eligible_s)==32
 explicit=r['ch']['corresponding to gse17536']
 rr={g:k for g,k in explicit.items() if k in mset}
 assert len(rr)==len(set(rr.values()))==63 and len(rset)==65 and not(rset&mset)
 assert sorted(set(explicit)-set(rr))==['GSM734128','GSM734148']
 assert all(explicit[k]=='NA' for k in set(explicit)-set(rr))
 for rkey,mkey,normalize in [
     ('overall survival (os)',OS_T,Decimal),
     ('os event',OS_E,lambda z:{'alive':'no death','dead':'death'}.get(z.lower(),z.lower())),
     ('ajcc staging','ajcc_stage',lambda z:z.lower().removeprefix('stage ')),
     ('gender','gender',lambda z:z.lower()),
 ]:
  assert all(normalize(r['ch'][rkey][i])==normalize(m['ch'][mkey][j]) for i,j in rr.items())
 # After aligning both feature IDs and accession or explicit crosswalk, compare cells.
 probe=sorted(set(m['probes']))
 assert len(probe)==54675 and all(set(data[k]['probes'])==set(probe) for k in ('vanderbilt','parent_human','repeat'))
 ordered={}; ix={}
 for a,z in [('m',m),('v',v),('h',h),('r',r)]:
  ix[a]={g:i for i,g in enumerate(z['gsms'])}
  zz={p:i for i,p in enumerate(z['probes'])}
  ordered[a]=np.asarray([z['ds'][zz[p]] for p in probe],dtype=np.float64).T
 mh=np.asarray([ordered['h'][ix['h'][j]] for j in m['gsms']])
 vh=np.asarray([ordered['h'][ix['h'][j]] for j in v['gsms']])
 assert np.array_equal(ordered['m'],mh) and np.array_equal(ordered['v'],vh)
 def norm(x):
  z=x-np.mean(x,axis=1)[:,None]
  return z/np.linalg.norm(z,axis=1)[:,None]
 pearson=norm(ordered['m'])@norm(ordered['r']).T
 same=[]; differing=[]; closest=0; rows=[]
 for a,jj in [('GSE17536',m['gsms']),('GSE17537',v['gsms'])]:
  rows.extend([a,j,'GSE17538-GPL570',j,'identical_GSM_and_all_processed_numeric_values',54675,'',1] for j in jj)
 for i,j in sorted(rr.items()):
  indd=ix['r'][i];jnd=ix['m'][j]
  val=float(pearson[jnd,indd])
  same.append(val);differing.append(float(np.max(np.delete(pearson[:,indd],jnd))))
  closest+=int(pearson[:,indd].argmax()==jnd and pearson[jnd,:].argmax()==indd)
  samevals=int(np.sum(ordered['m'][jnd]==ordered['r'][indd]))
  rows.append(['GSE29621',i,'GSE17536',j,'explicit_source_ID_with_identical_OS_stage_sex',samevals,format(val,'.12f'),1])
 assert closest==63 and min(same)>max(differing)
 for j in sorted(rset-set(rr)):
  rows.append(['GSE29621',j,'GSE17536','','source_correspondence_NA','','',''])
 for j in extra:
  rows.append(['GSE17538-GPL570',j,'','','additional_human_adenoma_without_public_OS_fields','','',0])
 for j in sorted(xset):
  rows.append(['GSE17538-GPL1261',j,'','','mouse_GPL1261_without_human_OS_fields','','',0])
 counts={k:sum(z['ch'][OS_E][g]=='death' for g in gg) for k,z,gg in [('moffitt',m,eligible_m),('vanderbilt',v,eligible_v),('parent',h,eligible_h)]}
 nn_core=REPORT_N['GSE17536']+REPORT_N['GSE17537']+REPORT_N['GSE17538']+REPORT_N['GSE29621']
 max_core=len(eligible_h)+(len(rset)-len(rr))
 nn=sum(REPORT_N.values())
 return {
  'matrices':{ALIASES[k]:dict(url=url(ALIASES[k]),compressed_sha256=z['sha'],n_geo_columns=len(z['gsms']),probe_rows_read=len(z['probes'])) for k,z in data.items()},
  'GSE17538_structure':{
   'all_platforms':len(hset)+len(xset),'human_GPL570':len(hset),'mouse_GPL1261':len(xset),
   'human_carcinoma_with_OS':len(eligible_h),'human_adenomas_without_OS':len(extra),
   'GSE17536_CRC':len(mset),'GSE17537_CRC':len(vset),'pairwise_same_GSM_Moffitt_Vanderbilt':len(mset&vset),
   'same_GSM_and_entire_profiles_in_parent':len(mset|vset),
   'probe_values_each':len(probe),'total_identical_processed_values':len(probe)*len(mset|vset),
   'public_OS_events':counts,
  },
  'GSE29621_linkage':{
   'registered_rows':len(rset),'explicit_1to1_links_in_GSE17536':len(rr),'no_public_link_label_NA':len(rset)-len(rr),
   'GSM_intersection_GSE17536':len(rset&mset),'shared_OS_time_death_stage_sex':len(rr),
   'mutual_nearest_full_probe_profiles':closest,'Pearson_matched_min_max':[min(same),max(same)],
   'Pearson_max_nonmatched_in_linked_63_column_screen':max(differing),
  },
  'hLife_validation_source_bounds':{
   'reported_n_by_label':REPORT_N,'reported_all_six_rows':nn,'reported_family_four_rows':nn_core,
   'family_unique_upper_bound_using_public_OS_fields':max_core,
   'family_repeated_row_lower_bound_using_public_OS_fields':nn_core-max_core,
   'all_six_unique_upper_bound_using_public_OS_fields':nn-nn_core+max_core,
   'all_six_conservative_unique_upper_even_if_human_adenomas_counted':nn-nn_core+max_core+len(extra),
   'count_GSE29621_matching_Moffitt_after_at_most_5_published_exclusions_lower_bound':len(rr)-(len(mset)-REPORT_N['GSE17536']),
   'parent_and_merged_child_final_absent_actual_rosters_analytic_intersection_lower_bound':REPORT_N['GSE17538']+REPORT_N['GSE17536']+REPORT_N['GSE17537']-len(eligible_h),
   'source_valid_records_under_reported_positive_OS_for_GSE16125':len(eligible_s),
  },
  'JUSTC_figure_1c':{
   'figure_group_counts':[219,196],'figure_n':415,'figure_logrank_P':0.0472,
   'methods_GSE17538_n_including_mouse':244,'human_concatenation_equals_figure_n':len(mset)+len(hset),
   'max_concatenated_rows_with_GEO_OS_fields':len(eligible_m)+len(eligible_h),
   'difference_figure_vs_source_OS_ceiling':415-len(eligible_m)-len(eligible_h),
   'naive_source_rows_deaths_if_all_carcinomas_concatenated':counts['moffitt']+counts['parent'],
   'unique_source_deaths':counts['parent'],
   'figure_2h_TCGA_source_text_P':0.00024,'figure_2h_TCGA_figure_and_caption_P':0.0007,
  }
 },rows

def ranking(f):
 rows=list(csv.DictReader(f))
 cols=['TCGA','GSE16125','GSE17536','GSE17537','GSE17538','GSE29621','GSE39582']
 assert len(rows)==63 and [int(z['figure_row']) for z in rows]==list(range(1,64))
 score=[[int(Decimal(row[k])*10000) for k in (cols+['printed_green_score'])] for row in rows]
 schemes={'printed_green':[7],'all_seven_including_TCGA':list(range(7)),'six_external_only':list(range(1,7)),
          'three_external_retaining_human_parent':[1,4,6],'four_external_retaining_two_cancer_children':[1,2,3,6],
          'two_external_excluding_whole_family':[1,6],
          'four_with_TCGA_and_parent':[0,1,4,6],'five_with_TCGA_and_two_children':[0,1,2,3,6]}
 r={}
 for s,cc in schemes.items():
  a=[sum(row[j] for j in cc) for row in score]
  order=sorted(range(len(a)),key=lambda k:(-a[k],k))
  scale=10000*len(cc)
  top=max(a)
  def entry(i):
   return dict(figure_row=i+1,model=rows[i]['model'],C=a[i]/scale,competition_rank=1+sum(k>a[i] for k in a))
  r[s]=dict(top_models=[entry(i) for i in order if a[i]==top],first_published_model=entry(0),last_published_model=entry(62))
  if s!='printed_green':
   dif=[abs(Decimal(a0)/(len(cc)*10000)-Decimal(z[7])/10000) for a0,z in zip(a,score)]
   r[s]['rows_outside_four_decimal_both_sides_error']=sum(d>Decimal('0.0001') for d in dif)
 num=np.asarray(score,dtype=float)/10000
 for lab,s in [('fixed_nonnegative_seven',range(7)),('fixed_nonnegative_six_external',range(1,7))]:
  V=num[:,list(s)]; target=num[:,7]; ones=np.ones((len(V),1));n=V.shape[1]
  lp=linprog([0]*n+[1],A_ub=np.block([[V,-ones],[-V,-ones]]),b_ub=np.hstack((target,-target)),A_eq=[[1]*n+[0]],b_eq=[1],bounds=[(0,None)]*(n+1),method='highs')
  assert lp.success
  r[lab]=dict(best_max_abs_error=float(lp.x[-1]),weights_at_minimax=lp.x[:-1].tolist(),
              reading_rounding_both_sides_bound=0.0001)
 r['input_named_scores']={rows[i]['model']:{k:score[i][c]/10000 for c,k in enumerate(cols+['printed_green_score'])} for i in (0,11,62)}
 return r

if __name__=='__main__':
 import sys
 p=argparse.ArgumentParser()
 p.add_argument('--crosswalk',action='store_true')
 p.add_argument('--rank-only',action='store_true')
 p.add_argument('--raw',action='store_true')
 p.add_argument('--publications',action='store_true')
 p.add_argument('--cindex',type=str,default=str(Path(__file__).with_name('figure2a-cindex.csv')))
 a=p.parse_args()
 if not a.crosswalk:
  with open(a.cindex,encoding='utf-8',newline='') as tab:
   rank=ranking(tab)
 if a.rank_only:
  print(json.dumps(rank,indent=2,allow_nan=False));sys.exit()
 d,c=scientific()
 if a.crosswalk:
  out=csv.writer(sys.stdout,lineterminator='\n')
  out.writerow(['source_series','public_source_GSM','linked_series','public_linked_GSM','record_relation','identical_numeric_probe_values','Pearson_for_different_deposit','has_public_source_OS'])
  out.writerows(c)
 else:
  d['hLife_figure2a_ranking']=rank
  if a.raw:
   with cf.ThreadPoolExecutor(3) as q:d['fully_decoded_CEL_checks']=list(q.map(raw_entry,RAW))
  if a.publications:d['publication_hashes_verified']=verify_figure_bytes()
  print(json.dumps(d,indent=2,allow_nan=False))
