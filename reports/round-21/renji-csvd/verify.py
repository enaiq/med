#!/usr/bin/env python3
"""Reproduce the cohort-sourcing and table arithmetic from public primary records."""
import argparse, hashlib, json, math, re, subprocess, unicodedata
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import xml.etree.ElementTree as ET
import fitz
import numpy as np
from scipy import stats

def norm(s):
 return ' '.join(unicodedata.normalize('NFKC',s).replace('\u2212','-').replace('\u2013','-').split())

def tx(node):
 return norm(''.join(node.itertext()))

def fetch(args, pair):
 n,url=pair;p=args.cache/n
 if not p.is_file():
  if args.offline:raise FileNotFoundError(p)
  q=p.with_suffix(p.suffix+'.partial')
  subprocess.run(['curl','-fLsS','--retry','2','--max-time','120','-A','Mozilla/5.0','-o',str(q),url],check=True)
  q.replace(p)
 b=p.read_bytes()
 return n,dict(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())

def registry(p):
 x=json.loads(p.read_text())['protocolSection']
 a=x['identificationModule'];b=x['statusModule']
 out={'id':a['nctId'],'brief_title':a['briefTitle'],
      'official_title':a.get('officialTitle'),'sponsor':x['sponsorCollaboratorsModule']['leadSponsor']['name'],
      'study_type':x['designModule']['studyType'],'enrollment':x['designModule']['enrollmentInfo'],
      'first_submission':b['studyFirstSubmitDate'],'first_public':b['studyFirstPostDateStruct'],
      'start':b['startDateStruct'],'last_update_posted':b['lastUpdatePostDateStruct'],
      'listed_sites':[{k:v[k] for k in ('facility','city','country')} for v in x['contactsLocationsModule']['locations']]}
 return out

def extract_tables(root):
 out={}
 for t in root.findall('.//table-wrap'):
  label=t.findtext('label','')
  out[label]=[[tx(c) for c in row] for row in t.findall('.//tr')]
 return out

def n(row):
 return int(re.search(r'(\d+)(?:,\d+)?',row).group(1))

def percent(row):
 s=re.search(r'\((\d+(?:\.\d+)?)\)',row)[1]
 return float(s), 0.5*10**(-len(s.partition('.')[2]))

def count_risk(rows):
 return {r[0]:r[1:] for r in rows[1:] if r[0] in ['Male','Hypertension','Diabetes','Hypercholesterolemia','Current smoking','Current drinking']}

def categorical(Ta,Tb,T2):
 n1=[n(c.split('=')[-1]) for c in Ta[0][1:4]]
 bins=np.array([n(c.split('=')[-1]) for c in Tb[0][1:4]])
 assert n1==[157,62,95] and sum(bins)==n1[0]
 A=count_risk(Ta);B=count_risk(Tb)
 out={}
 for k,r in A.items():
  tot,a,b=map(n,r[:3]); cells=[n(s) for s in B[k][:3]]
  t=np.array([a,b]);u=np.array(n1[1:])-t
  tab=np.column_stack([t,u])
  p1=stats.chi2_contingency(tab,correction=False).pvalue
  p2=stats.chi2_contingency(tab,correction=True).pvalue
  f=stats.fisher_exact(tab).pvalue
  den_candidates=[]
  for j in range(a,n1[1]+1):
   for l in range(b,n1[2]+1):
    if any(abs(100*count/den-value)>tol+1e-10 for count,den,base in [(tot,j+l,r[0]),(a,j,r[1]),(b,l,r[2])]
           for value,tol in [percent(base)]):continue
    d=stats.fisher_exact([[a,j-a],[b,l-b]]).pvalue
    den_candidates.append({'group_denominators_from_unweighted_display_percentages':[j,l],
                           'fisher_two_sided_P':float(d)})
  x=np.repeat(np.arange(3),bins)
  y=np.concatenate([np.r_[np.ones(v),np.zeros(z-v)] for v,z in zip(cells,bins)])
  score=float((len(x)-1)*np.corrcoef(x,y)[0,1]**2)
  trend=float(stats.chi2.sf(score,1))
  p3=stats.chi2_contingency(np.column_stack([cells,bins-np.array(cells)]),correction=False).pvalue
  out[k]={'Table1_printed_text':r,'Table1_total':tot,'Table1_group_positives':[a,b],
   'Table1_nominal_n_P':{'Pearson':float(p1),'Yates':float(p2),'Fisher':float(f)},
   'Table1_percent_consistent_denominator_sensitivity':den_candidates,
   'Table3_printed_text':B[k],'Table3_group_denominators':bins.tolist(),
   'Table3_group_positives':cells,'Table3_total':sum(cells),'difference_Table1_minus_Table3':tot-sum(cells),
   'Table3_fitted_linear_by_linear_association_P':trend,'Table3_omnibus_P_as_alternative':float(p3),
   'Table3_printed_P_matches_trend_to_3_decimals':f'{trend:.3f}'==B[k][-1]}
 s=np.array([[n(z) for z in r[1:4]] for r in T2[1:5]])
 assert s.shape==(4,3)
 zscore=next(row for row in Ta if row[0]=='0')
 return dict(variables=out,Table2_IMRI_4_marker_counts_sum_by_categorical_score=s.sum(0).tolist(),
             Table2_score_times_column_n=[n(c.split('=')[-1])*j for j,c in enumerate(T2[0][1:4],1)],
             Table1_zero_SVD_score={'observed_print':zscore[1],'expected_all_percent':100*n(zscore[1])/n1[0],
                                    'NCI_print':zscore[2]})

def number_range(x):
 x=x.replace('o.','0.')
 z=float(x)
 d=0.5*10**(-len(x.partition('.')[2]))
 return z-d,z+d

def moment(s):
 s=s.replace('o.','0.')
 m,t=s.split(' + ')
 return float(m),float(t),number_range(m),number_range(t)

def bounds(observations,a,b):
 g1,g2=observations
 A,B=g1[2],g2[2]
 lo,hi=max(0,A[0]-B[1],B[0]-A[1]),max(abs(A[0]-B[1]),abs(A[1]-B[0]))
 return [[(a*A[i]+b*B[i])/(a+b) for i in (0,1)],
         [math.sqrt(((a-1)*g1[3][i]**2+(b-1)*g2[3][i]**2+a*b/(a+b)*d**2)/(a+b-1))
          for i,d in enumerate((lo,hi))]]

def moments_table(T):
 N1,N2=62,95
 out={}
 for r in T:
  if r[0] not in ['Age, years','Education, years','Mean MTA score','MMSE','overall cognition','executive','memory','language']:continue
  all_,a,b=map(moment,r[1:4])
  m=(a[0]*N1+b[0]*N2)/(N1+N2)
  sx=math.sqrt(((N1-1)*a[1]**2+(N2-1)*b[1]**2+N1*(a[0]-m)**2+N2*(b[0]-m)**2)/(N1+N2-1))
  interv=bounds([a,b],N1,N2)
  out[r[0]]=dict(printed=r[1:5],pooled_mean=m,pooled_sample_SD=sx,pooled_range_with_print_rounding=interv,
      aggregate_range_in_print=[all_[2],all_[3]],
      pools_and_printed_intersect=[not(U<x or L>y) for (L,U),(x,y) in zip(interv,[all_[2],all_[3]])],
      Welch_two_sample_P=float(stats.ttest_ind_from_stats(a[0],a[1],N1,b[0],b[1],N2,equal_var=False).pvalue),
      pooled_two_sample_P=float(stats.ttest_ind_from_stats(a[0],a[1],N1,b[0],b[1],N2,equal_var=True).pvalue))
  if r[0]=='executive':
   feasible=[]
   for i in range(1,N1+1):
    for j in range(1,N2+1):
     lo=(i*a[2][0]+j*b[2][0])/(i+j);hi=(i*a[2][1]+j*b[2][1])/(i+j)
     if lo<=all_[2][1] and hi>=all_[2][0]:feasible.append((i,j))
   out[r[0]]['max_VCI_n_compatible_if_only_missing_values_and_unweighted_aggregation']=max(j for i,j in feasible)
 return out

def interval_check(root,T5):
 # Results/paragraph vs paper Table 5, model 1, visuospatial row.
 rp=next(tx(p) for p in root.findall('.//p') if '-0.506 to 0.086' in tx(p))
 a=re.search(r'visuospatial domain \(B = (-?[\d.]+), 95%CI = (-?[\d.]+) to (-?[\d.]+), p = ([\d.]+)\)',rp)
 assert a
 row=next(r for r in T5 if r[0]=='visuospatial' and '95%CI' in r[1])
 x=list(map(float,re.findall(r'-?\d+\.\d+',row[-2])))
 assert len(x)==3
 return dict(Results_coefficient_lower_upper_P=list(map(float,a.groups())),Table5_model1_estimate_lower_upper=x,
             Table5_interval_center=(x[1]+x[2])/2,Results_interval_center=sum(map(float,a.groups()[1:3]))/2)

def mta_ranged_bound(root,T1):
 p=next(tx(p) for p in root.findall('.//p') if 'mean 0.56, range 0.00' in tx(p))
 m=re.search(r'mean ([\d.]+), range ([\d.]+)\s*-\s*([\d.]+)',p)
 mean,lo,hi=map(float,m.groups())
 n=157
 raw=next(r for r in T1 if r[0]=='Mean MTA score')
 printed,*subgr=map(moment,raw[1:4])
 qlo,qhi=number_range(m[1])
 def upper(mu):return math.sqrt(n/(n-1)*(mu-lo)*(hi-mu))
 optimal_mean=min(max((lo+hi)/2, qlo),qhi)
 return dict(PDF_discussion_mean=mean,PDF_discussion_observed_range=[lo,hi],
    Table1_all_printed_sample_SD=printed[1],n_if_same_analysis_population=n,
    sample_SD_upper_bound_if_range_and_mean_apply=upper(mean),
    sample_SD_upper_bound_with_mean_rounding=upper(optimal_mean),
    aggregate_SD_interval_from_subgroups=bounds(subgr,62,95)[1],
    using_same_range_assumption=True)

def cohorts(args):
 S=args.cache
 docs={c:ET.parse(S/(c+'-xml.xml')).getroot() for c in ('Renji-SVN','Du-Net','Zhi-load')}
 texts={}
 for k,t in docs.items():
  no='03544801' if k=='Renji-SVN' else '01334749'
  rel=next(p for p in t.findall('.//p') if no in tx(p) and 'Renji' in tx(p))
  sec=next((sec for sec in t.findall('.//sec') if rel in list(sec)),None)
  texts[k]={'DOI':next(art.text for art in t.findall('.//article-id') if art.get('pub-id-type')=='doi'),
            'section':tx(sec.find('title')) if sec is not None else None,'metadata_nct':'NCT'+no,
            'pmc_paragraph_section_confirmed':True}
 for name in ('Du-Net','Zhi-load','Zhi-load-publisher','Xu-SVN','Georgakis-DEMDAS'):
  p=fitz.open(S/(name+'.pdf'))
  full=[norm(x.get_text()) for x in p]
  o={'document_pages':len(p)}
  for label,pattern in [('Germany_nct','NCT01334749'),('Renji_nct','03544801'),('Table_1','Table 1.'),('Table_2','Table 2.'),
  ('Table_3','Table 3.'),('Table_5','Table 5.'),('Results_CI_positive_upper','0.506 to 0.086'),('Table5_CI_negative_upper','-0.506, -0.086'),('Discussion_MTA_range','range 0.00 - 1.00')]:
   w=[z for z,q in enumerate(full,1) if pattern in q]
   if w:o[label+'_holds_pdf_pages']=w
  if name=='Georgakis-DEMDAS':
   q=' '.join(full)
   o['independent_German_article_nct_scope']={'German_trial_NCT01334749_present':'NCT01334749' in q,
          'first_136_confirmed':'136 patients' in q,'later_600_confirmed':'600 patients' in q,
          'has_stated_666_primary_analysis':'666' in q}
  texts[name+'_pdf_anchors']=o
 return docs,texts

def main():
 p=argparse.ArgumentParser()
 p.add_argument('--cache',type=Path,default=Path('source-cache'))
 p.add_argument('--output',type=Path,default=Path('reproduced.json'))
 p.add_argument('--offline',action='store_true')
 args=p.parse_args();args.cache.mkdir(parents=True,exist_ok=True)
 U=json.loads(Path(__file__).with_name('sources.json').read_text())
 with ThreadPoolExecutor(4) as e:
  H=dict(e.map(lambda v:fetch(args,v),U.items()))
 D,fl=cohorts(args)
 R={'Renji':registry(args.cache/'NCT03544801.json'),'German_DEDEMAS':registry(args.cache/'NCT01334749.json')}
 assert {x['country'] for x in R['Renji']['listed_sites']}=={'China'}
 assert {x['country'] for x in R['German_DEDEMAS']['listed_sites']}=={'Germany'}
 A=extract_tables(D['Zhi-load'])
 report={'source_hashes':H,'journal_claims_and_native_PDF_locators':fl,'registry':R,
    'published_pdf_matches_PMC_bytewise':H['Zhi-load-publisher.pdf']['sha256']==H['Zhi-load.pdf']['sha256'],
    'Aging_exposure_counts_and_test_controls':categorical(A['Table 1'],A['Table 3'],A['Table 2']),
    'Aging_ordinary_pooling_when_62_and_95_apply':moments_table(A['Table 1']),
    'Aging_sign_disagreement':interval_check(D['Zhi-load'],A['Table 5']),
    'Aging_MTA_range_and_dispersion':mta_ranged_bound(D['Zhi-load'],A['Table 1'])}
 args.output.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')

if __name__=='__main__':main()
