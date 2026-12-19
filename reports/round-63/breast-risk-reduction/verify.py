#!/usr/bin/env python3
"""Reproduce the published numerical comparisons, optionally rechecking source bytes."""
from pathlib import Path
from xml.etree import ElementTree as ET
import argparse, hashlib, html, json, math, re, subprocess, unicodedata

HERE=Path(__file__).resolve().parent
load=lambda fn:json.loads((HERE/fn).read_text())
s=load('source-values.json')
def fmt(x):return round(x,9)
def gm(h,w):return math.exp(sum(z*math.log(q) for q,z in zip(h,w))/sum(w))
def fmtlist(x):return [fmt(v) for v in x]
z=1.959963984540054
map3=s['map3']
tot=[sum(a) for a in zip(map3['table2']['ER+'][0],map3['table2']['ER-'][0])]
assert tot==map3['table2']['all_invasive'][0] and sum(map3['randomized'])==4560
def risk_rows(rows):
 out={}
 for k,(es,rr,lo,hi,p) in rows.items():
  use_n=map3['randomized'] if k!='invasive_plus_DCiS' else [
   n-d for n,d in zip(map3['randomized'],map3['prior_DCIS_in_each_randomized_arm'])]
  out[k]={'events':es,'HR':rr,'CI':[lo,hi],'p_print':p,
          'relative_reduction_pct_1_minus_HR':fmtlist([100*(1-rr),100*(1-hi),100*(1-lo)]),
          'crude_case_fractions_n':use_n,'crude_case_fractions_pct':fmtlist([100*a/b for a,b in zip(es,use_n)]),
          'crude_risk_ratio':fmt((es[0]/use_n[0])/(es[1]/use_n[1]))}
 return out
f=s['wei']['figure2']
h,lo,hi,w=[list(v) for v in zip(*(i[2:] for i in f))]
se=[math.log(b/a)/(2*z) for a,b in zip(lo,hi)]
wv=[1/x**2 for x in se]
pooled=gm(h,wv);sp=1/math.sqrt(sum(wv))
ckb0=[h[-1],lo[-1],hi[-1]];cp=s['wei']['printed_pooled']
assert sum(s['wei']['CKB_frequency_n'])==300852
assert sum(s['wei']['CKB_frequency_cases'])==sum(s['wei']['CKB_quartile_cases'])==2289
assert sum(s['wei']['CKB_frequency_py'])==sum(s['wei']['CKB_quartile_py'])
allp=sum(s['wei']['CKB_frequency_py'])
assert sum(s['tam01']['histology_percentages_2019'])==100
t=s['p1_ah']
res={
 'map3':{
  'risk_rows':risk_rows(map3['table2']),
  'caca_editions':map3['caca_editions'],
  'risk_reduction_comparisons_pct':{'all_invasive':65,'ER_positive_endpoint':73,'difference_pp':8},
  'ER_positive_events_share':fmt(sum(map3['table2']['ER+'][0])/sum(tot)),
  'annual_absolute_rate_difference_pp':{k:fmt(v[1]-v[0]) for k,v in map3['annual_incidence_pct'].items()},
  'secondary_same_HR_CI_different_printed_p':map3['secondary_p'],
  'registered_results_match_primary':map3['registered_expected']
 },
 'wei_CKB':{
  'separate_CKB_and_pooled_HR_CI':[ckb0,cp],
  'figure2_nine_display_weights_sum_pct':fmt(sum(w)),
  'weighted_geo_HR_from_rounded_plot_rows':fmt(gm(h,w)),
  'inverse_variance_from_rounded_CIs_HR_CI':fmtlist([pooled,math.exp(math.log(pooled)-z*sp),math.exp(math.log(pooled)+z*sp)]),
  'without_CKB_using_figure_display_weights':fmt(gm(h[:-1],w[:-1])),
  'same_exposure_unit_relative_reduction_pct_CKB_vs_pooled':[
   fmtlist([100*(1-x[0]),100*(1-x[2]),100*(1-x[1])]) for x in [ckb0,cp]],
  'figure_rows_CKB_weight_and_non_CKB_weight':[w[-1],fmt(sum(w[:-1]))],
  'CKB_10_areas_participants':sum(s['wei']['CKB_frequency_n']),
  'cohort_case_total_cases':sum(s['wei']['CKB_frequency_cases']),
  'cohort_total_py':allp,'cohort_crude_per_100000py':fmt(1e5*2289/allp),
  'nine_cohort_participants_and_cases':s['wei']['meta_totals'],
  'other_eight_cohorts_total_aggregate_difference':[s['wei']['meta_totals'][0]-300852,s['wei']['meta_totals'][1]-2289],
 },
 'high_risk_scope':{
  'tam01_share_preexisting_DCIS':fmt(s['tam01']['histology_percentages_2019'][2]/100),
  'tam01_2019_randomized_event_split':s['tam01']['events_2019'],
  'tam01_2023_randomized_event_split':s['tam01']['events_2023'],
  'p1_and_ibis1_atypia':{'P1_initial_pct':t['P1_initial_reduction_pct'],'IBIS1_AH_HR_CI':t['IBIS1_HR_CI'],'IBIS1_AH_N_event_matrix':t['IBIS1_table_counts']},
  'tam01_comparator':'placebo',
  'ibisII_primary_labeled_all':s['ibis14']
 }
}

def load_raw(folder):
 src=load('sources.json'); checks={}
 def require(cond,msg):
  if not cond:raise AssertionError(msg)
 def normalize(txt):
  txt=unicodedata.normalize('NFKC',html.unescape(txt)).lower()
  for a,b in [('−','-'),('–','-'),('—','-'),('·','.'),('Ⅱ','ii'),('Ⅰ','i')]:txt=txt.replace(a,b)
  return ''.join(txt.split())
 files={}
 for k,x in src.items():
  name=x.get('local_file')
  if not name:continue
  p=folder/name;b=p.read_bytes();files[k]=p
  checks[k]={'kind':x['kind'],'anchors':0}
  if x.get('sha256'):
   require(hashlib.sha256(b).hexdigest()==x['sha256'],(k,'sha256'))
   checks[k]['sha256']=x['sha256']
 for k,x in src.items():
  if k not in files or not x.get('anchors'):continue
  for p,terms in x['anchors'].items():
   fn=files[k]
   if x['kind']=='pdf':
    cmd=['pdftotext','-layout']
    if p!='all':
     cmd+=['-f',p,'-l',p]
    txt=subprocess.check_output(cmd+[str(fn),'-']).decode('utf8')
   elif x['kind']=='xml':
    root=ET.parse(fn).getroot();txt=' '.join(root.itertext())
   elif x['kind']=='html':
    from html.parser import HTMLParser
    class P(HTMLParser):
     def __init__(self):super().__init__();self.bits=[];self.skip=0
     def handle_starttag(self,t,_):
      if t in ('script','style'):self.skip+=1
     def handle_endtag(self,t):
      if t in ('script','style') and self.skip>0:self.skip-=1
     def handle_data(self,t):
      if not self.skip:self.bits.append(t)
    h=P();h.feed(fn.read_text(errors='replace'));txt=' '.join(h.bits)
   else:continue
   norm=normalize(txt)
   for a in terms:
    require(normalize(a) in norm,(k,p,a))
    checks[k]['anchors']+=1
 # Parse the published event rows, rather than rereading their transcribed values.
 tab=subprocess.check_output(['pdftotext','-layout','-f','5','-l','5',str(files['map3-table']),'-']).decode()
 for k,pat in [('all_invasive','All cases'),('ER+','ER-positive'),('ER-','ER-negative')]:
  m=re.search(r'^\s*'+pat+r'\s+(\d+)\s+([0-9.]+)\s+(\d+)\s+([0-9.]+)\s+([0-9.]+) \(([0-9.]+)[–-]([0-9.]+)\)\s+(\S+)',tab,re.M)
  require(m is not None,('missing MAP.3 Table 2 row',k))
  a,r,b,q,hh,l,u,pp=m.groups()
  require([[int(a),int(b)],float(hh),float(l),float(u),pp]==map3['table2'][k],('MAP.3 table values',k))
  require([float(r),float(q)]==map3['annual_incidence_pct'][k],('MAP.3 annual rows',k))
 root=ET.parse(files['wei-article']).getroot()
 wtab=next(t for t in root.findall('.//table-wrap') if t.get('id')=='Tab2')
 rows=[]
 for tr in wtab.findall('.//tr'):
  v=[' '.join(' '.join(td.itertext()).split()) for td in tr]
  if len(v)>=7 and v[1].replace(',','').isdigit():rows.append((int(v[1].replace(',','')),int(v[2].replace(',',''))))
 require(len(rows)==8,('Wei study rows',rows))
 require([a for a,b in rows]==s['wei']['CKB_frequency_cases']+s['wei']['CKB_quartile_cases'],'Wei case transcriptions')
 require([b for a,b in rows]==s['wei']['CKB_frequency_py']+s['wei']['CKB_quartile_py'],'Wei person-years transcriptions')
 from zipfile import ZipFile
 with ZipFile(files['wei-supp']) as zz:
  doc=ET.fromstring(zz.read('word/document.xml'))
 def doccells(row):
  return [''.join(a.text or '' for a in v.findall('.//{*}t')) for v in row.findall('./{*}tc')]
 cells=[doccells(row) for row in doc.findall('.//{*}tr')]
 match=[u for u in cells if len(u)==4 and u[0]=='CKB, 2019' and u[1].startswith('0.97 ')]
 require(match==[['CKB, 2019','0.97 (0.95-0.99)','29.5','0.192']],'Wei published leave-one-out table')
 register=json.loads(files['map3-registry'].read_text())
 pp=register['protocolSection']; oo=register['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
 primary=next(x for x in oo if x['title'].startswith('Invasive Breast Cancer Incidence'))
 benign=next(x for x in oo if x['title'].startswith('Incidence of Lobular Carcinoma'))
 groups=[a['title'] for a in primary['groups']]; ar=primary['analyses'][0]
 found={'rates':[float(x['value']) for x in primary['classes'][0]['categories'][0]['measurements']],'hr':[float(ar[k]) for k in ['paramValue','ciLowerLimit','ciUpperLimit']],'p':float(ar['pValue'])}
 require(found==map3['registered_expected'],'MAP.3 registered analysis results')
 require(float(benign['analyses'][0]['pValue'])==map3['secondary_p']['registry'],'MAP.3 benign outcome p')
 require(all('Randomization Period' in z for z in groups),'MAP.3 randomized groups labeling')
 require('Prior atypical' in pp['eligibilityModule']['eligibilityCriteria'] and 'No prior invasive breast cancer' in pp['eligibilityModule']['eligibilityCriteria'],'MAP.3 eligibility')
 return {'source_checks':checks,'map3_table_exact_rows':3,'wei_table2_exact_counts_and_followup':len(rows)*2,'registry_endpoint_exact':True,'wei_docx_leave_one_out_row_exact':True}
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--raw-dir',type=Path);args=ap.parse_args()
 if args.raw_dir:res['raw_checks']=load_raw(args.raw_dir)
 print(json.dumps(res,ensure_ascii=False,indent=2))
