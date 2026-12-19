#!/usr/bin/env python3
"""Replay public aggregate survival comparisons without using individual trial data."""
import argparse, re, json, hashlib, math, subprocess, xml.etree.ElementTree as ET
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from html.parser import HTMLParser
from urllib.request import Request,urlopen
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--raw-dir',type=Path)
p.add_argument('--fetch',action='store_true',help='download directly retrievable official sources to --raw-dir')
arg=p.parse_args()
src=json.loads((ROOT/'sources.json').read_text())
s=json.loads((ROOT/'source-values.json').read_text())
v=s['trial_scope']; a=s['phenix_I']; g=s['phenix_II']
out={'flow':{'PHENIX_I_randomized':sum(v['n1']),'PHENIX_II_randomized':sum(v['n2']),'pooled_randomized':sum(v['all_randomized']),
  'PHENIX_II_share': sum(v['n2'])/sum(v['all_randomized']),
  'visible_registry_planning_number':v['registry_planned_enrollment'],
  'public_design_sample_size_by_stratum':v['published_protocol_expected_by_stratum'],
  'actual_fraction_of_published_expected_n2':sum(v['n2'])/v['published_protocol_expected_by_stratum'][1],
  'French_SENTICOL2_screened':s['senticol2']['cohort_screened'],'French_SENTICOL2_randomized':sum(s['senticol2']['randomized'])}}
assert out['flow']['pooled_randomized']==908 and out['flow']['PHENIX_I_randomized']==838
assert sum(v['published_protocol_expected_by_stratum'])==v['registry_planned_enrollment'] and out['flow']['actual_fraction_of_published_expected_n2']==.28
assert s['senticol2']['calendar_start_year']<int(v['registry_start'][:4])
assert a['nejm']['DFS3']==a['asco_live']['DFS3'] and a['nejm']['CSS3']==a['asco_live']['CSS3']
for m in ('I','II'):
    w,l=s['phenix_'+m]['asco_written'],s['phenix_'+m]['asco_live']
    out['phase'+m+'_written_and_live']={'DFS_written':w['DFS_HR'],'DFS_oral':l['DFS_HR'],
          'CSS_written':w['CSS_HR'],'CSS_oral':l['CSS_HR'],
          'oral_DFS_events':l['DFS_events'],'oral_cancer_specific_deaths':l['CSS_events'],
          'oral_non_cancer_deaths':l['other_deaths']}
n=a['nejm']; u,l=n['DFS_diff_ci_pp'][1],n['DFS_diff_ci_pp'][0]
gd=n['DFS_difference_pp_control_minus_biopsy']; mn=n['DFS_noninferiority_margin_upper_pp']
se=(u-l)/(2*1.959963984540054)
out['noninferiority']={'computed_difference_pp':round(n['DFS3'][1]-n['DFS3'][0],6),
 'printed_ci_pp':[l,u], 'upper_margin_pp':mn, 'upper_bound_buffer_pp':mn-u,
 'approx_Wald_one_sided_p_at_noninferiority_boundary':math.erfc((mn-gd)/se/math.sqrt(2))/2,
 'approx_Wald_two_sided_p_at_superiority_zero_boundary':math.erfc(abs(gd)/se/math.sqrt(2)),
 'reversed_difference_ci_pp':[-u,-l]}
assert out['noninferiority']['computed_difference_pp']==gd and mn>u
def rate(k,n): return 100*k/n
def denominators(x,n):
    x=Q(str(x))
    return [i for i in range(n+1) if x-Q(1,20)<=Q(100*i,n)<x+Q(1,20)]
def pearson(k,n):
    z=sum(k)/sum(n)
    if not 0<z<1:return 1.
    x=(k[0]/n[0]-k[1]/n[1])**2/(z*(1-z)*(1/n[0]+1/n[1]))
    return math.erfc(math.sqrt(x/2))
def fisher(k,n):
    f=sum(k);a,b=n
    def m(h):return math.comb(a,h)*math.comb(b,f-h)
    return sum(m(i) for i in range(max(0,f-b),min(a,f)+1) if m(i)<=m(k[0]))/math.comb(a+b,f)
def unpooled(k,n):
    return {'numerators':k,'denominators':n,'pct':[rate(i,j) for i,j in zip(k,n)],'pearson_p':pearson(k,n),'fisher_p':fisher(k,n)}
for m in ('I','II'):
    z=s['phenix_'+m]['asco_live']; ns=v['n'+str(1 if m=='I' else 2)]
    out['phase'+m+'_counts']={
       'retroperitoneal':unpooled(z['retroperitoneal_cases'],ns),
       'all_CA_deaths':unpooled(z['CSS_events'],ns),
       'all_cause_deaths_at_communicated_ascosnapshot':unpooled([a+b for a,b in zip(z['CSS_events'],z['other_deaths'])],ns)}
out['adverse_aggregate_controls']={}
for k,pct in a['AE_pct'].items():
    feasible=[denominators(w,t) for w,t in zip(pct,v['n1'])]
    assert all(len(q)==1 for q in feasible)
    out['adverse_aggregate_controls'][k]=unpooled([m[0] for m in feasible],v['n1'])
def rounded_event_grid(S,n0,n36=None):
    """For KM/CIF under shared clock and no delayed entry, E(t)/n0 <= observed drop <= E(t)/n36.
    Only need n0 to upper-bound event counts; risk at t refines the lower bound."""
    lo,hi=max(0,(Q(100)-Q(str(S))-Q(1,20))/100),min(1,(Q(100)-Q(str(S))+Q(1,20))/100)
    d_min=0 if n36 is None else math.ceil(lo*n36)
    d_max=math.floor(hi*n0)
    return {'start':n0,'risk_at_36':n36,'printed_surv_pct':S,'feasible_counts':list(range(d_min,d_max+1))}
A=a['asco_live']; B=g['asco_live']
out['CSS_event_count_constraints_at_36_months']={
 'written_biopsy_I_100p0':rounded_event_grid(a['asco_written']['CSS3'][0],A['CSS_risk'][0][0]),
 'oral_biopsy_I_99p2':rounded_event_grid(A['CSS3'][0],A['CSS_risk'][0][0],A['CSS_risk'][0][3]),
 'oral_cleared_I_97p8':rounded_event_grid(A['CSS3'][1],A['CSS_risk'][1][0],A['CSS_risk'][1][3]),
 'oral_biopsy_II_97p0':rounded_event_grid(B['CSS3'][0],B['initial_risk'][0],B['CSS_risk_at_36'][0]),
 'oral_cleared_II_74p3':rounded_event_grid(B['CSS3'][1],B['initial_risk'][1],B['CSS_risk_at_36'][1])}
assert out['CSS_event_count_constraints_at_36_months']['written_biopsy_I_100p0']['feasible_counts']==[0]
assert out['CSS_event_count_constraints_at_36_months']['oral_biopsy_I_99p2']['feasible_counts']==[3]
def check_wald(pt,lo,hi):
    se=math.log(hi/lo)/(2*1.959963984540054)
    return {'log_symmetric_center':math.sqrt(lo*hi),'log_se':se,'p_if_reported_point_and_CI_width':math.erfc(abs(math.log(pt)/se)/math.sqrt(2)),
      'log_Wald_center_range_under_0p01_rounding':[math.sqrt((lo-.005)*(hi-.005)), math.sqrt((lo+.005)*(hi+.005))]}
out['SGO_summary_wald_context']={
 'SGO_reported':[0.41,0.33,1.12,0.12],
 'SGO_summary_if_under_log_Wald':check_wald(*s['sgo_review']['HR_CI']),
 'original_ASCO_abstract_if_under_log_Wald':check_wald(*a['asco_written']['DFS_HR'])}
assert not (0.405<=out['SGO_summary_wald_context']['SGO_summary_if_under_log_Wald']['log_symmetric_center']<=.415)

class Visible(HTMLParser):
    def __init__(self): super().__init__();self.text=[];self.n=0
    def handle_starttag(self,t,atts):
        if t in ('script','style'):self.n+=1
    def handle_endtag(self,t):
        if t in ('script','style'):self.n=max(0,self.n-1)
    def handle_data(self,d):
        if not self.n:self.text.append(d)
def extract(p):
    if p.suffix=='.pdf':return subprocess.check_output(['pdftotext','-layout',str(p),'-'],text=True,stderr=subprocess.DEVNULL)
    if p.suffix=='.xml':return ' '.join(ET.parse(p).getroot().itertext())
    s=p.read_text(encoding='utf-8',errors='replace')
    if p.suffix!='.html':return s
    h=Visible();h.feed(s);return ' '.join(h.text)
def digest(s):return hashlib.sha256(s).hexdigest()
def compact(s):return re.sub(r'\s+','',s).replace('−','-').replace('–','-').replace('‑','-').replace('·','.').lower()
def getsrc(y):
    req=Request(y.get('raw_url',y['url']),headers={'User-Agent':'Mozilla/5.0 OpenEvidenceAudit/1.0','Accept':'*/*'})
    with urlopen(req,timeout=25) as f:
        try:b=f.read()
        except Exception as e:
            if hasattr(e,'partial') and e.partial:b=e.partial
            else:raise
    (arg.raw_dir/y['cache']).write_bytes(b)
if arg.fetch:
    if not arg.raw_dir:p.error('--fetch needs --raw-dir')
    arg.raw_dir.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=5) as pool:list(pool.map(getsrc,[f for f in src if f.get('raw_check')]))
if arg.raw_dir:
    check={}
    for item in src:
        if not item.get('raw_check'):continue
        f=arg.raw_dir/item['cache'];x=compact(extract(f))
        assert all(compact(t) in x for t in item.get('anchors',[])), (item['id'],[t for t in item['anchors'] if compact(t) not in x])
        if item.get('stable_sha'): assert digest(f.read_bytes())==item['sha256']
        check[item['id']]=len(item.get('anchors',[]))
    q=json.loads((arg.raw_dir/'ct.json').read_text())['protocolSection']
    assert q['designModule']['enrollmentInfo']=={'count':1080,'type':'ESTIMATED'}
    assert [t['timeFrame'] for t in q['outcomesModule']['primaryOutcomes']]==['3 years','2 years']
    assert 'IB2' in q['eligibilityModule']['eligibilityCriteria'] and 'FIGO (2018)' in q['eligibilityModule']['eligibilityCriteria']
    assert 'secondary end points are overall survival' in q['descriptionModule']['detailedDescription']
    out['direct_source_anchor_checks']=check
print(json.dumps(out,ensure_ascii=False,indent=2))
