#!/usr/bin/env python3
"""Reproducibility: original aggregate evidence and explicit denominator reconstruction."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
from html.parser import HTMLParser
import json, math, re, subprocess
from urllib.request import Request,urlopen
from pathlib import Path

ROOT=Path(__file__).resolve().parent
p=ArgumentParser()
p.add_argument('--raw-dir',type=Path,help='validate a cache from source URLs; requires pdftotext for PDF anchors')
p.add_argument('--fetch',action='store_true',help='retrieve raw-check sources into --raw-dir first')
args=p.parse_args()
S=json.loads((ROOT/'source-values.json').read_text()); src=json.loads((ROOT/'sources.json').read_text())

def percentage(k,n): return float(Q(100*k,n))
def rounded(x,d=0): return math.floor(x*10**d+0.5)/10**d
def find_round(value,d,nmax):
    target=Q(str(value)); half=Q(1,2*10**d)
    return [[k,n] for n in range(1,nmax+1) for k in range(n+1) if target-half<=Q(100*k,n)<target+half]
def cp(k,n):
    def cdf(k,p):
        return sum(math.comb(n,i)*p**i*(1-p)**(n-i) for i in range(k+1))
    def invert(k,a):
        lo,hi=0.,1.
        for _ in range(56):
            mid=(lo+hi)/2
            if cdf(k,mid)>a:lo=mid
            else:hi=mid
        return (lo+hi)/2
    return [0.0 if k==0 else 100*invert(k-1,0.975),100.0 if k==n else 100*invert(k,0.025)]
def wilson(k,n,z=1.959963984540054):
    t=k/n; m=(t+z*z/(2*n))/(1+z*z/n); w=z*math.sqrt(t*(1-t)/n+z*z/(4*n*n))/(1+z*z/n)
    return [100*(m-w),100*(m+w)]
def wald(k,n,z=1.959963984540054):
    t=k/n;w=z*math.sqrt(t*(1-t)/n)
    return [100*(t-w),100*(t+w)]
def prop(k,n):
    a=cp(k,n)
    return {'events':k,'denom':n,'pct':percentage(k,n),'clopper_pearson_95_pct':a,'cp_round_pct':[rounded(v) for v in a]}
out={}
x=S['niche2020'];out['niche_dMMR_pcr']=prop(x['dMMR_pCR'],x['dMMR_evaluable'])
assert out['niche_dMMR_pcr']['pct']==S['cma_consensus']['q6_niche_pcr_pct']
x=S['chen_rectal']; assert x['surgery']+x['cCR_ww']+x['discontinued_refused_surgery']==x['evaluable_activity']
assert x['pCR']+x['cCR_ww']==x['composite']
out['chen']={'composite':prop(x['composite'],x['evaluable_activity']),'cCR':prop(x['cCR_ww'],x['evaluable_activity']),
            'pCR_among_operated':prop(x['pCR'],x['surgery']),'pCR_fraction_all_evaluable':prop(x['pCR'],x['evaluable_activity']),
            'consensus47p7_empirical_combinations_up_to_enrolled_n':find_round(S['cma_consensus']['q8_sintilimab_pCR_pct'],1,x['enrolled_treated_safety'])}
assert not out['chen']['consensus47p7_empirical_combinations_up_to_enrolled_n']
assert [math.floor(t) for t in out['chen']['composite']['clopper_pearson_95_pct']]==x['composite_printed_CI']
x=S['xu_colon']; out['xu']={}
for label,input_label,printed in [('ASCO_PP','asco2024_pp','asco_pp_printed'),('CancerCell_mITT','final_mitt','final_mitt_printed'),('CancerCell_ITT','randomized','final_itt_printed')]:
    props=[prop(u,v) for u,v in zip(x['pCR'],x[input_label])]
    assert [rounded(r['pct'],1) for r in props]==x[printed]
    out['xu'][label]=props
assert rounded(out['xu']['ASCO_PP'][1]['pct'],1)==S['cma_consensus']['q8_sintilimab_pCR_pct']
x=S['neocap']
assert x['cCR']-x['cCR_to_surgery_and_pCR']==x['cCR_w_and_w']
assert x['cCR']+x['pCR']-x['cCR_to_surgery_and_pCR']==x['composite']
out['neocap']={'cCR':prop(x['cCR'],x['evaluable']), 'pCR':prop(x['pCR'],x['surgery']),
  'CR_combined':prop(x['composite'],x['evaluable']), 'ORR':prop(x['ORR'],x['evaluable']),
  'cCR_Wilson_pct':wilson(x['cCR'],x['evaluable']),'cCR_Wald_pct':wald(x['cCR'],x['evaluable']),
  'cCR_95CP_published_endpoints':[k for k in find_round(54,0,x['treated']) if prop(*k)['cp_round_pct']==x['reported_cCR_CI_pct']],
  'wait_watch_colon_or_multiple_lower_bound':prop(x['ww_colon_or_multiple_primaries'],x['cCR_w_and_w'])}
assert out['neocap']['pCR']['cp_round_pct']==x['reported_pCR_CI_pct']
assert out['neocap']['CR_combined']['cp_round_pct']==x['reported_composite_CI_pct']
out['neocap']['ORR_Wilson_pct']=wilson(x['ORR'],x['evaluable'])
assert out['neocap']['cCR']['cp_round_pct']==[39,68] and not out['neocap']['cCR_95CP_published_endpoints']
x=S['azur1'];N=x['registered_enrolled'];ICI=x['icr_cCR12_evaluable']
assert N==sum(x['other_treatment_audit'])+x['monotherapy_no_more_treatment_and_no_progression']
assert ICI+x['icr_cCR12_non_evaluable']==N
assert x['investigator_cCR12_evaluable']+x['investigator_cCR12_non_evaluable']==N
out['azur1']={'icr_cCR12':prop(x['icr_cCR12'],ICI),'inv_cCR12':prop(x['investigator_cCR12'],x['investigator_cCR12_evaluable']),
 'inv_cCR12_or_pCR_composite':prop(x['investigator_cCR12']+x['pathCR_after_monotherapy'],x['investigator_cCR12_evaluable']),
 'mono_treatment_no_progression':prop(x['monotherapy_no_more_treatment_and_no_progression'],N),
 'near_response_icr_EOT_based_on_ORR_denominator':prop(x['final_report_icr_ORR_categories'][1],N),
 'ORR_icr_EOT':prop(sum(x['final_report_icr_ORR_categories']),N),
 'ORR_inv_EOT':prop(sum(x['final_report_investigator_ORR_categories']),N),
 'icr_cCR12_non_evaluable_as_share_of_all':prop(x['icr_cCR12_non_evaluable'],N),
 'print_reproducing_division_for_non_evaluable':percentage(x['icr_cCR12_non_evaluable'],ICI),
 'print_reproducing_division_for_near_response':percentage(x['final_report_icr_ORR_categories'][1],ICI)}
assert out['azur1']['icr_cCR12']['cp_round_pct']==x['label_icr_cCR12_CI_pct']
assert out['azur1']['inv_cCR12']['cp_round_pct']==x['label_inv_cCR12_CI_pct']
assert rounded(out['azur1']['print_reproducing_division_for_non_evaluable'])==x['press_non_evaluable_cCR_percent']
assert rounded(out['azur1']['print_reproducing_division_for_near_response'])==x['press_nCR_pct']
q11=x['paired_icr_evaluable_aa']; q00=x['paired_icr_evaluable_nn']
q10=x['icr_cCR12']-q11;q01=ICI-q11-q00-q10
po=Q(q11+q00,ICI);pe=Q((q11+q10)*(q11+q01)+(q01+q00)*(q10+q00),ICI**2)
out['azur1']['paired_same_ICR_evaluable_reconstructed']={'cross_ICRpos_neg_by_INVpos_neg':[[q11,q10],[q01,q00]],'concordance':float(po),'ordinary_kappa_if_same_cells':float((po-pe)/(1-pe)),
 'ICR_positive_pct':percentage(q11+q10,ICI),'INV_positive_pct':percentage(q11+q01,ICI),
 'INV_positives_outside_ICR_analysis':x['investigator_cCR12']-(q11+q01)}
out['azur1']['two_110_sets_symmetric_difference_lower_bound']=4 # 2 known cCR patients had surgery; two equal sized sets
assert out['azur1']['paired_same_ICR_evaluable_reconstructed']['INV_positives_outside_ICR_analysis']==x['among_lateICR_ineligible_inv_cCR12']
assert round(float(po)*100)==x['paper_binary_agreement_pct']

class Visible(HTMLParser):
    def __init__(self): super().__init__(); self.a=[]; self.n=0
    def handle_starttag(self,t,atts):
        if t in ('style','script'): self.n+=1
    def handle_endtag(self,t):
        if t in ('style','script'): self.n=max(0,self.n-1)
    def handle_data(self,s):
        if not self.n: self.a.append(s)
def texthtml(p):
    x=Visible(); x.feed(p.read_text(encoding='utf8',errors='replace'))
    return ' '.join(' '.join(x.a).split())
def fold(x):
    return re.sub(r'\s+','',x).replace('−','-').replace('–','-').replace('·','.').replace('‑','-').replace('~','-')
def load_text(f):
    if f.suffix=='.pdf':return subprocess.check_output(['pdftotext','-layout',str(f),'-'],text=True)
    if f.suffix=='.xml':
        import xml.etree.ElementTree as ET
        return ' '.join(ET.parse(f).getroot().itertext())
    if f.suffix=='.html':return texthtml(f)
    return f.read_text(encoding='utf8')
def grab(s):
    req=Request(s.get('raw_url',s['url']),headers={'User-Agent':'Mozilla/5.0 open-evidence-audit/1.0','Accept':'*/*'})
    with urlopen(req,timeout=27) as f:
        try:b=f.read()
        except Exception as e:
            if hasattr(e,'partial') and e.partial:b=e.partial
            else:raise
    (args.raw_dir/s['cache']).write_bytes(b)
if args.fetch:
    if not args.raw_dir: p.error('--fetch requires --raw-dir')
    args.raw_dir.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=5) as pool:list(pool.map(grab,[s for s in src if s.get('raw_check')]))
if args.raw_dir:
    checked={}
    for s in src:
        if not s.get('raw_check'):continue
        f=args.raw_dir/s['cache']; t=fold(load_text(f))
        assert all(fold(k) in t for k in s['anchors']),(f.name,[k for k in s['anchors'] if fold(k) not in t])
        if s.get('stable_sha'): assert sha256(f.read_bytes()).hexdigest()==s['sha256']
        checked[s['id']]=len(s['anchors'])
    j=json.loads((args.raw_dir/'azur-ct.json').read_text())['protocolSection']
    assert j['identificationModule']['nctId']=='NCT05723562'
    assert 'Independent Central Review' in j['outcomesModule']['primaryOutcomes'][0]['measure']
    out['independently_verified_source_anchors']=checked
print(json.dumps(out,ensure_ascii=False,indent=2))
