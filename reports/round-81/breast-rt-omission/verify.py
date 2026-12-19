#!/usr/bin/env python3
"""CALGB / PRIME source lineage and rounding-interval audit (stdlib + Poppler for PDF)."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import hashlib
from html import unescape
from pathlib import Path
import math
import json
import re
import subprocess
import unicodedata
from urllib.request import Request,urlopen
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parent

def load(n):
    return json.loads((ROOT/n).read_text())

def normalize(t):
    t=unicodedata.normalize('NFKC',unescape(t)).casefold()
    return t.replace('􀆰','.').replace('ꎮ','。').replace('ꎬ',',').replace('￣','-').replace('−','-').replace('﹣','-').replace('–','-').replace('\u00ad','')

def norm(t):
    return re.sub(r'\s+','',normalize(t))

def rnd(s):
    places=len(s.split('.')[1]) if '.' in s else 0
    tol=0.5*10**(-places)
    return float(s)-tol,float(s)+tol

def overlaps(a,b):
    return a[0] <= b[1] and b[0] <= a[1]

def is_print_compatible(x, est):
    return overlaps(rnd(x),est)

def p1(w):
    return math.erfc(math.sqrt(w/2))

def audit_row(r):
    b=rnd(r['beta']); s=rnd(r['se']); w=rnd(r['wald'])
    k=1.959963984540054
    ws=[(x/y)**2 for x in b for y in s]
    w_rng=(min(ws),max(ws))
    h_rng=(math.exp(b[0]),math.exp(b[1]))
    l_rng=(math.exp(b[0]-k*s[1]),math.exp(b[1]-k*s[0]))
    u_rng=(math.exp(b[0]+k*s[0]),math.exp(b[1]+k*s[1]))
    ps_beta=(p1(w_rng[1]),p1(w_rng[0]))
    ps_wald=(p1(w[1]),p1(w[0]))
    p=r['p']
    compatible=lambda z: z[0]<float(p[1:]) if p.startswith('<') else is_print_compatible(p,z)
    vals={'wald':w_rng,'hr':h_rng,'lo':l_rng,'hi':u_rng,'p_from_beta':ps_beta,'p_from_printed_wald':ps_wald}
    shown={'wald':r['wald'],'hr':r['hr'],'lo':r['ci'][0],'hi':r['ci'][1]}
    checks={key:is_print_compatible(shown[key],vals[key]) for key in shown}
    checks.update(p_from_beta=compatible(ps_beta),p_from_printed_wald=compatible(ps_wald))
    mid=[math.sqrt(a*z) for a in rnd(r['ci'][0]) for z in rnd(r['ci'][1])]
    return {'row':r['row'],'printed':shown | {'p':p},'unrounded_from_printed_beta_se':
            {'wald':(float(r['beta'])/float(r['se']))**2,'hr':math.exp(float(r['beta']))},
            'rounding_ranges':{key:[round(x,8) for x in v] for key,v in vals.items()},
            'geometric_center_from_printed_ci_range':[round(min(mid),8),round(max(mid),8)],
            'compatible_fields':checks}
def export_stats(d):
    q=d['calgb2013_mature_jco']; t=d['calgb2010_abstract_507']; a=d['china2018']; x=d['xiao2025']
    normalized_2010={k:t[f][::-1] for k,f in [('local_pct','first_recurrence_local_pct'),('bcss_pct','bcss_at_10_year_pct'),('os_pct','os_at_10_year_pct')]}
    mature={'local_pct':[100-n for n in q['ten_year_ibtr_free_pct']],'regional_or_local_pct':[100-n for n in q['locoregional_free_pct']], 'bcss_pct':q['bcss_at_10_year_pct'],'os_pct':q['os_at_10_year_pct']}
    shown=a['reported_rt_first']
    assert shown==x['reported_rt_first']
    against={k:[y-z for y,z in zip(v,normalized_2010[k])] for k,v in shown.items()}
    against_mature={k:[y-z for y,z in zip(v,mature[k])] for k,v in shown.items()}
    assert against=={'local_pct':[0,0],'bcss_pct':[2,-2],'os_pct':[2,-2]}
    assert against_mature=={'local_pct':[0,0],'bcss_pct':[1,-2],'os_pct':[-4,-5]}
    assert (t['time_to_first_recurrence_p']<a['last_clause_p_lower']
            and q['locoregional_p_upper']<a['last_clause_p_lower'])
    assert q['os_hr_ci95'][0]<1<q['os_hr_ci95'][1] and q['bcss_hr_ci95'][0]<1<q['bcss_hr_ci95'][1]
    p=d['prime2023']; p5=d['prime2015']; guide=d['china2022']; z=d['xia2025']
    assert q['age_min']-guide['age_boundary_next_to_calgb']==5 and p['min_age']==p5['min_age']==guide['prime_age_boundary']
    assert p5['local5_pt']==a['prime_reported_5y_local_rt_first']==x['prime_reported_5y_local_rt_first']
    assert p5['local5_p']==a['prime_5y_local_p'] and p['os10_rt_first'][::-1]==z['reported_prime_no_rt_first_os']
    dfs=[audit_row(x) for x in z['table2_dfs']]; os=[audit_row(x) for x in z['table3_os']]
    assert dfs[0]['printed']['wald']==dfs[-1]['printed']['wald']=='5.504'
    assert not dfs[0]['compatible_fields']['wald'] and not dfs[0]['compatible_fields']['hr']
    assert dfs[0]['compatible_fields']['p_from_beta'] and not dfs[0]['compatible_fields']['p_from_printed_wald']
    assert all(dfs[-1]['compatible_fields'].values())
    return {'fixed_calgb_arm_order':d['fixed_arm_order'],'calgb':{'calgb_2010_abstract_in_fixed_arm_order':normalized_2010,
            'mature_2013_in_fixed_arm_order':mature,'two_secondary_publications_shared_order':shown,
            'secondary_minus_2010_order_matched_pp':against,'secondary_minus_2013_pp':against_mature,
            'same_randomized_n_2010_2013':t['randomized'][::-1]==q['randomized'],
            'median_followup_2013_minus_china2018_years':round(q['followup_median_treated_years']-a['followup_median_printed_years'],1),
            'calgb_age_minus_guideline_clause_years':q['age_min']-guide['age_boundary_next_to_calgb']},
            'prime':{'five_year_abs_difference_pp':round(p5['local5_pt'][1]-p5['local5_pt'][0],1),
            'ten_year_abs_difference_pp':round(p['local10_pct_rt_first'][1]-p['local10_pct_rt_first'][0],1),
            'ten_year_risk_ratio_from_display':round(p['local10_pct_rt_first'][1]/p['local10_pct_rt_first'][0],6),
            'ten_year_hazard_ratio':p['local10_no_rt_vs_rt_hr']},
            'xia_tables':{'table2_dfs':dfs,'table3_os':os,
            'table2_interval_failures':{r['row']:[k for k,v in r['compatible_fields'].items() if not v] for r in dfs if not all(r['compatible_fields'].values())},
            'table3_interval_failures':{r['row']:[k for k,v in r['compatible_fields'].items() if not v] for r in os if not all(r['compatible_fields'].values())}}}

def source_text(f, fmt):
    if fmt=='pdf':
        b=f.read_bytes()
        assert b.startswith(b'%PDF'),f
        return subprocess.run(['pdftotext','-layout',str(f),'-'],capture_output=True,check=True).stdout.decode('utf-8')
    if fmt=='xml':
        return ' '.join(ET.fromstring(f.read_bytes()).itertext())
    return f.read_text(encoding='utf-8')
def xia_pdf_table(path, page, frozen):
    txt=normalize(subprocess.run(['pdftotext','-layout','-f',str(page),'-l',str(page),str(path),'-'],capture_output=True,check=True).stdout.decode('utf-8'))
    pat=r'^ +\S+ +(-?\d\.\d{3}) +(\d\.\d{3}) +(\d+\.\d{3}) +(< ?\d\.\d{3}|\d\.\d{3}) +(\d+\.\d{3}) +\((\d+\.\d{3})[,，]\s*(\d+\.\d{3})\)'
    matches=[tuple(y.replace(' ','') for y in m) for m in re.findall(pat,txt,re.M)]
    exp=[tuple(o[k] for k in ('beta','se','wald','p','hr'))+tuple(o['ci']) for o in frozen]
    assert matches==exp,(page,matches,exp)
    return len(matches)
def verify_raw(d, rawdir):
    checks={}
    for row in load('sources.json')['machine_sources']:
        f=rawdir/row['file']
        b=f.read_bytes()
        assert hashlib.sha256(b).hexdigest()==row['sha256'], f
        assert len(b)==row['size'],f
        t=norm(source_text(f,row['format']))
        missing=[x for x in row['anchors'] if norm(x) not in t]
        assert not missing,(f.name,missing)
        checks[f.name]=len(row['anchors'])
    checks['xia-print.pdf__table2_rows']=xia_pdf_table(rawdir/'xia-print.pdf',6,d['xia2025']['table2_dfs'])
    checks['xia-print.pdf__table3_rows']=xia_pdf_table(rawdir/'xia-print.pdf',7,d['xia2025']['table3_os'])
    return checks
def download(row,rawdir):
    p=rawdir/row['file']
    with urlopen(Request(row['url'],headers={'User-Agent':'Mozilla/5.0 article source audit'}),timeout=55) as r:
        b=r.read()
    assert len(b)==row['size'] and hashlib.sha256(b).hexdigest()==row['sha256'],p
    p.write_bytes(b)

if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--raw-dir',type=Path); p.add_argument('--download',action='store_true')
    a=p.parse_args()
    frozen=load('source-values.json')
    result=export_stats(frozen)
    if a.download:
        assert a.raw_dir, '--download requires --raw-dir'
        a.raw_dir.mkdir(parents=True,exist_ok=True)
        with ThreadPoolExecutor(max_workers=5) as pool:
            list(pool.map(lambda row:download(row,a.raw_dir),load('sources.json')['machine_sources']))
    if a.raw_dir:
        result['raw_checks']=verify_raw(frozen,a.raw_dir)
    print(json.dumps(result,ensure_ascii=False,indent=2))
