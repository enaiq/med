#!/usr/bin/env python3
"""Reproduce the published CAPP2 aggregate checks; --raw-dir verifies source artifacts."""
import argparse
import hashlib
import html
import json
from fractions import Fraction as F
from math import ceil, comb
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
P = json.loads((HERE / 'source-values.json').read_text())
M = json.loads((HERE / 'sources.json').read_text())
TOL = F(1,20)


def age_bounds(row):
    title, n, mean, sd, low, high = row
    a = 45 - F(low) + TOL
    b = F(high) + TOL - 45
    d = 45 - F(mean) - TOL
    s = F(sd) - TOL
    assert min(a,b,d,s) > 0
    mreal = ((n-1)*s*s+n*d*d+b*n*d) / (a*(a+b))
    m = ceil(mreal)
    requirement = (n-1)*s*s
    def ss(mcount):
        h = mcount*a - n*d
        if h < 0:
            return None
        q = h//b
        rest = h-q*b
        return mcount*a*a + q*b*b + rest*rest - n*d*d
    enum = next(i for i in range(n+1) if ss(i) is not None and ss(i) >= requirement)
    assert enum == m
    return {'layer':title, 'n':n, 'ranges_and_rounding':'one decimal, expanded by 0.05',
            'continuous_lower':round(float(mreal),8), 'min_below_45':m,
            'pack_endpoint_lower':enum, 'ss_limit_if_one_fewer':round(float(ss(m-1)),8),
            'ss_required':round(float(requirement),8),
            'max_possible_printed_min_age':round(float(F(low)+TOL),3)}


def fisher(a,b,n1,n2):
    """Exact two-sided conditional hypergeometric, no floating-point tail ordering."""
    k=a+b
    lo=max(0,k-n2)
    hi=min(n1,k)
    assert lo<=a<=hi
    weight=lambda x:comb(n1,x)*comb(n2,k-x)
    obs=weight(a)
    return F(sum(w for w in map(weight,range(lo,hi+1)) if w<=obs),comb(n1+n2,k))


def endpoint(x, ns):
    a,b=x; n,m=ns
    return {'events':[a,b], 'denominators':[n,m],
            'arm_risks_pct':[round(a/n*100,6),round(b/m*100,6)],
            'risk_ratio':round(float(F(a*m,b*n)),9),
            'fisher_two_sided':round(float(fisher(a,b,n,m)),9)}


def canon(s):
    s=html.unescape(s).lower()
    for a,b in {'·':'.','–':'-','—':'-','−':'-','＞':'>','×':'x'}.items(): s=s.replace(a,b)
    return re.sub(r'\s+',r' ',s).strip()


def req(s, needles, ident):
    for x in needles:
        if canon(x) not in s:
            raise AssertionError((ident, x))


def raw_verify(folder):
    t={}
    for f in M['sources']:
        if not f['used_in_raw_verification']:
            continue
        path=folder/f['file']
        b=path.read_bytes()
        name=path.name
        if not name.endswith('.html'):
            assert hashlib.sha256(b).hexdigest()==f['sha256_snapshot'], name
        if name.endswith('.pdf'):
            data=subprocess.run(['pdftotext','-layout',str(path),'-'], check=True,capture_output=True).stdout.decode()
        elif name.endswith('.xml'):
            root=ET.fromstring(b)
            data=' '.join(' '.join(i.itertext()) for i in root.findall('.//p') + root.findall('.//tr'))
        elif name.endswith('.html'):
            data=re.sub(r'<[^>]*>',r' ',b.decode('utf-8',errors='replace'))
        else:
            data=b.decode()
        t[name]=canon(data)
    def chk(k,*a): req(t[k],a,k)
    chk('surg.pdf','CAPP2 试验招募了>45','2.1.5.1')
    chk('burn-2020-app.pdf','age at study entry','study population (n=861)',
        '44.3 (10.6) 43.5 (10.9) 44.0 (10.4) 44.9 (10.7)',
        '21.5-77.9 21.5-77.9 24.7-75.5 24.6-75.5')
    chk('burn-2020-PMC.pdf','0.58','0.75','0.0085','0.065',
        'all primary cancer','0.39-0.87','0.56-1.02')
    chk('burn-2020.xml','older than 25 years','0.0085','0.065','0.81')
    chk('burn-2011.xml','55.7','0.63','0.12','0.56','0.05','0.41','0.45','0.47 (0.21-1.06)')
    chk('meta.html','18/427','30/434','55.7')
    chk('gyn-2019.pdf','试验（n=861）','50%以上')
    chk('gyn-r.html','其他林奇综合征相关肿瘤发病率也明显降低')
    chk('gyn-cite2.html','10.11735/j.issn.1671-170X.2025.01.B001')
    chk('starch-2022.xml','0.54','0.92','0.86')
    chk('starch-2022.pdf','0.54','0.92','0.86')
    chk('capp3.pdf','1.63','1.46','1.42','1.50','1.98')


def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--raw-dir',type=Path)
    a=arg.parse_args()
    if a.raw_dir is not None:
        raw_verify(a.raw_dir)
    age=[age_bounds(x) for x in P['entry_age']]
    joint=sum(x['min_below_45'] for x in age[1:])
    assert joint==106 and sum(x['n'] for x in age[1:])==age[0]['n']
    xa=P['capp2_2011']; xb=P['capp2_2020']; xs=P['starch_2022']; xc=P['capp3']
    assert sum(xa['pp_arm_n'])==508
    primary=endpoint(xa['first_crc'],(xa['aspirin'],xa['placebo']))
    ni={k:{'upper95_hr':v[0],'upper95_irr':v[1],
           'both_within_margin':all(x<xc['ni_hr_irr_upper_limit'] for x in v)}
        for k,v in xc['upper_95'].items()}
    checks={
        'age_by_layer':age,
        'age_disjoint_conservative_lower':{'count':joint,'denominator':age[0]['n'],
                                           'pct':round(joint/age[0]['n']*100,10)},
        '2011_itt_first_crc_counts_only':primary,
        '2020_unadjusted_counts_only':{k:endpoint(xb[k],(xb['aspirin'],xb['placebo']))
          for k in ('first_crc','first_crc_within_2y','first_non_crc_ls','first_non_crc_ls_within_2y','first_all_ls_within_2y')},
        '2020_exact_scope_fingerprint':{'research_in_context_triple':xb['crc_itt_recurrence_irr'],
                                        'table2_crc_itt_irr':xb['crc_itt_recurrence_irr'],
                                        'table2_all_lynch_itt_irr':xb['all_ls_itt_irr'],
                                        'table2_other_lynch_itt_irr':xb['non_crc_ls_itt_irr']},
        '2022_counts_only':{k:endpoint(xs[k],(xs['rs'],xs['placebo']))
          for k in ('first_crc','first_non_crc_ls')},
        'CaPP3_noninferiority':ni}
    print(json.dumps(checks,indent=2,ensure_ascii=False))


if __name__=='__main__':
    main()

