#!/usr/bin/env python3
"""Public aggregate reproduction for Cancer Communications 10.1002/cac2.12150.
Python >=3.10; numpy and Pillow. Offline: --source-dir with these three originals.
"""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from itertools import product
from math import asin, ceil, exp, log, sin, sqrt
import json
from pathlib import Path
from statistics import NormalDist
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
from PIL import Image

A='https://pmc-oa-opendata.s3.amazonaws.com/PMC7968880.1/'
FILES={
    'article':('PMC7968880.1.xml',49262,'bf7e48e04b6af10f57a4881727ba9e4713650fd6cb61f6485c241e4fbee031f6'),
    'supplement':('CAC2-41-275-s002.docx',51420,'82cd7cb0d201634c00afa85247b2127810261e11710ad8c7860fe11f8c9dfbef'),
    'figure':('CAC2-41-275-s001.jpg',61690,'f72f6305f0eb5276dc035c433554051b1f66a210485e14919b8812579122bc6e'),
}
N=88
PS={'PFS_24_months':[.482,.418,.546],'OS_24_months':[.791,.740,.842]}
Z=NormalDist().inv_cdf(.975)
EPS=.0005  # printed precision is 0.1 percentage point
W='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
DOR='26.7 months (95% CI: 22.5'


def read(pair,src):
    key,(name,n,h)=pair
    if src:
        b=(src/name).read_bytes()
    else:
        for j in range(3):
            try:
                with urlopen(Request(A+name,headers={'User-Agent':'Mozilla/5.0'}),timeout=15) as r:
                    b=r.read()
                break
            except OSError:
                if j==2:
                    raise
    assert len(b)==n and sha256(b).hexdigest()==h,name
    return key,b


def normalize(x):
    return ' '.join(''.join(x.itertext()).split()).replace('\u2010','-').replace('\u2013','-').replace('\u2212','-')


def texts(article,supp):
    root=ET.fromstring(article)
    pp=[normalize(e) for e in root.findall('.//body//p')]
    tables=[normalize(e) for e in root.findall('.//table-wrap')]
    z=ZipFile(BytesIO(supp))
    sd=ET.fromstring(z.read('word/document.xml'))
    def inner(p):
        return ''.join(x.text or '' for x in p.iter(W+'t'))
    ss=[inner(e) for e in sd.findall(f'.//{W}p')]
    ss=[x.replace('\u2010','-').replace('\u2013','-') for x in ss]
    checks={
        '88_total':any('A total of 88 patients were analyzed' in x for x in pp),
        'frontline_identical_DOR':any('front-line treatment was 24.0 months' in x and DOR in x and '31.1 months' in x for x in pp),
        'ibrutinib_responders_identical_DOR':any(DOR in x and '31.1 months) among responders' in x for x in pp),
        'PFS_point_CI':any('48.2% (95% CI: 41.8%-54.6%)' in x for x in pp),
        'OS_point_CI':any('79.1% (95% CI: 74.0%-84.2%)' in x for x in pp),
        'article_current_study_Table1_OS_79p5':bool(any('Current study' in x and '79.5%' in x for x in tables)),
        'response_rate_64p8':any('overall response rate was 64.8%' in x for x in pp),
        'supplement_KM_and_clocks':any('Kaplan-Meier method' in x and 'commencing ibrutinib treatment' in x for x in ss),
        'supplement_uses_SPSS21':any('IBM SPSS Statistics for Windows, version 21.0' in x for x in ss),
        'S1_caption_DOR_26p7_and_OS_79p1':any('Supplementary Figure S1' in x and 'median 26.7 months, 95% CI: 22.5-31.1 months' in x and '79.1%' in x for x in ss),
        'supplement_3_aggregate_tables':len(sd.findall(f'.//{W}tbl'))==3,
    }
    assert all(checks.values()),checks
    return checks


def km(risk_fail):
    S=1.
    g=0.
    for i,(r,d) in enumerate(risk_fail):
        assert r>d>0 and (i==0 or r<=risk_fail[i-1][0]-risk_fail[i-1][1])
        S*=1-d/r
        g+=d/(r*(r-d))
    return S,sqrt(g)*S


def within(x,reported):
    return abs(x-reported)<EPS-1e-12


def witnesses(values):
    p,L,U=values
    sols=[]
    for n1 in range(2,N+1):
        for d1 in range(1,n1):
            s1=(n1-d1)/n1
            if s1<=p-EPS:
                continue
            for n2 in range(2,n1-d1+1):
                near=round(n2*(1-p/s1))
                for d2 in range(max(1,near-1),min(n2-1,near+1)+1):
                    S=s1*(n2-d2)/n2
                    if not within(S,p):
                        continue
                    stages=[(n1,d1),(n2,d2)]
                    v,se=km(stages)
                    assert abs(v-S)<1e-12
                    if within(S-se,L) and within(S+se,U):
                        sols.append({'grouped_risk_event_pairs':stages,'S':S,'SE':se,'S_minus_SE':S-se,'S_plus_SE':S+se,
                                     'censor_before_first':N-n1,'censor_between_blocks':n1-d1-n2})
    assert sols
    first=min(sols,key=lambda x:(x['censor_before_first'],x['censor_between_blocks'],x['grouped_risk_event_pairs']))
    return {'matches_in_two_event_block_search':len(sols),'one_compatible_counterfactual':first}


def clip(s):
    return max(0,min(1,s))


def logistic(x):
    return 1/(1+exp(-x))


def measures(v):
    p,L,U=v
    l,h=p-EPS,p+EPS
    min_pv=min(l*(1-l),h*(1-h))
    max_pv=.25 if l<=.5<=h else max(l*(1-l),h*(1-h))
    base=sqrt(p*(1-p)/N)
    rounded_min=sqrt(min_pv/N)
    # Monotone transformations of S with delta-SE. Each derivative bound is
    # deliberately the minimum over the entire rounding interval of S.
    transforms={
        'plain':(lambda s:s,clip,lambda s:1,1),
        'log':(log, lambda x:clip(exp(x)),lambda s:1/s,1/h),
        'log_log':(lambda s:-log(-log(s)),lambda x:exp(-exp(-x)),
                   lambda s:-1/(s*log(s)), -1/(l*log(l))),
        'logit':(lambda s:log(s/(1-s)),logistic,lambda s:1/(s*(1-s)),1/max_pv),
        'arcsine_sqrt':(lambda s:asin(sqrt(s)),lambda x:sin(max(0,min(asin(1),x)))**2,
                        lambda s:1/(2*sqrt(s*(1-s))),1/(2*sqrt(max_pv))),
    }
    assert l>exp(-1)
    out={}
    for key,(g,gi,der,dmin) in transforms.items():
        d=der(p)*base
        equal=[gi(g(p)-Z*d),gi(g(p)+Z*d)]
        cons=[gi(g(h)-Z*dmin*rounded_min),gi(g(l)+Z*dmin*rounded_min)]
        rec={'tightest_unrounded_nominal_95_interval':equal,
             'largest_possible_lower_endpoint_and_smallest_possible_upper_endpoint_with_rounding':cons,
             'printed_interval_inside_both_conservative_limits':L-EPS>cons[0] and U+EPS<cons[1]}
        assert rec['printed_interval_inside_both_conservative_limits'],(key,rec)
        out[key]=rec
    w=(U-L)/2
    return {'reported_S_L_U':v,'SE_lower_bound_given_N88':base,'printed_half_width':w,
           'plain_95_half_width_lower_bound_given_N88':Z*base,
           'linear_SE_if_printed_half_width_used_95_critical':w/Z,
           'linear_min_N_assuming_printed_center_and_half_width':ceil(Z*Z*p*(1-p)/(w*w)),
           'linear_min_N_conservative_with_rounding':ceil(Z*Z*min_pv/((w+EPS)**2)),
           'confidence_transform_condition_checks':out,
           'one_SE_instead_of_1p96SE_compatibility_control':witnesses(v)}


TICKS={
    'A':([77,143,209.5,275.5,342,408,474.5,540.5],[46.5,115.5,184,253,321.5,390.5],(260,365),(192,256)),
    'B':([669.5,735.5,801.5,867,933,998.5,1064.5,1130.5],[48,116.5,185,253.5,321.5,390],(901,1022),(182,254)),
    'C':([75.5,164.5,254,343.5,432.5,522],[499,568.5,638,707.5,777.5,847],(190,350),(545,650)),
}


def plot(fig):
    m=np.asarray(Image.open(BytesIO(fig)).convert('L'))
    assert m.shape==(920,1147)
    ret={}
    for k,(X,Y,xc,yc) in TICKS.items():
        slope,start=np.polyfit(np.arange(len(X))*(12 if k=='C' else 6),X,1)
        factor,y0=np.polyfit(np.linspace(1,0,len(Y)),Y,1)
        y50=float(y0+.5*factor)
        ctr={}
        for gray in (100,125,150,175,200):
            pts={}
            for x in range(*xc):
                rows=np.where(m[yc[0]:yc[1],x]<gray)[0]+yc[0]
                if len(rows):
                    pts[x]=float(np.median(rows))
            rec={}
            if k!='C':
                # Find a sustained under-50% run and give a transition
                # range from the first apparent crossing through the run's
                # first well-below-half column.
                first=min(x for x in pts if all(i in pts and pts[i]>y50 for i in range(x,x+5)))
                stable=min(x for x in pts if all(i in pts and pts[i]>y50+4 for i in range(x,x+5)))
                rec['first_cross_and_stable_pixel_columns']=[first,stable]
                rec['crossing_annotation_month_range']=[float((first-start)/slope),float((stable-start)/slope)]
            for t in {'A':(20.8,24.),'B':(26.7,),'C':(24.,)}[k]:
                x=round(t*slope+start)
                rec[f't{t}_five_column_envelope']={
                  'x':x,'digitized_S':[float((pts[j]-y0)/factor) for j in range(x-2,x+3)]}
            ctr[str(gray)]=rec
        ret[k]={'x_tick_centres':X,'y_tick_centres':Y,'threshold_controls':ctr,'y_at_S_half':y50}
    return ret


def main():
    p=ArgumentParser()
    p.add_argument('--source-dir',type=Path)
    a=p.parse_args()
    with ThreadPoolExecutor() as ex:
        fs=dict(ex.map(lambda t:read(t,a.source_dir),FILES.items()))
    out={
      'article_DOI':'10.1002/cac2.12150','main_and_supplement_checks':texts(fs['article'],fs['supplement']),
      'pointwise_KM_CIs':{k:measures(v) for k,v in PS.items()},
      'published_KM_curve_pixel_controls':plot(fs['figure']),
      'synthetic_no_censor_equality_control':{
        'risk_event_counts':[(88,16),(72,28)],
        'KM_S':km([(88,16),(72,28)])[0],
        'calculated_Greenwood_SE':km([(88,16),(72,28)])[1],
        'algebraic_lower_bound_at_this_S':sqrt(.5*.5/88)},
      'counts_controls':{'ORR_57_over_88_pct':100*57/88,'interruption_or_reduction_union_31':20+19-8,
        'stopped_43_partition':sum([27,6,2,8]),'adverse_event_over_all_88_pct':100*6/88,
        'identifier_appearance_DOR_26p7_22p5_31p1':{'article_frontline':True,'article_ibrutinib':True,'supplement_S1B':True},
        'OS_table1_alternate_rate':.795}}
    a=out['synthetic_no_censor_equality_control']
    assert abs(a['calculated_Greenwood_SE']-a['algebraic_lower_bound_at_this_S'])<1e-12
    print(json.dumps(out,sort_keys=True,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
