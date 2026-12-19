#!/usr/bin/env python3
"""Recompute aggregate published denominators, exact tests and figures. Original sources stay local."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from datetime import date
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from math import comb
from pathlib import Path
from statistics import median, mean
from subprocess import check_output
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
import calendar
import json
import re

import cv2 as cv
import fitz
import numpy as np
from PIL import Image


def norm(e):
    return ' '.join(''.join(e.itertext()).split())


def nsxml(p):
    return ET.parse(p).getroot()


def body_text(r):
    return norm(r.find('./body'))


def statistic(r, table_id):
    t=r.find(f".//table-wrap[@id='{table_id}']/table")
    return [[norm(c) for c in tr] for tr in t.findall('.//tr')]


def fisher(a,b,c,d):
    N=a+b+c+d; M=a+c; n=a+b
    z={j:comb(M,j)*comb(N-M,n-j) for j in range(max(0,n-(N-M)),min(n,M)+1)}
    den=comb(N,n)
    return dict(two_sided=round(sum(x for x in z.values() if x <= z[a])/den,9),
                greater_one_sided=round(sum(x for i,x in z.items() if i>=a)/den,9))


def exact_pairs(gain,loss):
    n=gain+loss
    return min(Fraction(1),2*sum(Fraction(comb(n,i),2**n) for i in range(min(gain,loss)+1)))


def huo(xml,pdf):
    src=nsxml(xml)
    a=body_text(src)
    assert '33 to 52 years' in a and '213 AGCT patients' in a and 'recurrence <5 years' in a
    t={r[0]:r[1:] for r in statistic(src,'T1') if len(r)==7}
    x=list(map(int,t['Age (years)']))
    times=list(map(int,t['First relapse time (months)']))
    obs=list(map(int,t['Total follow-up time (months)']))
    assert len(x)==6 and all(y<60 for y in times) and min(x)==31
    with fitz.open(pdf) as d:
        assert any('33 to 52' in p.get_text() for p in d)
        assert 'Age (years)' in d[1].get_text()
    return dict(parent_cohort=213,early_recurrence_case_count=len(x),
                prose_age_range=[33,52],table1_age_range=[min(x),max(x)],
                age_values_below_printed_min=sum(a<33 for a in x),
                control_first_recurrence_month_range=[min(times),max(times)],
                control_followup_month_range=[min(obs),max(obs)],
                control_followup_month_mean=mean(obs))


def encoded_article(p):
    text=p.read_text(encoding='utf-8')
    for a,b in [('003C','<'),('003E','>'),('002F','/'),('0026','&')]:
        text=text.replace('\\u'+a,b)
    return text.replace(r'\n','\n').replace(r'\"','"')


def chinese_single_case(p):
    raw=encoded_article(p)
    b=re.search(r'<body>.*?</body>',raw,re.S).group()
    # This extraction keeps only time-difference results, not source dates or demographic rows.
    assert '指本次复发距上次治疗结束的间隔时间' in b
    # The encased article has HTML entities; lxml.html is tolerant of the publisher's xlink markup.
    from lxml import html
    t=html.fromstring(b)
    tr=[(norm(x[0]),norm(x[1])) for x in t.xpath('.//tbody/tr')]
    assert tr[0]==('第1次','5.9') and tr[1]==('第2次','3.7') and tr[-1]==('第8次','0.7')
    paragraphs=[' '.join(q.text_content().split()) if hasattr(q,'text_content') else norm(q)
                for q in t.xpath('.//p[not(ancestor::table-wrap)]')]
    dateset=r'(\d{4})年(\d{1,2})月(?:(\d{1,2})日)?'
    def interval(token, prefix=''):
        m=re.search(prefix+dateset,token)
        y,mon=map(int,m.groups()[:2]); day=m[3]
        return (date(y,mon,int(day) if day else 1),
                date(y,mon,int(day) if day else calendar.monthrange(y,mon)[1]))
    def choose(w):
        return next(s for s in paragraphs if w in s)
    def years(start,end):
        return [round((end[0]-start[1]).days/365.2425,6),
                round((end[1]-start[0]).days/365.2425,6)]
    init_par=choose('左侧卵巢AGCT')
    rec1=choose('考虑AGCT复发（第1次）')
    rec2=choose('考虑AGCT复发（第2次）')
    rec7=choose('考虑AGCT复发（第7次）')
    rec8=choose('考虑AGCT复发（第8次）')
    x=years(interval(init_par,'末次化疗日期为'),interval(rec1))
    control2=years(interval(rec1,'末次化疗日期为'),interval(rec2))[0]
    m=re.search(r'(\d+)月(\d+)日[^。]{0,14}开腹探查术',rec7)
    year7=int(re.findall(r'(\d{4})年',rec7[:m.start()])[-1])
    day7=date(year7,int(m[1]),int(m[2]))
    control8=years((day7,day7),interval(rec8))[0]
    assert 5.16<x[0]<x[1]<5.34 and round(control2,1)==3.7 and round(control8,1)==.7
    return dict(first_printed_years=5.9,first_per_footnote_bounded_years=x,
                reference_control_second_years=control2,reference_control_eighth_years=control8)


def native(path,page,xref):
    with fitz.open(path) as d:
        assert any(x[0]==xref for x in d[page-1].get_images(full=True))
        b=d.extract_image(xref)['image']
    return np.array(Image.open(BytesIO(b)).convert('RGB'))


def gu(xml,pdf):
    root=nsxml(xml); body=body_text(root)
    for s in ('the median OS‐R was 79 months','median PFS‐R was 33 months','94.9%','87.9%','49.9%'):
        assert s in body,s
    table=statistic(root,'aogs14558-tbl-0002')
    dd=[r[0] for r in table]
    i=dd.index('Recurrency times')
    j=dd.index('First recurrence pattern')
    freq={int(k):int(n) for k,n,_ in table[i+1:j]}
    assert sum(freq.values())==70
    recurrence=sum(k*n for k,n in freq.items())
    three_or_more=sum(n for k,n in freq.items() if k>=3)
    assert (recurrence,three_or_more)==(181,35)
    i=dd.index('Disease status at last follow‐up')
    response_table={k:int(n) for k,n,_ in table[i+1:]}
    draw=native(pdf,6,74)
    assert draw.shape==(2298,2555,3)
    x0,x288,y100,y0=207,1103,98,1015
    pixpermonth=(x288-x0)/288
    y50=round((y0+y100)/2)
    def line(rgb,low,high):
        B=np.max(abs(draw[:1020,:1104].astype(np.int16)-np.array(rgb)),axis=2)<=7
        q=np.flatnonzero(B[y50-1:y50+2,low:high].any(0))+low
        assert len(q)>3
        def level(time):
            x=round(x0+time*pixpermonth)
            p=np.where(B[85:1006,x])[0]+85
            assert len(p)>2
            return round((y0-float(np.median(p)))/(y0-y100),5)
        return dict(median_month=round((float(np.median(q))-x0)/pixpermonth,4),
                    crossing_span_px=[int(q[0]),int(q[-1])],
                    estimated_fraction_at_month={str(t):level(t) for t in (60,79,120)})
    blue=line((97,156,255),755,935)
    red=line((248,118,109),280,430)
    assert 212<blue['median_month']<214 and 43<red['median_month']<45
    sw=native(pdf,5,59)
    assert sw.shape==(1674,1965,3)
    # Count only the 70 bars; do not extract labels or reproduce individual timelines.
    im=sw[:1545,205:1590]
    sat=im.max(2).astype(int)-im.min(2).astype(int)>60
    rr=np.flatnonzero((sat[:,:95].sum(1)>=75)&(np.arange(sat.shape[0])>=8))
    groups=[z for z in np.split(rr,np.flatnonzero(np.diff(rr)!=1)+1) if len(z)>=4]
    assert len(groups)==70
    bands=((690,718),(761,791),(830,866),(903,942))
    anchors=np.array([np.median(sw[a:b,1696:1716].reshape(-1,3),axis=0) for a,b in bands])
    order=('CR','PR','SD','PD')
    swatch=Counter()
    lengths=[]; min_margin=float('inf')
    for g in groups:
        row=int(np.median(g))
        shade=np.median(sw[row-2:row+3,210:292].reshape(-1,3),axis=0)
        dist=((anchors-shade)**2).sum(1)**.5
        second=np.median(sw[row-2:row+3,220:265].reshape(-1,3),axis=0)
        k=int(np.argmin(dist))
        assert k==int(np.argmin(((anchors-second)**2).sum(1)))
        dst=np.sort(dist)
        min_margin=min(min_margin,float(dst[1]-dst[0]))
        swatch[order[k]]+=1
        xx=np.flatnonzero(sat[row-2:row+3].any(0))[-1]+205
        lengths.append((xx-198)*400/(1587-198))
    assert swatch==dict(CR=27,PR=12,SD=9,PD=22)
    assert response_table==dict(CR=29,PR=7,SD=7,PD=27)
    minimum_reallocations=sum(abs(swatch[k]-response_table[k]) for k in order)//2
    assert minimum_reallocations==7
    return dict(n=70,table2_weighted_recurrence_count=recurrence,
                table2_three_or_more_count=three_or_more,
                table2_three_or_more_pct=three_or_more*100/70,
                printed_three_or_more_pct=49.9,
                plot2=dict(duration_numeric_min=round(min(lengths),4),
                           duration_numeric_median=round(median(lengths),4),
                           duration_numeric_max=round(max(lengths),4),
                           swatch_response_counts=dict(swatch), table2_response_counts=response_table,
                           minimum_label_changes_at_equal_denominator=minimum_reallocations,
                           min_second_choice_distance_margin_RGB=round(min_margin,4)),
                plot3A=dict(OS_R=blue,PFS_R=red,body_OS_R_median=79,body_PFS_R_median=33,
                            body_OS_R_60_120mo=[.949,.879],body_PFS_R_60_120mo=[.293,.113]))


def paula(xml,pdf,domestic_review):
    r=nsxml(xml); h=body_text(r)
    t=statistic(r,'T2')
    assert '18/28' in h and '5/19' in h and any(q[3]=='0.434' for q in t if len(q)>3)
    assert re.search(r'<ref id="R35">(?:(?!</ref>).)*10\.1038/s41379-020-0514-3',encoded_article(domestic_review),re.S)
    # Fixed printed page/columns. IDs are held in memory for paired counting and omitted from output.
    text=check_output(['pdftotext','-f','4','-l','4','-layout',str(pdf),'-'],text=True)
    assert 'Supplementary Table S1' in text
    records=[]
    for ln in text.splitlines():
        m=re.search(r'\b(aGCT\d+[A-Z]?-\w+)\s+(Primary tumor|Matched Recurrence|Disseminated|Recurrence)\s+.*?\s(IMPACT|Sanger)\s+C134W\s+(C228T|C250T|WT)\b',ln)
        if m:
            specimen,role,assay,result=m.groups()
            donor=re.match(r'aGCT\d+',specimen)[0]
            records.append((donor,role,result!='WT',assay))
    assert len(records)==47 and len({x[0] for x in records})==38
    by=defaultdict(dict)
    for donor,role,positive,assay in records:
        g='primary' if role=='Primary tumor' else 'recurrence'
        assert g not in by[donor]
        by[donor][g]=(positive,assay)
    z=Counter((row['primary'][0],row['recurrence'][0]) for row in by.values() if len(row)==2)
    assert z==Counter({(True,True):3,(False,True):2,(True,False):0,(False,False):4})
    AG=Counter((g,p,assay) for items in by.values() if len(items)==1 for g,(p,assay) in items.items())
    primary=sum(n for (g,p,a),n in AG.items() if g=='primary' and p)
    recurrence=sum(n for (g,p,a),n in AG.items() if g=='recurrence' and p)
    un1=sum(n for (g,p,a),n in AG.items() if g=='primary')
    un2=sum(n for (g,p,a),n in AG.items() if g=='recurrence')
    assert (primary,un1,recurrence,un2)==(2,10,13,19)
    assays={assay:dict(n=sum(n for (_g,_t,a),n in AG.items() if _g=='recurrence' and a==assay),
                       positive=sum(n for (_g,p,a),n in AG.items() if _g=='recurrence' and p and a==assay))
            for assay in ('IMPACT','Sanger')}
    return dict(total_tumor_samples=len(records),unique_donors=len(by),same_donor_pairs=sum(z.values()),
                independent_specimen_assumption_p=fisher(18,10,5,14)['two_sided'],
                reported_specimen_p=.017, reported_primary_subset_p=.434,
                primary_subset_standard_exact=fisher(3,6,2,8),
                matched_aggregate=dict(both_positive=z[True,True],gain=z[False,True],loss=z[True,False],
                                       both_negative=z[False,False],
                                       exact_p=decimal(exact_pairs(z[False,True],z[True,False]))),
                unmatched_primary={'positive':primary,'n':un1},
                unmatched_recurrence={'positive':recurrence,'n':un2,'assays':assays},
                unmatched_exact_p=fisher(recurrence,un2-recurrence,primary,un1-primary)['two_sided'],
                unmatched_single_assay_IMPACT_exact_p=fisher(5,5,2,5)['two_sided'],
                primary_Chinese_review_reference=35)


def decimal(q):
    return round(float(q),9)


XY={
 'H18-1B':('huo18.pdf',3,74,(510,24,950,343)),
 'H18-1C':('huo18.pdf',3,74,(25,410,460,729)),
}
for k,xc,top,bot in [('A',49,66,344),('B',1047,66,344),('C',49,762,1038),
                      ('D',1047,762,1040),('E',49,1460,1740)]:
    XY[f'P20-4{k}-P']=('paula20.pdf',9,162,(xc+18,top+18,xc+308,top+218))
    XY[f'P20-4{k}-R']=('paula20.pdf',9,162,(xc+18,bot+18,xc+308,bot+218))


def histology(paths):
    cv.setNumThreads(1); cv.setRNGSeed(0)
    pattern=cv.SIFT_create(nfeatures=500)
    images={}
    native_cache={}
    for label,(f,p,x,box) in XY.items():
        if (f,p,x) not in native_cache:
            native_cache[f,p,x]=cv.cvtColor(native(paths[f],p,x),cv.COLOR_RGB2GRAY)
        a,b,c,d=box
        images[label]=native_cache[f,p,x][b:d,a:c]
        assert len(images[label])==d-b and images[label].shape[1]==c-a
    images['simulated_same_region']=cv.flip(cv.resize(images['H18-1B'][35:-25,35:-60],
                       None,fx=.78,fy=.78,interpolation=cv.INTER_AREA),1)
    feat={(i,flip):pattern.detectAndCompute(cv.flip(im,1) if flip else im,None)
          for i,im in images.items() for flip in (False,True)}
    bm=cv.BFMatcher(cv.NORM_L2)
    def one(i,j,flip):
        ka,da=feat[i,False];kb,db=feat[j,flip]
        ff={x.queryIdx:x.trainIdx for x,y in bm.knnMatch(da,db,k=2) if x.distance<.73*y.distance}
        rr={x.queryIdx:x.trainIdx for x,y in bm.knnMatch(db,da,k=2) if x.distance<.73*y.distance}
        ms=[(a,b) for a,b in ff.items() if rr.get(b)==a]
        if len(ms)<3:
            return (0,len(ms))
        a=np.float32([ka[x].pt for x,y in ms]); b=np.float32([kb[y].pt for x,y in ms])
        model,inliers=cv.estimateAffinePartial2D(a,b,method=cv.RANSAC,
                              ransacReprojThreshold=2,maxIters=2000,confidence=.995)
        return (int(inliers.sum()) if model is not None else 0,len(ms))
    def pair(i,j):
        g,m=max(one(i,j,f) for f in (False,True))
        return dict(panels=[i,j],inliers=g,mutual_ratio_matches=m)
    res=[pair(a,b) for a,b in combinations(XY,2)]
    positive=pair('H18-1B','simulated_same_region')
    assert positive['inliers']>35
    return dict(native_panels=len(XY),pairs=len(res),cross_publication_pairs=20,
                paired_figure_P_and_R_comparisons=5,screen_threshold=12,positive=positive,
                max_original_inliers=max(x['inliers'] for x in res),pair_scores=res)


def main():
    ap=ArgumentParser()
    ap.add_argument('--cache',type=Path,required=True)
    ap.add_argument('--offline',action='store_true')
    ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    args.cache.mkdir(exist_ok=True,parents=True)
    manifest=json.loads(Path(__file__).with_name('sources.json').read_text())
    p={}
    for row in manifest['download_files']:
        f=args.cache/row['file']
        if not f.exists() and not args.offline:
            with urlopen(Request(row['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=60) as fd:
                f.write_bytes(fd.read())
        b=f.read_bytes()
        assert len(b)==row['bytes'] and sha256(b).hexdigest()==row['sha256'],f.name
        p[row['file']]=f
    out={'Huo_2018':huo(p['huo18.xml'],p['huo18.pdf']),
         'Cong_2024':chinese_single_case(p['med24.html']),
         'Gu_2023':gu(p['gu23.xml'],p['gu23.pdf']),
         'Da_Cruz_Paula_2020':paula(p['paula20.xml'],p['paula20-supp.pdf'],p['liu23.html']),
         'histology_screen':histology(p)}
    args.out.write_text(json.dumps(out,sort_keys=True,ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':
    main()
