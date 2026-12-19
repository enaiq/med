#!/usr/bin/env python3
"""Audit printed aggregate patient counts and primary figure provenance, without person-level extraction."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from math import erfc,log,sqrt
from pathlib import Path
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET
import json,re,shutil

import fitz
from PIL import Image
import numpy as np
import cv2 as cv

def text(e):
    return ' '.join(''.join(e.itertext()).split())

def xml(p):
    return ET.parse(p).getroot()

def tab(root,t):
    return [[text(c) for c in r] for r in root.find(f".//table-wrap[@id='{t}']/table").findall('.//tr')]

def body(r):
    return text(r.find('body'))

def count(s):
    return int(re.match(r'\s*(\d+)',s)[1])

def pdftext(path,k):
    with fitz.open(path) as d:
        return ' '.join(d[k-1].get_text().split())

def getnative(d,page,xref):
    assert xref in {x['xref'] for x in d[page-1].get_image_info(xrefs=True)},(page,xref)
    return np.asarray(Image.open(BytesIO(d.extract_image(xref)['image'])).convert('RGB'))

def native(path,page,xref):
    with fitz.open(path) as d:
        return getnative(d,page,xref)

def exact_round(n,d,t):
    return round(float(Fraction(n,d)*100),1)==t

def li(cache):
    r=xml(cache/'li21.xml'); b=body(r)
    n=188
    t=tab(r,'tbl2')
    events=int(next(row[1] for row in t if len(row)==3 and row[0]=='Yes'))
    assert n==int(re.search(r'N = (\d+)',t[0][1])[1]) and events==56
    assert 'from surgery to the date of relapse from MPT or the date of last follow-up' in b
    assert 'Kaplan–Meier method' in b or 'Kaplan-Meier method' in b
    m=re.search(r'31/56 \(55\.4%\) developed within 1 year, (\d+\.\d+)% recurred within 3 years, and (\d+\.\d+)% recurred within 5 years',b)
    assert m is not None
    def integer(p):
        v=[q for q in range(events+1) if exact_round(q,events,p)]
        assert len(v)==1
        return v[0]
    ene=[31,integer(float(m[1])),integer(float(m[2])),events]
    assert ene==[31,48,52,56] and 'range, 1–107 months' in b
    status=re.search(r'5-year cumulative RFS rate of the whole group was (\d+\.\d+)%, and the 10-year cumulative RFS rate was (\d+\.\d+)%',b)
    s5,s10=map(float,status.groups())
    p=pdftext(cache/'li21.pdf',4)
    assert '92.9%' in p and '77.5%' in p and '70.1%' in p
    bound=[round(100*(n-q)/n,7) for q in ene]
    cap=(n*(1-(Fraction(str(s5))-Fraction(1,20))/100)).__floor__()
    assert cap==42 and s5>bound[2] and s10<=bound[3]
    return dict(starting_n=n,all_recurrences=events,
                by_month={'12':ene[0],'36':ene[1],'60':ene[2],'120':ene[3]},
                no_delayed_entry_survival_upper_pct_by_month=dict(zip(('12','36','60','120'),bound)),
                printed_landmark_RFS_percentages={'60':s5,'120':s10},
                printed_60mo_rounding_max_event_count=cap,
                minimum_shortfall_in_number_of_events_if_printed_rate_correct=ene[2]-cap)

def wei(cache):
    r=xml(cache/'wei14.xml');b=body(r)
    t=tab(r,'cjc-33-10-492-t03')
    by={x[0]:[int(x[1]),float(x[6])] for x in t if x[0] in ('Benign','Borderline','Malignant')}
    assert by=={'Benign':[80,100.0],'Borderline':[63,92.0],'Malignant':[49,84.0]}
    assert 'Twelve patients with distant metastasis died, whereas the other 180 patients survived' in b
    assert 'median follow-up time was 72.8 months' in b and 'and 72.8 months (range, 7.1-171.5 months)' in b
    assert 'OS was defined from the date of surgery to the date of death' in b
    assert 'patients with malignant phyllodes tumors had a higher OS rate' in text(
        r.find(".//fig[@id='cjc-33-10-492-g003']/caption"))
    p=cache/'wei14.pdf'; paper8=pdftext(p,8)
    assert 'Histotype Benign Borderline Malignant' in paper8 and 'higher OS rate' in paper8
    assert '71.6 months' in pdftext(p,4) and '72.8 months' in pdftext(p,4)
    a=native(p,8,39).astype(np.int16)
    assert a.shape[:2]==(491,639)
    Y={}
    # Tick origins and ends of the 0–200 month, 0–100% ruler in the Figure 3A image object.
    x0,x200,y100,y0=35,214,14,203
    for tmo in (60,120):
        xloc=round(x0+(x200-x0)*tmo/200)
        box=a[9:70,xloc-1:xloc+2]
        R,G,B=np.moveaxis(box,2,0)
        masks=[(B-R>20)&(B-G>13),(R-B>22)&(G-B>14),(G-R>11)&(G-B>6)]
        sig=[np.median(np.where(m)[0]+9) for m in masks]
        assert sig[0]<sig[1]<sig[2]
        Y[str(tmo)]=[round(100*(y0-float(v))/(y0-y100),4) for v in sig]
    tt=tab(r,'cjc-33-10-492-t04')
    row=next(x for x in tt if x[0]=='Margin status')
    h=[float(row[ix].split()[0]) for ix in (2,4,6)]
    assert h==[4.530,2.581,2.507]
    assert 'HR = 4.767' in b and 'HR = 4.941' in b and '4.767' in pdftext(p,5) and '2.581' in pdftext(p,7)
    return dict(n=192,observed_deaths=12,printed_median_followup_months=72.8,
                printed_median_OS_months=72.8,
                common_unrounded_followup_median_guard_same_clock_OS_floor_pct=100*(1-12/96),
                tab3_5y_OS_pct_order_benign_borderline_malignant=[by[k][1] for k in ('Benign','Borderline','Malignant')],
                fig3A_aggregate_pixel_estimates_pct_order_benign_borderline_malignant=Y,
                printed_Fig3A_caption_says_malignant_higher=True,
                table4_margin_HR_order_LRFS_DMFS_OS=h,
                discussion_margin_HR_order_LRFS_DMFS_OS=[4.530,4.767,4.941])

def figure_at(d,k,label):
    p=d[k-1]
    near=next(b for b in p.get_text('blocks') if (' '.join(b[4].split())).startswith(label+'.'))
    c=' '.join(near[4].split())
    imgs=[i for i in p.get_image_info(xrefs=True) if i['bbox'][3]<near[1] and near[1]-i['bbox'][3]<30]
    assert len(imgs)==1,(k,label)
    i=imgs[0]; a=getnative(d,k,i['xref'])
    return i,a,c

def pathologica(cache):
    r=xml(cache/'review22.xml')
    assert '10.5732/cjc.014.10048' in text(r.find(".//ref[@id='ref22']"))
    c4=text(r.find(".//fig[@id='fig004']/caption"))
    assert 'the malignant phyllodes tumor shown in Figure 1' in c4
    F={}
    refpix=None
    for fin,xref in [('review22.pdf',244),('patho-publisher.pdf',241)]:
        with fitz.open(cache/fin) as d:
            i,a,f1=figure_at(d,3,'Figure 1')
            j,b,f3=figure_at(d,5,'Figure 3')
            h,e,_=figure_at(d,4,'Figure 2')
            k,g,_=figure_at(d,5,'Figure 4')
            assert 'benign phyllodes tumor' in f1 and 'malignant phyllodes tumor' in f3
            assert i['xref']==j['xref']==xref and i['digest']==j['digest'] and np.array_equal(a,b)
            assert all(i['digest']!=c['digest'] for c in (h,k))
            assert a.shape==(958,2031,3)
            if refpix is not None:assert np.array_equal(a,refpix)
            refpix=a
            F[fin]=dict(repeated_image_xref=xref,page_and_figure=[[3,1],[5,3]],
                   image_positions_pdf_points=[[round(v,4) for v in o['bbox']] for o in (i,j)],
                   distinct_control_xrefs=[h['xref'],k['xref']],
                   source_RGB_width_height=[a.shape[1],a.shape[0]],
                   decoded_RGB_sha256=sha256(a.tobytes()).hexdigest())
    def resized(im):
        return np.asarray(im.convert('RGB').resize((310,149),Image.Resampling.LANCZOS),dtype=np.int16)
    ref=resized(Image.fromarray(refpix))
    web={}
    for f in ('patho-html-g1.jpg','patho-html-g3.jpg','review22-g001.jpg','review22-g003.jpg'):
        with Image.open(cache/f) as p:
            web[f]=dict(native_size=list(p.size),
                        mean_abs_difference_from_repeated_pdf_on_fixed_8bit_RGB_grid=round(float(np.abs(ref-resized(p)).mean()),6))
    assert web['patho-html-g1.jpg']['mean_abs_difference_from_repeated_pdf_on_fixed_8bit_RGB_grid']>30
    assert web['patho-html-g3.jpg']['mean_abs_difference_from_repeated_pdf_on_fixed_8bit_RGB_grid']<10
    return dict(pdf_versions=F,web_jpgs_and_pngs=web,pdf_affected_panel_count=6,
                web_Fig4_caption_points_to_Fig1_as_malignant=True,
                citation_to_Chinese_CJC_2014=22)

def z22(cache):
    r=xml(cache/'z22.xml'); b=body(r); abstract=text(r.find('.//abstract'))
    assert 'in this cohort' in abstract.lower() and 'all the primary tumours were absent of recognisable stromal hypercellularity and leaf-like structures' in abstract
    assert 'Both primary and recurrent tumours of 12 cases typically exhibited features' in b
    assert 'Fifty-two female patients diagnosed with PT after local recurrence' in b
    assert 'Forty-four of these patients were from our own institution' in b
    assert 'we collected 50 cases of typical fibroadenoma' in b
    t=tab(r,'Tab2')
    n=[int(re.search(r'N = (\d+)',x)[1]) for x in t[1][:6]]
    assert n==[3,8,20,5,4,12]
    i=next(i for i,x in enumerate(t) if x[0]=='Leaf-like fronds')
    leaf=[count(x) for x in t[i+2][1:7]]
    assert sum(n)==52 and leaf==[0,0,0,0,0,12] and sum(n[:5])==40
    s=tab(r,'Tab5')
    row=lambda k:next(o for o in s if o[0].startswith(k))
    CD=[count(row(g)[2]) for g in ('Epithelioid feature','Myxoid feature')]
    assert CD==[1,1] and 'PTs with epithelioid feature were negative for CD34' in b
    assert 'with the exception of PTs with myxoid feature which did not' in b
    ca=text(r.find(".//fig[@id='Fig6']/caption"))
    assert 'obvious in both primary (a and b) and recurrent tumours (c and d)' in ca
    assert 'recognisable stromal' in pdftext(cache/'z22.pdf',1)
    assert 'Both primary and recurrent tumours of 12 cases' in pdftext(cache/'z22.pdf',6)
    assert 'leaf fronds are obvious in both primary' in pdftext(cache/'z22.pdf',10)
    assert 'Epithelioid feature (%) N = 3 1 (33.3%)' in pdftext(cache/'z22.pdf',12)
    return dict(paired_patients=52,clinical_centers_n=[44,8],classic_primary_with_leaf_like_fronds=sum(leaf),
                five_atypical_subtype_counts=n[:-1],typical_FAs_comparator_count=50,
                CD34_positive_epi_and_myxoid=[CD[0],CD[1]],CD34_group_sizes=[3,5])

B={'Z22_F6a':('z22.pdf',10,87,(55,165,688,532)),
   'Z22_F6b':('z22.pdf',10,87,(810,165,1440,532)),
   'Z22_F6c':('z22.pdf',10,87,(55,945,688,1267)),
   'Z22_F6d':('z22.pdf',10,87,(810,945,1440,1267)),
   'Z22_F4a':('z22.pdf',8,73,(55,184,690,565)),
   'Z22_F4b':('z22.pdf',8,73,(808,184,1445,565)),
   'Z22_F4c':('z22.pdf',8,73,(55,1000,690,1386)),
   'Z22_F4d':('z22.pdf',8,73,(808,1000,1445,1386)),
   'Z22_F3b':('z22.pdf',7,64,(556,112,927,346)),
   'Z22_F3e':('z22.pdf',7,64,(556,700,927,933)),
   'Wei_F2a':('wei14.pdf',3,15,(13,12,202,149)),
   'Wei_F2b':('wei14.pdf',3,15,(229,12,422,149)),
   'Wei_F2c':('wei14.pdf',3,15,(445,12,637,149))}
def histo(cache):
    cv.setNumThreads(1);cv.setRNGSeed(87461)
    src={}; im={}
    for k,(f,p,r,(a,b,c,d)) in B.items():
        if (f,p,r) not in src:src[f,p,r]=native(cache/f,p,r)
        im[k]=cv.cvtColor(src[f,p,r][b:d,a:c],cv.COLOR_RGB2GRAY)
    def feature(v):
        k,d=cv.SIFT_create(nfeatures=650).detectAndCompute(v,None)
        return np.array([q.pt for q in k],dtype=np.float32),d
    feat={k:(feature(i),feature(np.fliplr(i).copy())) for k,i in im.items()}
    m=cv.BFMatcher(cv.NORM_L2)
    def nn(d,e):
        return {(one.queryIdx,one.trainIdx) for p in m.knnMatch(d,e,k=2)
                if len(p)==2 for one,two in [p] if one.distance<.72*two.distance}
    def aligned(a,b):
        u,x=a;v,y=b
        if x is None or y is None or min(len(x),len(y))<2:return 0
        q=sorted(nn(x,y)&{(b,a) for a,b in nn(y,x)})
        if len(q)<4:return 0
        j,k=np.array(q).T
        M,r=cv.estimateAffinePartial2D(u[j],v[k],method=cv.RANSAC,ransacReprojThreshold=3,maxIters=2000,confidence=.99)
        return int(r.sum()) if M is not None else 0
    out={(a,b):max(aligned(feat[a][0],o) for o in feat[b]) for a,b in combinations(im,2)}
    origin=im['Z22_F6a']
    mov=cv.warpAffine(origin,cv.getRotationMatrix2D((origin.shape[1]/2,origin.shape[0]/2),12,.91),
                       (origin.shape[1],origin.shape[0]))
    mov=cv.convertScaleAbs(mov[23:-20,28:-23],alpha=.93,beta=9)
    pos=aligned(feat['Z22_F6a'][0],feature(mov))
    assert pos>=12
    return dict(selected_fields=len(B),pairs=len(out),threshold=12,max_distinct_pair_inliers=max(out.values()),
                pairs_at_threshold=sum(n>=12 for n in out.values()),
                flagged_labels_if_any=[list(k) for k,n in out.items() if n>=12],
                same_field_control_inliers=pos)

def shen(cache):
    x=xml(cache/'shen25.xml'); b=body(x); a=text(x.find('.//abstract'))
    assert '19/196' in a and '20/196' in b and 'median follow-up of 79' in a and 'median follow-up time was 89.7 months' in b
    assert 'median follow-up of 42 months' in b
    assert '0.49 to 1.59; p=0.03' in b and '0.49 to 1.59; p=0.67' in b
    assert '(19/196)' in pdftext(cache/'shen25.pdf',1) and '(20/196)' in pdftext(cache/'shen25.pdf',4)
    assert '0.2803 to 1.179' in pdftext(cache/'shen25.pdf',5)
    t=tab(x,'T3')
    mi=next(r for r in t if r[0]=='<5' and len(r)==6)
    sz=next(r for r in t if r[0]=='≤5cm' and len(r)==6)
    assert mi[2:] == ['0.57','0.2803 to 1.179','4.63','0.03']
    assert sz[2:] == ['0.88','0.4904 to 1.591','0.18','0.67']
    pp=lambda z,l,h: erfc(abs(log(z))/((log(h)-log(l))/(2*1.95996398454))/sqrt(2))
    return dict(whole_cohort=333,benign=196,abstract_recurrence_by_grade=[19,18,11],
                results_recurrence_by_grade=[20,18,11],median_followup_printed_months=[79,89.7,42],
                tumor_size_table_OR_CI_P=[.88,[.4904,1.591],.67],
                mitoses_table_OR_CI_P=[.57,[.2803,1.179],.03],
                mitoses_body_OR_CI_P=[.88,[.49,1.59],.03],
                two_sided_log_Wald_P_from_body_repeated_OR_and_CI=round(pp(.88,.49,1.59),7),
                two_sided_chisq_df1_P_from_table_mitoses_chisq=round(erfc(sqrt(4.63/2)),7))

def main():
    p=ArgumentParser()
    p.add_argument('--cache',type=Path,default=Path('./cache'))
    p.add_argument('--out',type=Path,default=Path('./results.json'))
    p.add_argument('--offline',action='store_true')
    a=p.parse_args();a.cache.mkdir(parents=True,exist_ok=True)
    sources=json.loads(Path(__file__).with_name('sources.json').read_text())
    for s in sources['files']:
        f=a.cache/s['file']
        if not f.exists():
            if a.offline:raise FileNotFoundError(f)
            with urlopen(Request(s['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=55) as src, f.open('wb') as dst:
                shutil.copyfileobj(src,dst)
        assert f.stat().st_size==s['bytes'] and sha256(f.read_bytes()).hexdigest()==s['sha256'],f
    d=dict(tianjin_li2021=li(a.cache),cjc_wei2014=wei(a.cache),
           downstream_pathologica2022=pathologica(a.cache),paired_shenzhen_z22=z22(a.cache),
           shengjing_shen25=shen(a.cache),limited_histo_screen=histo(a.cache))
    a.out.write_text(json.dumps(d,ensure_ascii=False,sort_keys=True,indent=2)+'\n',encoding='utf-8')

if __name__=='__main__':main()
