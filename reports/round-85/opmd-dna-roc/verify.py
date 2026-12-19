#!/usr/bin/env python3
"""Aggregate-only audit of Li/Zhou et al. CBM 2021 (OPMD; PMC8330543).

Requires Python >=3.10, numpy, scipy, Pillow, PyMuPDF.
python verify.py [--source-dir DIRECTORY] > rerun.json
The WHO HTML includes request variable fields; stable displayed registry labels
are verified separately from the hashed publisher copies.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from html import unescape
from io import BytesIO
from itertools import accumulate
import json
import math
from pathlib import Path
import re
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET

import fitz
import numpy as np
from PIL import Image
from scipy.stats import binomtest, fisher_exact, norm


ARCHIVE = 'https://pmc-oa-opendata.s3.amazonaws.com/'
SOURCES = {
    'formal': ('PMC8330543.1.xml', ARCHIVE+'PMC8330543.1/PMC8330543.1.xml',
               '941180b7ddc218e500af5b3e3111c9053e064a81a30da383437e56475236985f'),
    'pdf': ('PMC8330543.1.pdf', ARCHIVE+'PMC8330543.1/PMC8330543.1.pdf',
            '188614e50fb8371b49b28d2198f77bf12e6002bae27be6cf81cc2d3fb6f2f698'),
    'supplement': ('cbm-18-763-s001.pdf', ARCHIVE+'PMC8330543.1/cbm-18-763-s001.pdf',
                   '10ce3323a003186648cb3462e463c9cb333adf53ef40643153c7fe4d13ce8de1'),
    'tang': ('PMC9201530.1.xml', ARCHIVE+'PMC9201530.1/PMC9201530.1.xml',
             '9d409ce41632d1acea491ddca7b1f17c14809900045cdfd98884cf4ffec02978'),
    'earlier': ('PMC7476813.1.xml', ARCHIVE+'PMC7476813.1/PMC7476813.1.xml',
                'a1b1b13cdbad5cf0824d3fbbaa7af5b34244d472007d0e095575ab19563ddb6f'),
    'registry': ('who-17013359.html',
                 'https://trialsearch.who.int/Trial2.aspx?TrialID=ChiCTR-DDD-17013359', None),
}
VAR_LABELS = [
    ('age', 'Age group (years)', '≤ 60', '> 60'),
    ('gender', 'Gender', 'Female', 'Male'),
    ('smoking', 'Smoking', 'Never', 'Past/present'),
    ('alcohol', 'Alcohol drinking', 'Never', 'Past/present'),
    ('site', 'Lesion site', 'Others', 'Lateral/ventral tongue'),
    ('type', 'Lesion type', 'Homogenous', 'Non-homogenous'),
    ('DNA', 'DNA aueuploidy', 'DI < 3.5', 'DI ≥ 3.5'),
]
SCORES_CENTS = [0, 197, 203, 257, 400, 454, 460, 657]
# Numeric labels printed next to the score points in the original PDF Figure 2A.
Y_J_CENTS = [0, 54, 64, 73, 80, 72, 53, 41]


def load_one(pair, directory):
    key, (name, url, sha) = pair
    if directory:
        b = (directory/name).read_bytes()
    else:
        for i in range(3):
            try:
                with urlopen(Request(url, headers={'User-Agent': 'Mozilla/5.0'}), timeout=16) as f:
                    b = f.read()
                break
            except OSError:
                if i == 2:
                    raise
    if sha:
        assert sha256(b).hexdigest() == sha, name
    return key, b


def compact(s):
    return ' '.join(s.split())


def tf(x):
    return compact(''.join(x.itertext()))


def rows(x, tid):
    return [[tf(c) for c in tr] for tr in x.findall('.//table-wrap[@id="'+tid+'"]//tr')]


def leading(s):
    return int(re.match(r'\d+', s).group())


def number(s):
    m = re.search(r'n\s*=\s*(\d+)', s)
    return int(m.group(1))


def cnf(root, tid):
    r = rows(root, tid)
    P, N = number(r[0][2]), number(r[0][1])
    a = {}
    for label, i in [('DNA', 1), ('risk', 3)]:
        hi, lo = r[i:i+2]
        fp,tp,tn,fn = number(hi[1]),number(hi[2]),number(lo[1]),number(lo[2])
        assert tp+fn == P and tn+fp == N
        a[label] = fp,tp,tn,fn
    return a


def stat4(m):
    fp,tp,tn,fn = m
    n,p = tn+fp,tp+fn
    r,s = Fraction(tp,p),Fraction(tn,n)
    acc = Fraction(tp+tn,p+n)
    auc = (r+s)/2
    return {
        'event_n': p, 'non_event_n': n, 'fp_tp_tn_fn': list(m),
        'sensitivity': float(r), 'specificity': float(s),
        'PPV': tp/(tp+fp), 'NPV': tn/(tn+fn), 'accuracy': float(acc),
        'youden': float(r+s-1), 'literal_methods_accuracy_minus_one': float(acc-1),
        'binary_score_auc': float(auc),
        'binary_score_auc_fraction': str(auc),
        'sensitivity_clopper_pearson_95': list(binomtest(tp,p).proportion_ci()),
        # Count pairs locked by the dichotomy; finer scores could rank pairs within each bin.
        'continuous_auc_bounds_given_only_cutpoint': [tp*tn/(p*n),1-fn*fp/(p*n)]
    }


def table1(root):
    r = rows(root, 'tb001')
    result={}
    for key,lbl,left,right in VAR_LABELS:
        i = [j for j,x in enumerate(r) if x[0]==lbl][0]
        a,b,c = r[i:i+3]
        assert b[0]==left and c[0]==right
        N0,P0,N1,P1 = [leading(s) for s in b[1:3]+c[1:3]]
        R = N0*P1/(P0*N1)
        se = math.sqrt(sum(1/x for x in (N0,P0,N1,P1)))
        ci = [math.exp(math.log(R)+k*norm.ppf(.975)*se) for k in (-1,1)]
        obs = [float(t) for t in re.findall(r'\d+\.\d+', c[3])]
        assert len(obs)==3
        result[key] = {
            'arm_x_event_non_event_order_N0_P0_N1_P1':[N0,P0,N1,P1],
            'printed_univariate_or_ci':obs, 'printed_univariate_p':a[3],
            'cross_product_or':R,'standard_wald95':ci,
            'wald_p':float(2*norm.sf(abs(math.log(R)/se))),
            'fisher_two_sided_p':float(fisher_exact([[N0,P0],[N1,P1]]).pvalue),
        }
    return result


def histograms(n,a,b,c,h):
    # Counts in the eight score bins ordered by increasing score. a,b,c are
    # margins for feature flags 1,2,3, h is the sum of the bins at score >=4.
    for z in range(max(0, a+b+c-n-h), h+1):
        ulo,vlo,wlo=[max(0,h-v) for v in (c,b,a)]
        for u in range(ulo,h-z-vlo-wlo+1):
            for v in range(vlo,h-z-u-wlo+1):
                w=h-z-u-v
                h8=(n+h+z-a-b-c,a-h+w,b-h+v,c-h+u,u,v,w,z)
                assert min(h8)>=0 and sum(h8)==n
                yield h8


def tails(v):
    return tuple(reversed(tuple(accumulate(reversed(v)))))


def auc_num(p,n):
    return sum(x*(2*sum(n[:i])+n[i]) for i,x in enumerate(p))


def score_recon(margins, training_arms, orig_auc):
    fp,tp,tn,fn = training_arms['risk']
    P,N = tp+fn,tn+fp
    n, p = [], []
    for field in ['site','type','DNA']:
        m = margins[field]['arm_x_event_non_event_order_N0_P0_N1_P1']
        n.append(m[2]); p.append(m[3])
    pos=[(g,tails(g)) for g in histograms(P,*p,tp)]
    assert len(pos)==10
    feasible = []
    kept = []
    for hn in histograms(N,*n,fp):
        nt=tails(hn)
        for hp,pt in pos:
            num=[pp*N-nn*P for pp,nn in zip(pt,nt)]
            if any(abs(200*v-2*w*P*N)>P*N for v,w in zip(num,Y_J_CENTS)):
                continue
            aa=auc_num(hp,hn)
            feasible.append(aa)
            if abs(1000*aa-orig_auc*(2*P*N))*2 <= 2*P*N:
                kept.append((aa,hp,hn))
    assert len(feasible)==244 and len(kept)==20
    return feasible,kept


def native_img_and_flow(d, supp):
    pdf=fitz.open(stream=d,filetype='pdf')
    fig1=compact(pdf[3].get_text())
    assert 'DNA aneuploidy (–) (n = 459)' in fig1 and 'Malignant (n = 9, 2.0%)' in fig1
    assert 'Non-malignant (n = 405, 98.0%)' in fig1
    p6=compact(pdf[5].get_text())
    assert all(a in p6 for a in ('0.867','0.933','0.771','0.941')), p6
    imgs=pdf[5].get_images()
    assert len(imgs)==1 and imgs[0][2:4]==(2529,1194)
    jpeg=pdf.extract_image(imgs[0][0])['image']
    assert sha256(jpeg).hexdigest()=='2adc17f38ceec65faee2d02987adbf945da0a7524dc931ff38a7102f6ad917fe'
    sp=fitz.open(stream=supp,filetype='pdf')
    assert len(sp)==2 and all('Figure S'+str(i+1) in page.get_text() for i,page in enumerate(sp))
    return jpeg


def pixel_checks(jpeg, tt, kept):
    a=np.asarray(Image.open(BytesIO(jpeg)).convert('RGB')).astype(np.int16)
    R,G,B=a.transpose(2,0,1)
    dark=np.max(a,axis=-1)<150
    blue=(B-R>20)&(B-G>12)&(G>=R+3)
    def axes(seed):
        cx0,cx1,cy0,cy1=seed
        px=lambda mid:max(range(mid-8,mid+9),key=lambda x:np.sum(dark[cy0+20:cy1-20,x]))
        py=lambda mid:max(range(mid-8,mid+9),key=lambda y:np.sum(dark[y,cx0+10:cx1-10]))
        return px(cx0),px(cx1),py(cy0),py(cy1)
    out={}
    for name,seed in {
        'test_DNA':(1818,2507,11,534),'test_risk':(1814,2507,625,1181),
        'train_risk':(924,1670,621,1177)
    }.items():
        x0,x1,y0,y1=axes(seed)
        pts=[]
        for x in range(x0+10,x1-10):
            h=np.flatnonzero(blue[y0-3:y1-1,x])
            if h.size:
                pts.append((x,float(np.median(h)+y0-3)))
        X,Y=np.array(pts).T
        p={'axes': [x0,x1,y0,y1], 'observed_blue_columns': len(X)}
        if name.startswith('test'):
            fp,tp,tn,fn=tt[name[5:]]
            vx=x0+fp/(fp+tn)*(x1-x0)
            vy=y1-tp/(tp+fn)*(y1-y0)
            e=np.interp(X,[x0,vx,x1],[y1,vy,y0])
            d=Y-e
            l,r=X<=vx-7,X>=vx+7
            m1,c1=np.polyfit(X[l],Y[l],1)
            m2,c2=np.polyfit(X[r],Y[r],1)
            xi=(c2-c1)/(m1-m2)
            yi=m1*xi+c1
            p.update({
                'knot_from_four_counts_FPR_TPR': [fp/(fp+tn),tp/(tp+fn)],
                'free_line_knot_FPR_TPR': [round(float((xi-x0)/(x1-x0)),6),
                                         round(float((y1-yi)/(y1-y0)),6)],
                'binary_curve_rms_vertical_px':round(float(np.mean(d*d)**.5),6),
                'binary_curve_max_abs_vertical_px':round(float(np.max(abs(d))),6),
            })
            assert len(X)==x1-x0-20 and p['binary_curve_rms_vertical_px']<2
        else:
            fits=[]
            for aa,avec,bvec in kept:
                fx=np.array([0]+list(tails(bvec)[::-1]))/sum(bvec)
                py=np.array([0]+list(tails(avec)[::-1]))/sum(avec)
                e=np.interp(X,x0+fx*(x1-x0),y1-py*(y1-y0))
                fits.append((float(np.mean((Y-e)**2)**.5),aa))
            best=min(fits)
            p.update({'candidate_rms_below_2px':sum(x<2 for x,_ in fits),
                      'best_rms_vertical_px':round(best[0],6),
                      'best_compatible_candidate_auc':best[1]/(2*54*554)})
        out[name]=p
    return out


def tang_control(raw, train, test):
    r=ET.fromstring(raw)
    tr=rows(r,'tbl1')
    totals=[leading(x) for x in tr[1][1:3]]
    assert 'we utilize the same series (n = 810)' in tf(r).lower()
    assert totals==[train['DNA'][2]+test['DNA'][2],train['DNA'][0]+test['DNA'][0]]
    return {'published_same_parent_reanalysis':True, 'pooled_non_cancer':sum(totals),
            'pooled_non_cancer_di_below_and_at_least_3p5':totals,
            'train_flow_misprinted_tn':405,'train_table_tn':train['DNA'][2],
            'route_if_flow_used_additively_non_cancer_di_low':405+test['DNA'][2]}


def earlier_threshold_bounds(raw, train, test):
    root=ET.fromstring(raw)
    text=tf(root)
    assert re.search(r'March 2013 to August 2018',text)
    r=rows(root,'cam43293-tbl-0003')
    hi=next(t for t in r if re.match(r'DI\s*≥\s*3\.5', t[0]))
    lo=next(t for t in r if re.match(r'DI\s*<\s*3\.5', t[0]))
    earlier_high,earlier_low=leading(hi[2]),leading(lo[2])
    t_high,t_low=train['DNA'][1],train['DNA'][3]
    v_high,v_low=test['DNA'][1],test['DNA'][3]
    assert (earlier_high,earlier_low)==(49,9)
    return {
        'assumption':'Earlier cohort is a nested subset of the later pool, and the disease and DI classifications agree.',
        'earlier_n':leading(r[1][1])+leading(r[1][2]),
        'earlier_cancers': earlier_high+earlier_low,
        'earlier_cancers_above_fixed_cutoff':earlier_high,
        'lower_bound_overlapping_test_cancers':max(0,earlier_high+earlier_low-t_high-t_low),
        'test_cancers':v_high+v_low,
        'lower_bound_overlapping_test_cancers_above_cutoff':max(0,earlier_high-t_high),
        'test_cancers_above_cutoff':v_high,
    }


def who_fields(raw):
    q=raw.decode(errors='replace')
    def extract(k):
        t=re.search(r'<span[^>]*\bid="'+k+r'"[^>]*>(.*?)</span>',q,re.I|re.S)
        assert t is not None,k
        return compact(unescape(re.sub(r'<[^>]+>',' ',t.group(1))))
    head='DataList3_ctl01_'
    result={k:extract(head+x) for k,x in [
        ('trial','TrialIDLabel'),('registered','Date_registrationLabel'),
        ('first_enrolled','Date_enrollementLabel'),('title','Scientific_titleLabel'),
        ('size_text_verbatim','Target_sizeLabel'),('source_record_update','Last_updatedLabel')]}
    result['outcome_text_verbatim']=extract('DataList12_ctl01_Outcome_NameLabel')
    assert result['trial']=='ChiCTR-DDD-17013359'
    assert result['registered']=='2017-11-13' and result['first_enrolled']=='2016-03-30'
    assert result['outcome_text_verbatim']=='epithelial dysplasia;autofluorescence;DNA content;'
    return result


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--source-dir',type=Path)
    args=ap.parse_args()
    with ThreadPoolExecutor(max_workers=5) as p:
        parts=dict(p.map(lambda x:load_one(x,args.source_dir),SOURCES.items()))
    root=ET.fromstring(parts['formal'])
    train,test=cnf(root,'tb002'),cnf(root,'tb003')
    m=table1(root)
    feasible,kept=score_recon(m,train,933)
    jpeg=native_img_and_flow(parts['pdf'],parts['supplement'])
    out={
        'identifier':'10.20892/j.issn.2095-3941.2020.0531',
        'train_from_table_2':{k:stat4(v) for k,v in train.items()},
        'test_from_table_3':{k:stat4(v) for k,v in test.items()},
        'printed_fig2_train_auc_DNA_risk':[.867,.933],
        'printed_fig2_test_auc_DNA_risk':[.771,.941],
        'test_positive_same_8_exact_mcnemar_p':binomtest(3,3).pvalue,
        'table_1':m,
        'train_risk_fig2A_enumeration': {
            'rounded_Youden_labels_in_score_order':Y_J_CENTS,
            'scores_x100':SCORES_CENTS,
            'vector_pairs_passing_Fig2A_rounded_Youden':len(feasible),
            'auc_range_passing_Youden':[min(feasible)/(2*54*554),max(feasible)/(2*54*554)],
            'vector_pairs_also_passing_Fig2B_auc_at_3dp':len(kept),
        },
        'figure_2_original_pdf_pixel_curve':pixel_checks(jpeg,test,kept),
        'same_parent_positive_control_and_Fig1A':tang_control(parts['tang'],train,test),
        'public_WHO_registry':who_fields(parts['registry']),
        'conditional_earlier_threshold_selection_overlap':earlier_threshold_bounds(parts['earlier'],train,test),
    }
    assert [round(out['test_from_table_3'][k]['binary_score_auc'],3) for k in ('DNA','risk')] == out['printed_fig2_test_auc_DNA_risk']
    print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False))


if __name__=='__main__':
    main()
