#!/usr/bin/env python3
"""Public table, model identity and figure audit; no patient-level inputs.
Dependencies: numpy, scipy, lxml, Pillow, PyMuPDF.
python verify.py [--source-dir PATH] > rerun.json
Offline: four files named in sources.json (two PDFs and HTML snapshots).
"""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from itertools import product
from math import ceil,erfc,exp,log,sqrt
from pathlib import Path
import json
import re
from urllib.request import Request,urlopen
from statistics import NormalDist
import fitz
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from lxml.html import fromstring
from PIL import Image

HOME='https://lcmw.whuhzzs.com/'
DOI='10.13201/j.issn.1001-1420.'
FILES={
    'a26':('fan-2026.html',HOME+'article/doi/'+DOI+'2026.04.011',None),
    'a22':('tian-2022.html',HOME+'article/doi/'+DOI+'2022.02.009',None),
    'p26':('lcmnwkzz-41-4-310.pdf',HOME+'data/article/lcmw/preview/pdf/lcmnwkzz-41-4-310.pdf',
           'c07951d8fe50d2f6f4fd32c3366d136eee4685977e2f3a64b06011d22a228f66'),
    'p22':('lcmnwkzz-37-2-119.pdf',HOME+'data/article/lcmw/preview/pdf/lcmnwkzz-37-2-119.pdf',
           '266f1a1397f59cd33e5e1aa759499925e682d41c8b3b41837fde37b7672bfbe1')
}
Z=NormalDist().inv_cdf(.975)
D=.0005
AUC=.893
CUT=.3536


def load(o,directory):
    key,(name,url,h)=o
    if directory:
        b=(directory/name).read_bytes()
    else:
        for trial in range(3):
            try:
                with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=17) as r:b=r.read()
                break
            except OSError:
                if trial==2:raise
    if h is not None:
        assert sha256(b).hexdigest()==h,name
    return key,b


def norm(s):
    return ' '.join(s.split())


def tables(html, which):
    root=fromstring(html)
    def get(i):
        a=root.xpath('//table')[i]
        return [[norm(''.join(c.itertext())) for c in r.xpath('./th|./td')] for r in a.xpath('.//tr')]
    abstract=root.xpath('//div[contains(concat(" ",normalize-space(@class)," "), " abstract-cn ")]')[0]
    cs=norm(abstract.text_content())
    if which==26:
        assert all(x in cs for x in ('132例','49例','86.55%','87.12%','35.36%','0.893','0.873'))
        return cs,get(2),get(3),get(4)
    assert all(x in cs for x in ('临沂市肿瘤医院','240例','52','188','0.847','0.805','0.839'))
    return cs,get(2),get(3)


def digest(obj):
    return sha256(json.dumps(obj,ensure_ascii=False,separators=(',',':')).encode()).hexdigest()


def one_wald(b,s,w,o,L,U,p):
    lo,hi=b-D,b+D; slo,shi=s-D,s+D
    assert slo>0
    a=min(abs(lo),abs(hi)) if lo*hi>0 else 0
    z_l,z_h=a/shi,max(abs(lo),abs(hi))/slo
    central_w=(b/s)**2
    def cc(x,h):
        return max(0.,x-D)<=h[1] and x+D>=h[0]
    pp=lambda z:erfc(z/sqrt(2))
    p_interval=[0.,.001] if p.startswith('<') else [max(0,float(p)-D),float(p)+D]
    flag={
        'printed_Wald_matches_beta_SE':cc(w,[z_l**2,z_h**2]),
        'printed_OR_matches_beta':cc(o,[exp(lo),exp(hi)]),
        'printed_lower_CI_matches_beta_SE_log_Wald':None if L is None else cc(L,[exp(lo-Z*shi),exp(hi-Z*slo)]),
        'printed_upper_CI_matches_beta_SE_log_Wald':None if U is None else cc(U,[exp(lo+Z*slo),exp(hi+Z*shi)]),
        'printed_P_matches_beta_SE_Wald':max(p_interval[0],pp(z_h))<=min(p_interval[1],pp(z_l)),
        'printed_P_matches_printed_Wald1':max(p_interval[0],pp(sqrt(w+D)))<=min(p_interval[1],pp(sqrt(max(0,w-D)))),
    }
    return {'flags':flag,'wald_chisq_from_point_beta_SE':central_w,
        'p_from_point_beta_SE':pp(abs(b/s)),'p_from_printed_Wald1':pp(sqrt(w)),
        'OR_from_beta':exp(b),'wald_CI_from_beta_SE':[exp(b-Z*s),exp(b+Z*s)],
        'printed_beta_SE_Wald_OR_CI_P':[b,s,w,o,L,U,p]}


def all_wald(t,yr):
    out={}
    for l in t[1:]:
        if yr==2022:
            name,b,s,w,OR,p=l
            o,L,U=map(float,re.findall(r'\d+(?:\.\d+)?',OR))
        else:
            name,b,s,w,o,CI,p=l
            o=float(o)
            L,U=map(float,re.findall(r'\d+(?:\.\d+)?',CI)) if CI!='-' else (None,None)
        out[name]=one_wald(float(b),float(s),float(w),o,L,U,p)
    return out


def rounded_candidates(k,maxN):
    # k is percent times 100, so 86.55%=8655. Avoid floating point at ties.
    return [[a,n] for n in range(1,maxN+1) for a in range(n+1)
            if (2*k-1)*n<=20000*a<(2*k+1)*n]


def pearson(a,b,c,d):
    n=a+b+c+d
    chi=n*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return [chi,erfc(sqrt(chi/2))]


def recover_margins(t):
    def row(key):
        return next(x for x in t if x[0]==key)
    nums=lambda r,j:[int(r[j]),int(r[j+1].split('(')[0])]
    A=nums(row('≥70岁'),1)
    T0=nums(row('pT1~2'),1)
    T=nums(row('pT3~4'),1)
    G=nums(row('G3'),1)
    lnidx=next(i for i,r in enumerate(t) if '淋巴结转移' in r[5:])
    L=nums(t[lnidx+1],6)
    assert [A,T0,T,G,L]==[[45,13],[17,17],[115,66],[80,33],[33,11]],(A,T0,T,G,L)
    return [m[0]-m[1] for m in [A,T,G,L]],[m[1] for m in [A,T,G,L]]


def roc_bounds(event,control):
    X=np.array(list(product([0,1],repeat=4)),int)
    z=X@np.array([1738,1619,1979,2610])-5201
    assert len(set(z))==16
    g=1/(1+np.exp(-z/1000))
    hit=g>=CUT
    assert event==[32,49,47,22] and control==[13,66,33,11]
    M=np.r_[np.ones((1,16)),X.T]
    c_rhs=np.array([83,*control]);e_rhs=np.array([49,*event])
    B=Bounds(0,np.inf); integ=np.ones(16)
    con=LinearConstraint(M,c_rhs,c_rhs)
    # Reconstruct possible event count tables over 8 occupied model patterns.
    # The low-stage group has no event. Only 2 events have G2: enumerate their
    # four age/nodes cells; the other 47 events form a 2x2 age/nodes table.
    ev=[]
    for a in range(3):
        for b in range(3-a):
            for c in range(3-a-b):
                d=2-a-b-c
                ap=32-c-d; lp=22-b-d
                for both in range(max(0,ap+lp-47),min(ap,lp)+1):
                    v={(0,0,0):a,(0,0,1):b,(1,0,0):c,(1,0,1):d,
                       (0,1,0):47-ap-lp+both,(0,1,1):lp-both,
                       (1,1,0):ap-both,(1,1,1):both}
                    P=np.array([v[(a,g,l)] if s else 0 for a,s,g,l in X],int)
                    assert np.all(M@P==e_rhs)
                    ev.append(P)
    assert len(ev)==170
    def solve(c,extra=None):
        cs=[con] if extra is None else [con,extra]
        r=milp(c,integrality=integ,bounds=B,constraints=cs,options={'mip_rel_gap':0.0})
        if r.status==2:return None
        assert r.success and r.status==0,r.message
        u=np.rint(r.x).astype(int)
        assert np.all(u>=0) and np.all(M@u==c_rhs) and abs(r.fun-c@u)<1e-6
        if extra is not None:
            assert np.all((extra.A@u)>=extra.lb) and np.all((extra.A@u)<=extra.ub)
        return u
    pair=2*(z[:,None]>z[None,:])+(z[:,None]==z[None,:])
    den=2*49*83
    l,h=ceil((AUC-D)*den),ceil((AUC+D)*den)-1
    min_w,max_w=den,0
    compatible=None
    for P in ev:
        weights=pair.T@P
        a,b=weights@solve(weights),weights@solve(-weights)
        min_w=min(min_w,a);max_w=max(max_w,b)
        if compatible is None and a<=h and b>=l:
            ans=solve(np.zeros(16),LinearConstraint(weights,l,h))
            if ans is not None:compatible=int(weights@ans)
    assert compatible is not None
    hh=hit.astype(int)
    return {
       'compatible_AUC_numerator_twice_concordance':compatible,
       'compatible_AUC_value':compatible/den,
       'integer_optimisation_global_AUC_min_max':[int(min_w)/den,int(max_w)/den],
       'AUC_twice_concordance_denominator':den,
       'positive_class_pattern_table_count':len(ev),
       'nominal_score_pattern_count':len(z),
       'below_cut_highest_probability':float(max(g[~hit])),
       'above_cut_lowest_probability':float(min(g[hit])),
       'patterns_called_positive_in_16':int(sum(hit)),
       'fixed_threshold_TP_count_range':[int(min(p@hh for p in ev)),int(max(p@hh for p in ev))],
       'fixed_threshold_FP_count_range':[int(hh@solve(hh)),int(hh@solve(-hh))],
       'strict_loglik_improvement_derivative_at_printed_fit_min_from_17':17*float(min(g))
    }


def figures(d26,d22):
    out={}
    for k,raw,pg,xref,sz,h in [
        (26,d26,3,26,(700,687),'1db67d47e492cf286c21ddc738e4702c57300125818063889c2d67d6de0a5565'),
        (22,d22,2,15,(700,690),'cb8359334088f74a357ff405e0b8073d0e1b1577ecf2aa5298de185fe3c92e06')]:
        pf=fitz.open(stream=raw,filetype='pdf')
        assert xref in [x[0] for x in pf[pg].get_images()]
        d=pf.extract_image(xref)['image']
        assert sha256(d).hexdigest()==h
        I=Image.open(BytesIO(d)).convert('RGB').resize(sz,Image.Resampling.LANCZOS)
        gray=np.asarray(I.convert('L')); rgb=np.asarray(I).astype(int); r,g,b=np.moveaxis(rgb,-1,0)
        x0,x1,y1,y0= (118.,668.,32.5,582.) if k==26 else (117.,667.5,34.,584.5)
        xp=np.arange(round(x0),round(x1)+1); xx=(xp-x0)/(x1-x0)
        fig={}
        anchors=[(.02,.60),(.05,.78),(.125,.86),(.18,.90),(.30,.925),(.60,.95),(.81,.985)]
        tm={}
        for cut in [65,85,105]:
            q={}
            for x in xp[1:-1]:
                if k==22 and x<=172:
                    keep=(b[:,x]-r[:,x]>85)&(g[:,x]-r[:,x]>75)
                elif k==22 and x>=207:
                    keep=(g[:,x]-b[:,x]>45)&(g[:,x]-r[:,x]>65)
                else:
                    keep=gray[:,x]<cut
                yy=np.where(keep)[0]; yy=yy[(yy>=round(y1)-1)&(yy<=round(y0))]
                if k==22 and 172<x<207:
                    # Only the indicated visible mid-segment, excluding top shading and text.
                    lo,hi=(95,164) if x<=195 else (68,148)
                    yy=yy[(yy>=lo)&(yy<=hi)]
                if len(yy):
                    q[int(x)]=int(min(yy))
            vv=np.clip((y0-np.interp(xp,list(q),list(q.values())))/(y0-y1),0,1)
            mono=np.maximum.accumulate(vv)
            if k==26:
                chosen=[q[x] for x in range(185,194)]
                tm[str(cut)]={'left_to_right_y_rows_at_x185_through_193':chosen,
                    'nominal_FPR_0p1288_plot_TPR':float(np.interp(.1288,xx,mono)),
                    'maximum_image_Youden':float(np.max(mono-xx)),
                    'approximate_full_AUC':float(np.sum((mono[:-1]+mono[1:])*.5*np.diff(xx)))}
            else:
                zz=[]
                for x,lo in anchors:
                    p=round(x0+x*(x1-x0))
                    vals=[float(vv[i-round(x0)]) for i in range(p-3,p+4)]
                    zz.append([x,p,min(vals),lo])
                tm[str(cut)]=zz
        fig['source_pdf_xref']=xref
        fig['interpretation_pixel_calibration']=[x0,x1,y1,y0]
        fig['image_tests']=tm
        if k==22:
            # The graphic is monotone at the chosen anchors; use deliberately
            # rounded-down TPR thresholds and left-step lower rectangles.
            aa=[(0.,0.),*anchors,(1.,1.)]
            fig['conservative_full_AUC_rectangle_lower_bound']=sum((c-a)*b for (a,b),(c,d) in zip(aa,aa[1:]))
            assert all(minv>=rounded for ar in tm.values() for _,_,minv,rounded in ar),tm
        out[str(k)]=fig
    return out


def main():
    a=ArgumentParser()
    a.add_argument('--source-dir',type=Path)
    d=a.parse_args().source_dir
    with ThreadPoolExecutor(max_workers=4) as p:
        fs=dict(p.map(lambda x:load(x,d),FILES.items()))
    c26,m26,code26,w26=tables(fs['a26'],26)
    c22,m22,w22=tables(fs['a22'],22)
    p26=fitz.open(stream=fs['p26'],filetype='pdf')
    plain=''.join(''.join(p.get_text().split()) for p in p26)
    assert '采用“进入法”进行logistic多因素回归分析' in plain
    assert '-5.201+1.738×年龄+1.619×病理分期+1.979×病理分级+2.610×淋巴结转移' in plain
    ww26=all_wald(w26,2026); ww22=all_wald(w22,2022)
    e,c=recover_margins(m26)
    iv1=rounded_candidates(8655,132); iv2=rounded_candidates(8712,132)
    assert iv1==[[103,119]] and iv2==[[115,132]]
    dpre={'n_total':132,'recurrences':49,'published_margins_events_A_S_G_L':e,
          'published_margins_no_recurrence_A_S_G_L':c,
          'AUC_reported_uncorrected_and_10_fold':[.893,.873],
          'threshold':CUT,'enumerations_for_displayed_se_sp':[iv1,iv2],
          'denominator_sum':iv1[0][1]+iv2[0][1],
          'alternative_single_cohort_pearson_controls_chi_P':{
             'age_ge70':pearson(32,13,17,70),'pT3_4':pearson(49,66,0,17),
             'G3':pearson(47,33,2,50),'node_yes':pearson(22,11,27,72)},
          'same_rounded_five_year_number_equal_to_83_over_132_pct':100*83/132,
          'sharp_marginal_discrimination_and_threshold_checks':roc_bounds(e,c)}
    def wf(a):
        k=list(next(iter(a.values()))['flags'])
        return {f:[n for n,v in a.items() if v['flags'][f] is False] for f in k}
    obj={'Fan2026':dpre,'Tian2022':{'AUC_paired_with_printed_interval':[.847,.805,.839],
        'reported_Figure3_corrected_pAUC_labels_SP_SE':[.847,.790],
        'identical_CI_label_grade_and_location':[1.870,5.116],'N_death_survival':[52,188]},
        'raw_aggregate_table_snapshots_canonical_sha256':{'Fan':digest([m26,code26,w26]),'Tian':digest([m22,w22])},
        'Fan2026_Wald_internal_control':ww26,'Fan2026_incompatible_row_names_by_check':wf(ww26),
        'Tian2022_Wald_tests':ww22,'Tian2022_incompatible_row_names_by_check':wf(ww22),
        'public_figure_reads':figures(fs['p26'],fs['p22'])}
    print(json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))


if __name__=='__main__':
    main()
