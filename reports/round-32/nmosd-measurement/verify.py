#!/usr/bin/env python3
"""Recheck publisher figures, aggregate statistics and registration controls."""
from __future__ import annotations
import argparse
from decimal import Decimal, ROUND_HALF_UP
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path
import re
from urllib.request import Request, urlopen

import cv2
import fitz
from lxml import etree
import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
JSON_FILES = ['yan_vor','yan_pmc_xml','chen_vor','chen_pmc_xml']
N = lambda x: ' '.join(''.join(x.itertext()).split())
def r(x, n=7):
    return round(float(x), n)

def read_source(m, name, cache, offline):
    d=m[name]; p=cache/d['file']
    if not p.exists():
        if offline: raise FileNotFoundError(p)
        q=Request(d['url'], headers={'User-Agent':'Mozilla/5.0'})
        raw=urlopen(q,timeout=75).read()
        if sha256(raw).hexdigest()!=d['sha256']: raise ValueError(f'{name}: changed source')
        p.write_bytes(raw)
    raw=p.read_bytes()
    if len(raw)!=d['bytes'] or sha256(raw).hexdigest()!=d['sha256']:
        raise ValueError(f'{name}: changed source')
    return raw

def pdt(x):
    return ' '.join(x.get_text().split())

def xmltable(a, label):
    w=next(w for w in a.xpath('//table-wrap') if N(w.find('label'))==label)
    return w.xpath('.//table')[0]

def tabrows(w):
    return [[N(c) for c in t.xpath('./td')] for t in w.xpath('.//tbody/tr')]

def whole(n,d):
    return int((Decimal(100)*n/d).quantize(Decimal(1),rounding=ROUND_HALF_UP))

def one(x):
    return float(Decimal(str(x)).quantize(Decimal('0.1'),rounding=ROUND_HALF_UP))

def line_digital(arr,ymin,ymax,x1,x2,mask=None, cutoff=0.7):
    z=arr[ymin:ymax,x1:x2]; ok=(np.max(z,axis=-1)<110 if mask is None else mask(z))
    use=np.flatnonzero(ok.mean(axis=1)>=cutoff)+ymin
    if len(use)==0: raise ValueError((ymin,ymax,x1,x2))
    return (int(use.min()),int(use.max()))

def decode(f, xs):
    b=[]
    for x in xs:
        p=fitz.Pixmap(fitz.csRGB,fitz.Pixmap(f,x))
        b.append(np.frombuffer(p.samples,dtype=np.uint8).reshape(p.height,p.width,3))
    return np.concatenate(b,axis=0)

def yan_checks(pdf,xml):
    assert '10.1007/s11427-015-4997-y' in pdt(pdf[0])
    assert '6.8±0.5' in pdt(pdf[4])
    y2=xmltable(xml,'Table 2')
    heads=[N(z) for z in y2.xpath('.//th')]
    assert heads[8]=='EDSS at last flow-up'
    T=tabrows(y2)
    pdffollow=[float(t[4]) for t in pdf[3].get_text('words') if 308.5<t[0]<309.8 and 115<t[1]<310 and re.fullmatch(r'[0-9]+(?:\.[0-9]+)?',t[4])]
    v=[float(x[8]) for x in T]
    assert pdffollow==v and len(v)==10
    dmt=[int(x[2]) for x in T]; att=[int(x[3]) for x in T]
    groups=['NMO','LETM','ON']
    medrange=lambda x:[r(np.median(x),1),min(x),max(x)]
    oknotes=[z for z in tabrows(xmltable(xml,'Table 3')) if z[0].startswith(('NMO/','Disease duration','Number of attacks'))]
    assert oknotes[0][3]=='9/ 1/ 0' and oknotes[1][3].startswith('4 ') and oknotes[2][3].startswith('6 ')
    sz=[n for n in range(1,len(v)+1) if any(one(sum(c)/n)==6.8 for c in combinations(v,n))]
    pv=decode(pdf,range(32,36))
    trend={}
    # y axis points 0 and 10, explicit printed graduations; x strips near marker center.
    baseline=float(np.mean(line_digital(pv,493,503,638,663)))
    ceiling=float(np.mean(line_digital(pv,86,99,606,612)))
    vals={'double_last':(197,250,884,888),'double_nadir':(155,197,703,707),
          'aqp4_last':(292,353,884,888),'mog_last':(416,464,884,888)}
    for name, bounds in vals.items():
        a,b=line_digital(pv,*bounds,cutoff=.5)
        trend[name]={'foreground_extent':[a,b],'midpoint_y':(a+b)/2,'score_from_axis':r(10*(baseline-(a+b)/2)/(baseline-ceiling),4)}
    # Raw geometry and bars of Fig. 6. Coordinates in original image stream, x right / y down.
    w=decode(pdf,range(63,65))
    ty=[float(np.mean(line_digital(w,yy-5,yy+6,58,64))) for yy in [34,169,303]]
    m,b=np.polyfit(ty,[150,100,50],1)
    pts=[
        [(119,102),(119,115),(141,110),(152,116),(162,120),(141,137),
         (119,174),(162,166),(141,182),(119,204),(162,212),(141,217)],
        [(266,156),(276,145),(287,139),(309,139),(309,150),(288,166),
         (288,219),(288,265),(266,288),(310,293),(288,306)],
        [(435,226),(424,254),(457,257),(414,263),(435,274),(414,284),(457,287),(435,300)]]
    shade=lambda a:(a[...,0]<188)&(np.abs(a[...,0].astype(float)-a[...,1])<35)
    red=lambda a:(a[...,0]>170)&(a[...,1]<165)&(a[...,2]<165)
    blue=lambda a:(a[...,2].astype(int)>a[...,0].astype(int)+48)&(a[...,0]<120)&(a[...,1]<138)
    names=['MOG only','AQP4 only','Double positive']
    xyboxes=[(143,162,92,109),(197,216,241,254),(263,276,387,407)]
    B=['seven double-positive','six MOG-ab-positive','23 AQP4-ab-']
    assert all(s in pdt(pdf[5]) for s in B)
    oct_pat=[6,23,7]; groups_stats={}
    for j,(G,mark,c,p) in enumerate(zip(names,(shade,red,blue),xyboxes,pts)):
        assert all(mark(w[y-9:y+10,x-9:x+10]).sum()>18 for x,y in p)
        qy=np.array([y for x,y in p],float)
        d={'visible_n':len(qy),'printed_patients':oct_pat[j],'digitized_mean_um':r(np.mean(m*qy+b),5),
           'digitized_sem_um':r((-m)*qy.std(ddof=1)/len(qy)**.5,5),'printed_mean_pm':[[102,11],[86,8],[63,3]][j]}
        lim=line_digital(w,*c,mask=mark)
        d['bar_line_pixel_range']=lim
        d['bar_mean_read_um']=r(m*np.mean(lim)+b,5)
        groups_stats[G]=d
    dpx=1.5
    def contrast(j,k):
        x,y=[np.array([v[1] for v in pts[i]],float) for i in (j,k)]
        nx,ny=len(x),len(y); df=nx+ny-2
        delta=abs(x.mean()-y.mean())
        e=np.array([dpx*(nx/(nx-1))**.5,dpx*(ny/(ny-1))**.5])
        sd=np.array([x.std(ddof=1),y.std(ddof=1)])
        scales=[np.sqrt(np.average(u*u,weights=[nx-1,ny-1]))*np.sqrt(1/nx+1/ny) for u in (np.maximum(sd-e,0),sd+e)]
        # Deterministic conservative envelope from each mark center in ±1.5 px.
        interval=[2*stats.t.sf((delta+2*dpx)/scales[0],df),
                  2*stats.t.sf(max(delta-2*dpx,0)/scales[1],df)]
        return {'pooled_t_two_sided':r(stats.ttest_ind(x,y,equal_var=True).pvalue,8),
                'welch_two_sided':r(stats.ttest_ind(x,y,equal_var=False).pvalue,8),
                'mann_whitney_asymptotic':r(stats.mannwhitneyu(x,y,method='asymptotic').pvalue,8),
                'pooled_p_conservative_center_envelope':list(map(r,interval)),
                'printed_p':{(0,1):'.0420',(1,2):'.0262',(0,2):'<.001'}[(j,k)]}
    # Sensitivity experiment: average hypothetical MOG pairs, hold all 11 AQP4 marks nominally independent.
    def pair_means(vals):
        if not vals:
            yield []
            return
        for k in range(1,len(vals)):
            for rest in pair_means(vals[1:k]+vals[k+1:]):
                yield [(vals[0]+vals[k])/2]+rest
    u=np.array(list(pair_means([y for x,y in pts[0]])),float)
    aq=np.array([y for x,y in pts[1]],float)
    sn1,sn2=u.shape[1],len(aq)
    vu,va=u.var(axis=1,ddof=1),aq.var(ddof=1)
    df=sn1+sn2-2
    pooled=(vu*(sn1-1)+va*(sn2-1))/df
    delta=np.abs(u.mean(axis=1)-aq.mean())
    p=2*stats.t.sf(delta/np.sqrt(pooled*(1/sn1+1/sn2)),df)
    v1,v2=vu/sn1,va/sn2
    dfw=(v1+v2)**2/(v1*v1/(sn1-1)+v2*v2/(sn2-1))
    pw=2*stats.t.sf(delta/np.sqrt(v1+v2),dfw)
    sensitivity={'hypothetical_MOG_pairings':len(u),
                 'assumed_MOG_people':sn1,'assumed_AQP4_independent_marks':sn2,
                 'pooled_p_range':[r(p.min(),8),r(p.max(),8)],'pooled_p_below_0_05':int((p<.05).sum()),
                 'welch_p_range':[r(pw.min(),8),r(pw.max(),8)],'welch_p_below_0_05':int((pw<.05).sum())}
    return {'table2_last_followup':{'n':len(v),'mean':r(np.mean(v)),'sem':r(np.std(v,ddof=1)/np.sqrt(len(v))),
                 'printed_mean_sem':[6.8,.5],'max_subset_n_rounding_to_6_8':max(sz),
                 'controls_same_group':{'disease_duration_median_min_max':medrange(dmt),'attack_count_median_min_max':medrange(att),
                         'NMO_LETM_ON':[sum(q[4]==k for q in T) for k in groups]}},
            'figure3B':{'axes_pixel_y':[baseline,ceiling],'shape_yx':list(pv.shape[:2]),
                  'marker_read_off':trend},
            'figure6RNFL':{'shape_yx':list(w.shape[:2]),'axes_tick_yx':[ty,[58,64]],
                  'center_uncertainty_px':dpx,'group_comparison':groups_stats,
                  'conditional_person_level_pairing_sensitivity':sensitivity,
                  'contrasts':{f'{names[j]} vs {names[k]}':contrast(j,k) for j,k in ((0,1),(1,2),(0,2))}}}

def chen_checks(pdf,xml):
    assert '10.4103/0366-6999.189046' in pdt(pdf[0])
    pdfline=pdt(pdf[2])
    assert re.search(r'Long.cord lesions \(>3 VS\) frequency 19 \(21\) 14 \(61\) 14.70',pdfline)
    t=tabrows(xmltable(xml,'Table 1'))
    L=next(z for z in t if z[0].startswith('Long-cord'))
    assert L[1:4]==['19 (21)','14 (61)','14.70*']
    long=[int(re.match(r'\d+',x)[0]) for x in L[1:3]]
    pp=[int(re.search(r'\((\d+)\)',x)[1]) for x in L[1:3]]
    dcheck=lambda hits, act, maxv:[n for n in range(hits,maxv+1) if whole(hits,n)==act]
    def xt(a,n,b,m):
        q=stats.chi2_contingency([[a,n-a],[b,m-b]],correction=False)
        return {'pearson':r(q.statistic),'p_two_sided':r(q.pvalue,10)}
    ppF=(dcheck(long[0],pp[0],175),dcheck(long[1],pp[1],175))
    bMRI=dict(zip([z[0] for z in t if z[0].startswith(('Midbrain','Pontine','Medulla','Periventricular','Juxtacortical','Infratentorial'))],[(16,6),(39,22),(18,24),(52,20),(29,8),(14,3)]))
    assert len(bMRI)==6
    ctr={}
    for name,(x,y) in bMRI.items():
        row=next(q for q in t if q[0]==name)
        assert int(re.match(r'\d+',row[1])[0])==x and int(re.match(r'\d+',row[2])[0])==y
        v=xt(x,79,y,89);ctr[name]={'printed':float(row[3].rstrip('*')),'from_mri_79_89':v}
    tests={}
    for kind, a, frac, stat_value in [('serum',47,67,63.9),('csf',30,46,36.4)]:
        ms_range=range(1,86)
        cases=[(m,n,r(v['pearson'],5)) for m in ms_range for n in dcheck(a,frac,90)
               for v in [xt(0,m,a,n)] if one(v['pearson'])==stat_value]
        tests[kind]={'possible_counts_ms_den_nmosd_den_pearson':cases,
                     'table_nmosd_positive':a,'table_nmosd_percent':frac}
    return {'long_cord':{'printed_ms_nmosd':[L[1],L[2]],'group_size':[85,90],
                'possible_patient_denominators_capped_at_all_175':ppF,
                'ms_min_percent_any_subgroup':r(19/85*100,5),'using_main_header_denominators':xt(19,85,14,90),
                'text_spinal_mri_n_ms_nmosd':[[83,84],[81,81]],'text_by_cervical_thoracic_long':[ [24,32],[13,28] ],
                'distinct_union_bounds_if_same_definition':[[24,37],[32,60]]},
            'brain_mri_detected_subset_positive_controls':ctr,
            'aqp4_denominator_positive_controls':tests}

def image_screen(ya,ch):
    cv2.setNumThreads(1)
    cv2.setRNGSeed(190326)
    sift=cv2.SIFT_create(nfeatures=700,contrastThreshold=.025,edgeThreshold=12)
    matcher=cv2.BFMatcher(cv2.NORM_L2)
    # Coordinates constrained to the photographic MRI field, omitting margins and legends.
    b4=decode(ya,range(43,47)); b5=decode(ya,range(56,63))
    c1,c2=[decode(ch,[x]) for x in [79,78]]
    def ref_crop(ar, ref_wh, xyxy):
        h,w=ar.shape[:2]
        act=tuple(int(round(a*b/k)) for a,b,k in zip(xyxy,(w,h,w,h),(*ref_wh,*ref_wh)))
        x,y,u,v=act
        return cv2.cvtColor(np.ascontiguousarray(ar[y:v,x:u]),cv2.COLOR_RGB2GRAY),act
    def pan(ar, ref, name, bbox):
        z,b=ref_crop(ar,ref,bbox)
        return (name,b,z)
    brain=[pan(c1,(780,849),f'Chen:1{p}',bbox) for p,bbox in zip('abcd',[(11,8,378,371),(407,8,774,365),(11,412,375,816),(405,412,773,817)])]
    for y,(p,q) in enumerate([('A','B'),('D','E'),('G','H')]):
        yl=[(27,126),(157,251),(289,389)][y]
        for prefix,box in [(p,[(9,94),(97,184),(188,273)]),(q,[(291,367),(379,473),(479,569)])]:
            for j,(l,h) in enumerate(box,1):
                brain.append(pan(b4,(800,400),f'Yan:4{prefix}{j}',(l,yl[0],h,yl[1])))
    spine=[pan(c2,(780,841),f'Chen:2{p}',bbox) for p,bbox in zip('abcd',[(21,9,375,434),(412,140,763,434),(17,466,374,813),(410,467,769,724)])]
    for j,(l,h) in enumerate([(12,166),(187,334),(356,501)]):
        for n,y in enumerate([(51,346),(372,849)],1):
            spine.append(pan(b5,(516,881),'Yan:5'+chr(65+j)+str(n),(l,y[0],h,y[1])))
    transforms=[('identity',lambda z:z),('fliplr',np.fliplr),('flipud',np.flipud),('180deg',lambda z:np.flipud(np.fliplr(z)))]
    def desc(z):
        z=np.ascontiguousarray(z)
        kp,feat=sift.detectAndCompute(z,None)
        return np.array([k.pt for k in kp],dtype=np.float32),feat
    def match(a,b):
        A,da=a;B,db=b
        if da is None or db is None or min(len(da),len(db))<4: return 0,0
        def filt(u,v):
            return {(m.queryIdx,m.trainIdx) for pair in matcher.knnMatch(u,v,k=2)
                    for m,n in [pair] if m.distance<.76*n.distance}
        x=filt(da,db)&{(j,i) for i,j in filt(db,da)}
        if len(x)<4:return 0,len(x)
        i,j=map(list,zip(*sorted(x)))
        _,mask=cv2.estimateAffinePartial2D(A[i],B[j],method=cv2.RANSAC,ransacReprojThreshold=2.6,maxIters=2500,confidence=.999,refineIters=15)
        return int(mask.sum()) if mask is not None else 0,len(x)
    def candidates(panels):
        D={name:[desc(g(im)) for _,g in transforms] for name,b,im in panels}
        rows=[]
        for (k,a,u),(v,b,w) in combinations(panels,2):
            p,*_ =max([(match(D[k][0],d),n) for (n,g),d in zip(transforms,D[v])])
            rows.append((p[0],p[1],k,v))
        return rows
    ba,sp=candidates(brain),candidates(spine)
    control=brain[0][2]
    h,w=control.shape
    altered=cv2.warpAffine(control,np.array([[.91,-.04,14],[.04,.91,11]],np.float32),(w,h),borderMode=cv2.BORDER_REFLECT_101)
    altered=np.clip(altered.astype(float)*.81+22,0,255).astype('uint8')
    Q=match(desc(control),desc(altered))
    templ=[pan(b4,(800,400),nm,z) for nm,z in [('C',(583,31,661,117)),('F',(583,162,661,245)),('I',(583,291,661,377))]]
    T=candidates(templ)
    return {'working_boxes_yan4_yan5_chen1_chen2':{nm:list(c) for nm,c,_ in brain+spine},
            'scanned_brain_hypotheses_n':len(ba),'scanned_spinal_hypotheses_n':len(sp),
            'image_orientation_count':len(transforms),
            'score_definition':['geometric_inliers','mutual_good_sift_matches','panel_one','panel_two'],
            'top_brain': sorted(ba,reverse=True)[:5],'top_spinal':sorted(sp,reverse=True)[:5],
            'top_cross_publication': sorted([p for p in ba+sp if p[2].split(':')[0]!=p[3].split(':')[0]],reverse=True)[:5],
            'positive_synthetic_same_panel_score':Q,'disclosed_common_mni_template':sorted(T,reverse=True)}
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache',type=Path,default=Path('cache'))
    ap.add_argument('--offline',action='store_true')
    ap.add_argument('--out',type=Path,default=Path('results.json'))
    args=ap.parse_args()
    if not args.offline: args.cache.mkdir(exist_ok=True,parents=True)
    m=json.loads((HERE/'sources.json').read_text())['sources']
    ypdf,yxml,cpdf,cxml=[read_source(m,k,args.cache,args.offline) for k in JSON_FILES]
    yp,cp=[fitz.open(stream=x,filetype='pdf') for x in (ypdf,cpdf)]
    j={'Yan_Edss_OCT':yan_checks(yp,etree.fromstring(yxml)),
       'Chen_clinical_counts':chen_checks(cp,etree.fromstring(cxml)),
       'original_mri_figure_screen':image_screen(yp,cp)}
    args.out.write_text(json.dumps(j,ensure_ascii=False,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':
    main()
