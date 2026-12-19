#!/usr/bin/env python3
"""MTC integrity audit from published aggregate tables and native illustrated PDFs."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from math import erfc,sqrt
from pathlib import Path
from zipfile import ZipFile
import json,re,subprocess

import fitz
import numpy as np
from lxml import etree
from PIL import Image


def norm(s):
    return re.sub(r'\s+', ' ',s).strip()


def r(x):
    return round(float(x),9)


def fetch(c,offline):
    s=json.loads(Path(__file__).with_name('sources.json').read_text())
    c.mkdir(exist_ok=True,parents=True)
    for f,v in s['files'].items():
        p=c/f
        if not p.is_file() and not offline:
            subprocess.run(['curl','-fLsS','--max-time','90','--retry','2',v['url'],'-o',str(p)],check=True)
        assert sha256(p.read_bytes()).hexdigest()==v['sha256'], f
    return c


def txt(d,i):
    return norm(d[i].get_text())


def jpg(p):
    return np.asarray(Image.open(p).convert('RGB'))


def obj(d,n):
    return np.asarray(Image.open(BytesIO(d.extract_image(n)['image'])).convert('RGB'))


def area(x,y):
    return r(sum((b-a)*(d+c)/2 for a,b,c,d in zip(x,x[1:],y,y[1:])))


def dseg(P,x,y):
    P=np.asarray(P)
    A=P[:-1]
    D=P[1:]-A
    Q=np.array([x,y])
    u=np.clip(np.divide(np.sum((Q-A)*D,axis=1),np.sum(D*D,axis=1),
               out=np.zeros(len(D)),where=np.sum(D*D,axis=1)>0),0,1)
    return r(np.min(np.linalg.norm(Q-A-u[:,None]*D,axis=1)))


def ys_at(P,x):
    yy=[]
    for (u,v),(a,b) in zip(P,P[1:]):
        if u-1e-8<=x<=a+1e-8:
            if abs(u-a)<1e-8: yy.extend((v,b))
            else: yy.append(v+(x-u)/(a-u)*(b-v))
    return [r(min(yy)),r(max(yy))]


def liu(c):
    all_versions=[]
    for f in ['liu-src.pdf','liu-http.pdf']:
        d=fitz.open(c/f)
        assert len(d)==7 and '10.12182/20230160513' in txt(d,0)
        p2=txt(d,2)
        assert all(k in p2 for k in ['MTC group (n=58)','non-MTC group (n=84)','22 (37.93)','44 (52.38)'])
        assert all(k in txt(d,3) for k in ['31.54 pg/mL','22.60 pg/mL','96.08%','NPV'])
        assert all(k in txt(d,4) for k in ['0.702，P=0.058','Z=2.578','P<0.001'])
        stuff=[]
        for z in d[3].get_drawings():
            co=z.get('color')
            B=z['rect']
            it=z['items']
            if not (co and co[0]>.8 and co[1]<.3 and co[2]<.3 and 590<B.y0<595 and
                    97<B.width<102 and 97<B.height<103 and 3<len(it)<100 and
                    all(q[0]=='l' for q in it)):
                continue
            px=[it[0][1]]+[q[2] for q in it]
            arr=[[(q.x-B.x0)/B.width,(B.y1-q.y)/B.height] for q in px]
            stuff.append((B.x0, list(B), arr))
        d.close()
        all_versions.append(sorted(stuff))
    assert all_versions[0]==all_versions[1] and len(all_versions[0])==3
    labs=['male_bCtn','female_bCtn','all_CEA']
    counts=[(20,2,0,44),(36,0,1,39),(49,9,2,82)] # TP,FN,FP,TN: disease-positive convention
    printed_auc=[.960,.998,.930]
    obs={}
    for lab,co,(_,B,P),Au in zip(labs,counts,all_versions[0],printed_auc):
        tp,fn,fp,tn=co
        t=tp/(tp+fn); s=tn/(tn+fp)
        xy=(1-s,t); alt=(1-t,s)
        A=area([x for x,y in P],[y for x,y in P])
        J=max(y-x for x,y in P)
        e0=dseg(P,*xy); e1=dseg(P,*alt)
        assert e0>.02 and e1<.001 and abs(J-(t+s-1))<.001 and abs(A-Au)<.0015,(lab,A,J,e0,e1)
        obs[lab]={'PDF_page_4_curve_bbox_pt':[r(x) for x in B],
            'raw_vector_vertices_xy_normalized':[[r(x),r(y)] for x,y in P],
            'n_disease_non_disease':[tp+fn,fp+tn],
            'inferred_table_TP_FN_FP_TN':co,
            'sensitivity_specificity_ppv_npv':[r(z) for z in (t,s,tp/(tp+fp),tn/(tn+fn))],
            'disease_positive_point':list(map(r,xy)),'opposite_positive_class_and_score_direction_point':list(map(r,alt)),
            'curve_y_range_at_disease_positive_x':ys_at(P,xy[0]),
            'native_curve_point_distance_original_reflected':[e0,e1],
            'youden_max_vector':r(J),'youden_from_reported_threshold':r(t+s-1),
            'auc_native_trapezoid':A,'printed_auc':Au}
    return {'curve_selectors_axis_unit':obs,'p_correspondence':{
             'male_bCtn_vs_CEA':[.702,'.058',r(erfc(.702/sqrt(2)))],
             'female_bCtn_vs_CEA':[2.578,'<.001',r(erfc(2.578/sqrt(2)))]}}


def table(e,k):
    return [[norm(' '.join(n.itertext())) for n in list(z)] for z in e.xpath(f'//table-wrap[@id="{k}"]//tr')]


def cropref(a, wh, B):
    w,h=wh
    return [round(v*a.shape[1-(i%2)]/(h if i%2 else w)) for i,v in enumerate(B)]


def zhang_roc(a):
    boxes=[(62,38,264,234),(316,38,516,235),(567,38,765,235)]
    obs=[]
    for B,(sens,spec),auc in zip(boxes,[(.8,.491),(.65,.818),(.45,.677)],[.793,.724,.683]):
        X,Y,U,V=cropref(a,(794,447),B)
        s=a[Y:V+1,X:U+1].astype(int)
        rr,gg,bb=s.transpose(2,0,1)
        ys,xs=np.where((rr-gg>12)&(rr-bb>12))
        x=1-spec
        sx=np.round(x*(U-X))
        Q=ys[np.abs(xs-sx)<=round(2*a.shape[1]/794)]
        lo,hi=[r(v) for v in [1-np.max(Q)/(V-Y),1-np.min(Q)/(V-Y)]]
        y2=1-ys/(V-Y); x2=xs/(U-X)
        BY={}
        for j in np.unique(xs):
            BY[int(j)]=float(np.median(y2[xs==j]))
        xx=[j/(U-X) for j in BY]
        yy=list(BY.values())
        A=area([0]+xx+[1],[0]+yy+[1])
        assert abs(A-auc)<.008,(A,auc)
        at_sens=xs[np.abs(ys-(1-sens)*(V-Y))<=round(2*a.shape[0]/447)]
        f_at_sens=[r(float(t)/(U-X)) for t in (at_sens.min(),at_sens.max())]
        f_alt=sens+spec-1
        obs.append({'axes_bbox_xyxy_pixel':[X,Y,U,V],'pixel_half_window':round(2*a.shape[1]/794),
                    'printed_FPR_TPR':[r(x),sens],'trace_Y_range_at_printed_X':[lo,hi],
                    'trace_Band_max_y_minus_x':r(max(y2-x2)),
                    'trace_X_range_at_printed_Y':f_at_sens,
                    'FPR_if_printed_1_minus_specificity_were_Youden':r(f_alt),
                    'candidate_in_X_range_at_printed_sensitivity':f_at_sens[0]<=f_alt<=f_at_sens[1],
                    'printed_point_Youden':r(sens+spec-1),'sampled_trapezoid_auc':A,'printed_auc':auc})
    assert obs[0]['trace_Y_range_at_printed_X'][0]>.86 and obs[2]['trace_Y_range_at_printed_X'][0]>.56
    lo,hi=obs[1]['trace_Y_range_at_printed_X']
    assert lo-.008<=.65<=hi+.008
    assert [v['candidate_in_X_range_at_printed_sensitivity'] for v in obs]==[True,False,True]
    return obs


def zhang_km(a):
    def row(B,kind):
        X,Y,U,V=cropref(a,(694,1015),B)
        rr,gg,bb=a[Y:V,X:U].astype(int).transpose(2,0,1)
        sel=(rr-bb>17)&(rr-gg>17) if kind=='red' else (bb-rr>12)&(gg-rr>8)
        yy=np.where(sel)[0]
        assert len(yy)
        return Y+float(np.median(yy))
    y1=row((395,274,400,284),'red')
    early=row((413,275,423,289),'blue')
    # Panel D axis spans about 180 px at original 694x1015; allow 177–184 px in both encodings.
    sy=a.shape[0]/1015
    delta=(early-y1)/sy
    drop=delta/180
    conservative=[r(max(0,delta-1.1)/184),r((delta+1.1)/177)]
    yblue=row((532,298,542,318),'blue')
    yred=row((532,348,542,364),'red')
    assert 0<drop<1/39 and 0<conservative[0]<conservative[1]<1/39,(drop,conservative)
    return {'shape_xy':[a.shape[1],a.shape[0]],'native_y_origin_early_blue_near_60m_blue_red':[r(x) for x in [y1,early,yblue,yred]],
            'legend_blue_red':['With vascular invasion','Without vascular invasion'],
            'curve_red_and_blue_0_to_1_pixel_height_nominal':r(180*sy),
            'early_blue_drop_from_one':r(drop),'conservative_drop_with_pixel_padding':conservative,
            'min_first_nonzero_event_drop_if_n_39':r(1/39),
            'curves_approx_60mo_blue_red':[r(1-(yblue-y1)/(180*sy)),r(1-(yred-y1)/(180*sy))]}


def zhang(c):
    E=etree.parse(str(c/'PMC13237999.1.xml'))
    t={k:table(E,k) for k in ('Tab1','Tab2','Tab3','Tab4')}
    pattern=re.compile(r'N0|N1a|N1b')
    n0=[int(re.match(r'\d+',q[-1])[0]) for q in t['Tab1'] if any(pattern.fullmatch(i) for i in q[:-1])]
    n1=[[int(re.match(r'\d+',v)[0]) for v in q[-3:-1]] for q in t['Tab2'] if any(pattern.fullmatch(i) for i in q[:-3])]
    n2=[[int(re.match(r'\d+',v)[0]) for v in q[-3:-1]] for q in t['Tab3'] if any(pattern.fullmatch(i) for i in q[:-3])]
    n3=[int(q[2 if q[0]=='N' else 1]) for q in t['Tab4'] if any(pattern.fullmatch(i) for i in q[:2])]
    assert n0==[49,16,75] and n3==[11,49,16] and [sum(q) for q in n1]==[sum(q) for q in n2]==n0
    sizes=[sum(q) for q in zip(*n1)]; ki=[sum(q) for q in zip(*n2)]
    assert sizes==[67,73] and ki==[65,75]
    ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    with ZipFile(c/'13000_2026_1787_MOESM1_ESM.docx') as f:
        S=etree.fromstring(f.read('word/document.xml'))
    A1=S.xpath('//w:tbl',namespaces=ns)[0]
    nodal_pairs=[]
    for rr in A1.xpath('./w:tr',namespaces=ns):
        q=[''.join(z.xpath('.//w:t/text()',namespaces=ns)) for z in rr.xpath('./w:tc',namespaces=ns)]
        if len(q)==3 and q[1].startswith('N'):
            nodal_pairs.append(q[1:])
    assert nodal_pairs==[['N0vsN1','0.814'],['N0vsN2','<0.001'],['N1vsN2','<0.001']]
    with fitz.open(c/'PMC8683221.1.pdf') as d:
        x=txt(d,0).lower()
        assert all(k in x for k in ['327 patients','ki67 proliferative index','tumor necrosis'])
    d1=[r(100*x/140) for x in [102,38]]
    A={};K={}
    for f in ['zhang-pub.pdf','PMC13237999.1.pdf']:
        with fitz.open(c/f) as d:
            q=txt(d,5)
            assert all(k in q for k in ['N0 11','N1a 49','N1b 16','T4 11']),q[:900]
            m=txt(d,4)
            assert all(k in m for k in ['with vascular invasion','median progression-free survival (PFS) was 32.0 months','133 had complete follow-up'])
            assert all(k in m for k in ['11 developed recurrence','9 developed distant metastases','duration of 43 months'])
            A[f]=obj(d,144)
            K[f]=obj(d,128)
    assert np.array_equal(*A.values()) and np.array_equal(*K.values())
    S={'archive_jpg':zhang_roc(jpg(c/'13000_2026_1787_Fig5_HTML.jpg')),
       'published_PDF_xref144':zhang_roc(A['zhang-pub.pdf'])}
    km={'archive_jpg':zhang_km(jpg(c/'13000_2026_1787_Fig4_HTML.jpg')),
        'published_PDF_xref128':zhang_km(K['zhang-pub.pdf'])}
    # Testable rounding footprint, not a claim of the publication's actual risk set.
    candidates={}
    for n in range(1,121):
        v=[[k for k in range(n+1) if abs(k/n-x)<.0005] for x in [.291,.182,.127]]
        if all(v): candidates[n]=v
    positives={n:[[k for k in range(n+1) if abs(k/n-q)<.0005] for q in [.80,.65,.45]]
               for n in range(1,22)}
    positives={n:v for n,v in positives.items() if all(v)}
    assert candidates=={55:[[16],[10],[7]],110:[[32],[20],[14]]} and positives=={20:[[16],[13],[9]]}
    return {'N0_N1a_N1b_baseline':n0,'stratified_IMTCGS_N_counts':n1,'stratified_Ki67_N_counts':n2,
            'Table4_N_block_printed_counts':n3,'Table4_N_total':sum(n3),'Table4_T4_and_previous_two_nodal_baseline_counts':[11,49,16],
            'Supplement_S1_nodal_pair_original_labels_and_P':nodal_pairs,
            'multifocality_count_control':[102,38],'multifocality_printed_vs_arithmetic_pct':[[73.9,26.1],d1],
            'Figure5_red_ROC_counts_and_digitization':S,
            'Figure5_conditional_decimal_numeric_footprint':{'positive_n_TP_by_curve':positives,'negative_n_FP_by_curve':candidates},'Figure4D_KM_legend_and_initial_drop':km,
            'same_decoded_published_image_identity_across_two_pdfs':True,
            'conditional_KM_bound_at_32_if_43_is_raw_followup_median_and_max21_events':r((67-21)/67)}


def image_audit(c):
    import cv2 as cv
    cv.setNumThreads(1)
    d1=[(x+28,y+28,X-12,Y-22) for y,Y in [(0,176),(176,354),(354,530)] for x,X in [(0,263),(263,527),(527,794)]]
    d2=[(x+37,y+38,X-22,Y-26) for y,Y in [(0,223),(223,448)] for x,X in [(0,397),(397,794)]]
    d3=[(75,65,722,459),(76,530,725,855)]
    ds=[('CNCC_1','13000_2026_1787_Fig1_HTML.jpg',(794,530),d1),
        ('CNCC_2','13000_2026_1787_Fig2_HTML.jpg',(794,448),d2),
        ('IMTCGS_1','jco-40-96-g003.jpg',(792,916),d3)]
    finder=cv.SIFT_create(nfeatures=600,contrastThreshold=.018)
    def cut(a,w,b):
        x,y,X,Y=cropref(a,w,b)
        return (x,y,X,Y),a[y:Y,x:X]
    def pre(a):
        g=cv.cvtColor(a,cv.COLOR_RGB2GRAY)
        f=235/max(g.shape)
        g=cv.resize(g,None,fx=f,fy=f,interpolation=cv.INTER_AREA if f<1 else cv.INTER_CUBIC)
        kp,des=finder.detectAndCompute(g,None)
        return g,np.float32([k.pt for k in kp]),des
    U={}; boxes={}
    for nam,file,wh,b in ds:
        a=jpg(c/file)
        for j,B in enumerate(b):
            k=nam,j+1; bx,q=cut(a,wh,B)
            U[k]=(pre(q),pre(q[:,::-1].copy()))
            boxes[k]=bx
    def match(F,G):
        a,P,d=F; b,Q,e=G
        if d is None or e is None or min(len(d),len(e))<2:return (0,0,None)
        mf=cv.BFMatcher(cv.NORM_L2)
        rr=[m for m,n in mf.knnMatch(d,e,k=2) if m.distance<.74*n.distance]
        if len(rr)<4:return (0,0,None)
        X=np.float32([P[m.queryIdx] for m in rr]);Y=np.float32([Q[m.trainIdx] for m in rr])
        cv.setRNGSeed(64)
        M,g=cv.estimateAffinePartial2D(X,Y,ransacReprojThreshold=2.5,maxIters=1400,refineIters=12)
        if M is None:return (0,0,None)
        g=g.ravel()>0; n=int(g.sum()); area=float(cv.contourArea(cv.convexHull(Y[g]))) if n>=3 else 0.
        if n<10 or area<400:return (n,r(area),None)
        q=cv.warpAffine(a,M,b.shape[::-1]); v=cv.warpAffine(np.ones(a.shape,np.uint8),M,b.shape[::-1],flags=cv.INTER_NEAREST)
        z=cv.erode(v,np.ones((7,7),np.uint8)).astype(bool)
        if int(z.sum())<400:return(n,r(area),None)
        hh=lambda a:a.astype('float32')-cv.GaussianBlur(a.astype('float32'),(0,0),1.6)
        return (n,r(area),r(np.corrcoef(hh(q)[z],hh(b)[z])[0,1]))
    rr=[]; controls={}
    for k,l in combinations(U,2):
        for flip in (0,1):
            rr.append((match(U[k][flip],U[l][0]),k,l,bool(flip)))
    with fitz.open(c/'PMC13237999.1.pdf') as D:
        for k in [('CNCC_1',1),('CNCC_1',8),('CNCC_2',3)]:
            b=next(x for x in ds if x[0]==k[0])
            ix=114 if k[0]=='CNCC_1' else 121
            rr0=obj(D,ix)
            bx,q=cut(rr0,b[2],b[3][k[1]-1])
            u=boxes[k]
            q=cv.resize(q,(u[2]-u[0],u[3]-u[1]),interpolation=cv.INTER_AREA)
            m=match(U[k][0],pre(q))
            controls[str(k)]={'figure_pdf_object':ix,'box_xyxy_from_pdf_object':bx,'matches':m}
            assert m[0]>=12 and m[1]>=400 and m[2]>=.65,m
    chosen=[v for v in rr if v[0][0]>=12 and v[0][1]>=400 and v[0][2] is not None and v[0][2]>=.65]
    return {'n_panels':Counter(k for k,x in U),'n_distinct_pairs':len(rr)//2,'n_total_attempts':len(rr),
            'official_pdf_archive_jpg_same_panel_controls':controls,'max_consensus_distinct':max(z[0][0] for z in rr),
            'all_pairs_meeting_cutoff':chosen,'all_crop_xyxy':{str(k):b for k,b in boxes.items()}}


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('--cache-dir',type=Path,default=Path('cache'))
    p.add_argument('--offline',action='store_true')
    p.add_argument('--out',type=Path,default=Path('results.json'))
    a=p.parse_args(); c=fetch(a.cache_dir,a.offline)
    O={'liu_West_China':liu(c),'zhang_CNCC':zhang(c),'public_histology_screen':image_audit(c)}
    a.out.write_text(json.dumps(O,ensure_ascii=False,sort_keys=True,indent=2)+'\n')

if __name__=='__main__':main()
