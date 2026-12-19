#!/usr/bin/env python3
"""Read public PanNET original article tables and figures; release aggregate data only."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from fractions import Fraction
from io import BytesIO
from itertools import combinations
from math import comb, erfc, log, sqrt
from pathlib import Path
import json
import re
import subprocess

import fitz
import numpy as np
from PIL import Image
from lxml import etree


def normalize(s):
    return re.sub(r'\s+', ' ', s).strip()


def fetch(c, offline):
    manifest = json.loads(Path(__file__).with_name('sources.json').read_text())
    c.mkdir(parents=True, exist_ok=True)
    for f, info in manifest['files'].items():
        p = c / f
        if not p.is_file() and not offline:
            subprocess.run(['curl', '-fLsS', '--max-time', '95', '--retry', '2', info['url'], '-o', str(p)], check=True)
        assert p.is_file(), f
        assert sha256(p.read_bytes()).hexdigest() == info['sha256'], f
    return c


def tab(xml, tid):
    return [[normalize(' '.join(x.itertext())) for x in list(r)]
            for r in xml.xpath(f'//table-wrap[@id="{tid}"]//tr')]


def page_text(d, j):
    return normalize(d[j].get_text(sort=False)).replace('−', '–')


def sround(x):
    return round(float(x), 9)


def fisher2(a, n, c, m):
    # Hypergeometric support under fixed margins; exact probability ordering as R fisher.test.
    k, N = a+c, n+m
    den = comb(N, n)
    probs = [Fraction(comb(k, r)*comb(N-k, n-r), den) for r in range(max(0,k-m), min(k,n)+1)]
    obs = Fraction(comb(k, a)*comb(N-k, n-a), den)
    return sround(sum(p for p in probs if p<=obs))


def chisquare(a, n, c, m):
    b, d, N = n-a, m-c, n+m
    D = n*m*(a+c)*(b+d)
    diff = abs(a*d-b*c)
    return {k:sround(erfc(sqrt(N*max(0,diff-off)**2/D/2))) for k, off in
            [('pearson', 0), ('yates',N/2)]}


def pixpage(d, j, h):
    p = d[j]
    z = h/p.rect.height
    q = p.get_pixmap(matrix=fitz.Matrix(z,z), alpha=False)
    return np.frombuffer(q.samples, dtype=np.uint8).reshape(q.height,q.width,3)


def rgb_image(path):
    return np.asarray(Image.open(path).convert('RGB'))


def pdf_rgb(d, ref):
    return np.asarray(Image.open(BytesIO(d.extract_image(ref)['image'])).convert('RGB'))


def hbsn(c):
    # Publication assembled PDF and PMC PDF have the same first 12 logical pages.
    source = ['PMC10282677.1.pdf','zhou-pub2.pdf']
    maps=[]
    for f in source:
        with fitz.open(c/f) as d:
            q=[page_text(d,j) for j in (1,2,3,5,8)]
            p = d[5]
            # PDF units from page origin; excludes all other graphical/text material.
            def primary_words(lo,hi):
                w = [re.fullmatch(r'(\d+)T(?:[12])?', d[4]) for d in p.get_text('words')
                     if lo<d[0]<hi and 264<d[1]<267]
                return [int(x[1]) for x in w if x]
            gs = [primary_words(85,179),primary_words(180,272)]
            assert [len(s) for s in gs]==[17,11], f
            assert [len(set(s)) for s in gs]==[17,10] and not set(gs[0])&set(gs[1])
            assert all('52.9% vs. 9.1%' in q[i] for i in (2,4)),f
            assert re.search(r'P\s*=\s*0\.041', q[2]) and re.search(r'P\s*=\s*0\.016',q[4]),f
            assert all(x in q[3] for x in ('DNMT1','Variants per sample','Frequently mutated genes')), f
            assert all(x in q[1] for x in ('29 normal tissues','28 primary tumors','21 liver metastases','16 of these cases')), f
            assert all(x in q[0] for x in ('16 cases','14 cases','unmatched')), f
            maps.append(gs)
    assert maps[0]==maps[1]
    supplement={}
    classified=[]
    expected=[(127,64,155),(201,38,44),(201,38,44),(67,114,168),(67,114,168),(78,164,73)]
    xx=[222,268,315,360,408,455]
    yy=[round(157.55+15.745*i) for i in range(30)]
    for f in ['zhou-supp.pdf','hbsn-12-03-302-supplementary.pdf']:
        with fitz.open(c/f) as d:
            a=pixpage(d,2,1300)
            assert 'Figure S1' in page_text(d,2)
        k=np.asarray([[np.max(np.abs(a[y,x].astype(int)-v))<=34
                       for x,v in zip(xx,expected)] for y in yy])
        classified.append(k)
        pairs=(k[:,1]|k[:,2])&(k[:,3]|k[:,4])
        assert list(k.sum(axis=0))==[29,27,1,18,3,1], (f,k.sum(axis=0))
        assert int(np.sum(pairs))==16
        assert int(np.sum(k.any(axis=1)))==29
        supplement[f]={'normal_primary1_primary2_liver1_liver2_parathyroid': k.sum(axis=0).tolist(),
                       'n_biospecimens':int(k.sum()),'paired_tumor_liver_donors':int(pairs.sum()),
                       'represented_donors':int(k.any(axis=1).sum()),
                       'excluded_rows':int((~k.any(axis=1)).sum()),
                       'one_two_primary_donor_in_nonmetastatic_figure':bool(set(np.where(k[:,2])[0]+1)<=set(maps[0][1]))}
    assert np.array_equal(*classified)
    assert set(np.where(classified[0][:,1]|classified[0][:,2])[0]+1)==set(maps[0][0]+maps[0][1])
    assert all(v['one_two_primary_donor_in_nonmetastatic_figure'] for v in supplement.values())
    # Curves and prior indexes store no donor identifiers.
    im=rgb_image(c/'hbsn-12-03-302-f2.jpg')
    def bar(y0,y1,base):
        roi=im[y0:y1,base:788].astype(int)
        r,g,b=roi.transpose(2,0,1)
        sel=(r-g>70)&(r-b>60) if y0<395 else (b-r>40)&(g-r>25)
        xs=np.where(sel.sum(axis=0)>=1)[0]
        return int(xs.max()+base)
    endpoints=[bar(392,395,454),bar(395,398,454)]
    vals=[(x-453)/(788-453)*60 for x in endpoints]
    assert abs(vals[0]-52.9)<1.0 and abs(vals[1]-9.1)<1.0,(endpoints,vals)
    px=lambda a,n,c,m:dict(fisher=fisher2(a,n,c,m),**chisquare(a,n,c,m))
    pos=[]
    for n,v in zip((17,11),(52.9,9.1)):
        uu=[i for i in range(n+1) if abs(i/n*100-v)<.05]
        assert len(uu)==1
        pos.append(uu[0])
    assert pos==[9,1]
    return {'denominator_Fig2A_lesions':[17,11],'denominator_Fig2A_donors':[17,10],
            'DNMT1_printed_results_and_discussion_p':[0.041,0.016],'DNMT1_figures_implied_positive_counts':pos,
            'DNMT1_Fig2D_jpg':{'dimensions_xy':[im.shape[1],im.shape[0]],'bar_endpoint_x':endpoints,
            'axes_0_60_x':[453,788],'percent_pixel_estimate':[sround(v) for v in vals],
            'p_from_counts':px(9,17,1,11),'p_from_any_positive_per_donor':px(9,17,1,10)},
            'S1_render_grid':{'width_height':[738,1300],'x_centers':xx,'first_y':157.55,'step_y':15.745,
                'sample_rgb_max_channel_tolerance':34,'rgb_reference_by_column':expected},
            'two_S1_sources':supplement}


def parse_cox(s):
    m=re.fullmatch(r'([0-9.]+) \(([0-9.]+)[–-]([0-9.]+)\) (< ?)?([0-9.]+)',s)
    if not m: return None
    h,l,u,p=[float(m[i]) for i in (1,2,3,5)]
    def err(v,i):
        return .5 * 10**(-len(m[i].partition('.')[2]))
    hl,hu=h-err(h,1),h+err(h,1)
    ll,lu=l-err(l,2),l+err(l,2)
    ul,uu=u-err(u,3),u+err(u,3)
    g0,g1=sqrt(ll*ul),sqrt(lu*uu)
    se=(log(u)-log(l))/(2*1.959963984540054)
    return {'published':[h,l,u,('<' if m[4] else '')+m[5]],
            'ci_crosses_1':l<1<u,
            'published_p_below_05':p<.05,
            'Wald_center':sround(sqrt(l*u)),
            'rounding_allows_Wald_identity':max(hl,g0)<=min(hu,g1),
            'Wald_p_with_log_interval_width_as_SE':sround(erfc(abs(log(h))/se/sqrt(2)))}


def extract_yang_img(a):
    # Each representation calibrated directly from its plot ticks.
    high = a.shape[1]>1000
    W,H=(a.shape[1],a.shape[0])
    hsv=np.asarray(Image.fromarray(a).convert('HSV'))
    x, y0, y1 = (416,46,783) if high else (208,23,391)
    xw=2 if high else 1
    out=[]
    for label,(low,up),hue in [
            ('G1',(85,140), [(130,175)]),('G2',(145,205),[(225,255),(0,1)]),
            ('G3_NET',(244,278),[(4,35)]),('G3_NEC',(329,371),[(55,125)])]:
        yr=range(round(low*H/460),round(up*H/460))
        def score(y):
            band=hsv[y,x-xw:x+xw+1]
            hs=np.logical_or.reduce([(band[:,0]>=lo)&(band[:,0]<=hi) for lo,hi in hue])
            return float((band[:,1].astype(float)*hs).sum())
        y=max(yr,key=score)
        v=(y1-y)/(y1-y0)*100
        out.append({'group':label,'x_y':[x,y],'percent':sround(v)})
    return out


def yang(c):
    e=etree.parse(str(c/'PMC7510074.1.xml'))
    A=tab(e,'Tab2'); B=tab(e,'Tab3')
    # Header/explicit component table, 2010 G3 is the sum of the two 2017 G3 groups.
    assert '172' in A[1][4] and '480' in A[1][-1]
    labels=['Female','Non-functional','Incidental diagnosis','Diagnosis after 2010','Body/tail','″R0 C',
            'Postoperative medical therapy D','Vascular infiltration','Lymph involvement','Distant metastasis E',
            'Out of contact','Dead at follow-up']
    clean={r[0]:r[1:] for r in A if len(r)==7 and r[0] in labels}
    read={k:[int(re.match(r'\d+',t).group()) for t in r] for k,r in clean.items()}
    counts={k:{'counts':[v for v in rr],'component_2017_four_sum':sum(rr[:4]),
               'component_2017_G3_sum':sum(rr[2:4]),'aggregate_match':[sum(rr[:4])==rr[5],sum(rr[2:4])==rr[4]]}
               for k,rr in read.items()}
    assert [k for k,v in counts.items() if not all(v['aggregate_match'])]==['″R0 C']
    rows={}
    previous=''
    for r in B:
        if len(r)==1 and (not previous.startswith("Grading by WHO") or "Grading by WHO" in r[0]): previous=r[0]
        if len(r)==4:
            rec=[parse_cox(t) for t in r[1:]]
            if any(rec): rows[previous+' / '+r[0]]=rec
    alltests=[g for r in rows.values() for g in r if g]
    mismatch=sum(g['ci_crosses_1'] and g['published_p_below_05'] for g in alltests)
    centerm=sum(not g['rounding_allows_Wald_identity'] for g in alltests)
    for f in ['PMC7510074.1.pdf','yang-pub.pdf']:
        with fitz.open(c/f) as d:
            for t in ('33 (82.5%)','46 (70.7%)','89 (84.8%)','339 (70.6%)','99 (45.3%)','56 (69.1%)'):
                assert t in page_text(d,4), (f,t)
            for t in ('4.562 (0.983–9.454)','2.445 (0.201–13.374)','0.993 (0.309–1.873)','0.009'):
                assert t in page_text(d,8), (f,t)
    vals={}
    keys=['Vascular infiltration','Lymph involvement','Distant metastasis E']
    for k,p in zip(keys,[.035,.019,.041]):
        v=read[k]; a=sum(v[:3]);b=v[3]
        vals[k]={'reports_percent_from_counts':[sround(a/372*100),sround(b/108*100)],
                 'count_compare_NEC_vs_NET_P_printed':p,'count_two_sided_fisher':fisher2(b,108,a,372),
                 **chisquare(b,108,a,372)}
    with fitz.open(c/'yang-v2.pdf') as d:
        v2 = normalize(' '.join(p.get_text() for p in d))
        v2_compact = re.sub(r'\s+', '',v2)
        for val in ('33(82.5%)','46(70.7%)','89(84.8%)','339(70.6%)','99(45.3%)',
                    '4.562(0.983–9.454)','2.445(0.201–13.374)'):
            assert val in v2_compact, val
        for val in ('45.7±15.2','52.7±10.2','5.6±3.5','5.9±4.1','5.1±3.9'):
            assert val in v2_compact, val
    tumor_mean = A[8][3:6]
    assert tumor_mean==['5.6 ± 3.5','5.9 ± 4.1','5.1 ± 3.9']
    tumor_collapsed={'table_displays_cm':[5.6,5.9,5.1],
                     'rounding_allowed_mixture_bounds_cm':[5.55,5.95],
                     'rounding_allowed_printed_2010_G3_cm':[5.05,5.15],
                     'weighted_full_64_plus_108_expected_cm':sround((5.6*64+5.9*108)/172),
                     'preprint_confirms_statistic_is_mean':True}
    imgs={}
    for f in ['PMC7510074.1.pdf','yang-pub.pdf']:
        with fitz.open(c/f) as d:
            imgs[f]=pdf_rgb(d,296)
    pdfj=imgs['PMC7510074.1.pdf']
    assert np.array_equal(pdfj,imgs['yang-pub.pdf'])
    control={'publisher_figure_pdfs_decoded_pixel_identity':True,
             'fig1_60mo':{'archived_jpg':extract_yang_img(rgb_image(c/'12885_2020_7356_Fig1_HTML.jpg')),
                          'pdf_xref_296':extract_yang_img(pdfj)},
             'expected_pct_from_tab2':[75.8,58.4,35.1,11.1]}
    for v in control['fig1_60mo'].values():
        assert all(abs(a['percent']-b)<1.6 for a,b in zip(v,control['expected_pct_from_tab2'])),v
    return {'n_Cox_cells':len(alltests),'n_nominal_P_lt_.05_and_CI_crosses_1':mismatch,
            'n_outside_symmetric_log_Wald_center_even_with_rounding':centerm,
            'table_3_cox_rows':rows,'table_2_aggregate_checks':counts,'diameter_same_observations_mixture':tumor_collapsed,
            'table_2_reported_and_implied_percentages':{
                 'vascular_aggregate':[45.3,sround(99/480*100)],
                 'loss_aggregate':[20.4,sround(100/480*100)],
                 '2017_NEC_G3_deaths_if_followup_85':[69.1,sround(56/85*100)]},
            'independent_fig1_survival_positive_control':control,'secondary_two_group_test_recalculation':vals}


def microscopy(c):
    import cv2 as cv
    cv.setNumThreads(1)
    files=[
      ('Zhang_2','fendo-13-941210-g002.jpg','PMC9399842.1.pdf',98,
         [(x+5,y+7,X-5,Y-12) for y,Y in [(26,179),(230,383)] for x,X in [(0,196),(199,397),(401,597),(600,794)]]),
      ('Shi_1','13000_2020_1030_Fig1_HTML.jpg','PMC7488304.1.pdf',151,
         [(x+27,y+28,X-8,Y-10) for y,Y in [(30,245),(272,487),(497,712)] for x,X in [(52,369),(393,709)]]),
      ('Chen_1','fmed-08-620988-g0001.jpg','PMC8131504.1.pdf',125,
         [(x+6,y+7,X-7,Y-7) for y,Y in [(68,190),(205,327),(341,462),(474,598),(612,733)]
          for x,X in [(77,230),(247,400),(443,595),(610,763)]])]
    imgs={}; refs={}; pcontrols={}
    for code,jpg,pdf,ix,boxes in files:
        a=rgb_image(c/jpg)
        imgs[code]=[(j+1,b,a[b[1]:b[3],b[0]:b[2]]) for j,b in enumerate(boxes)]
        if code=='Chen_1':
            with fitz.open(c/pdf) as doc: pa=pdf_rgb(doc,ix)
            for j in [0,1,10,15]:
                b=boxes[j]
                bx=[round(v*pa.shape[1+(i%2)*-1]/a.shape[1+(i%2)*-1]) for i,v in enumerate(b)]
                x,y,X,Y=bx; refs[j+1]=(bx,pa[y:Y,x:X])
    finder=cv.SIFT_create(nfeatures=500,contrastThreshold=.018)
    def prep(a):
        g=cv.cvtColor(a,cv.COLOR_RGB2GRAY)
        if min(g.shape)<150:
            f=150/min(g.shape); g=cv.resize(g,None,fx=f,fy=f,interpolation=cv.INTER_CUBIC)
        kp,d=finder.detectAndCompute(g,None)
        return g,np.float32([k.pt for k in kp]),d
    def match(u,v):
        a,A,du=u; b,B,dv=v
        if du is None or dv is None or min(len(du),len(dv))<2:return 0,0.,None
        m=cv.BFMatcher(cv.NORM_L2)
        g=[x for x,y in m.knnMatch(du,dv,k=2) if x.distance<.76*y.distance]
        if len(g)<4:return 0,0.,None
        X=np.float32([A[q.queryIdx] for q in g]); Y=np.float32([B[q.trainIdx] for q in g])
        cv.setRNGSeed(62)
        M,w=cv.estimateAffinePartial2D(X,Y,ransacReprojThreshold=2.5,maxIters=1000,refineIters=10)
        if M is None:return 0,0.,None
        w=w.ravel()>0; n=int(w.sum())
        hull=float(cv.contourArea(cv.convexHull(Y[w]))) if n>=3 else 0.
        if n<10 or hull<400:return n,round(hull,2),None
        W=cv.warpAffine(a,M,b.shape[::-1])
        mask=cv.warpAffine(np.ones(a.shape,np.uint8),M,b.shape[::-1],flags=cv.INTER_NEAREST)
        mask=cv.erode(mask,np.ones((9,9),np.uint8)).astype(bool)
        if mask.sum()<400:return n,round(hull,2),None
        hh=lambda a : a.astype(np.float32)-cv.GaussianBlur(a.astype(np.float32),(0,0),1.5)
        return n,round(hull,2),round(float(np.corrcoef(hh(W)[mask],hh(b)[mask])[0,1]),6)
    U={(k,j):(prep(p),prep(p[:,::-1].copy())) for k,v in imgs.items() for j,_,p in v}
    for j,b,a in imgs['Chen_1']:
        if j not in refs: continue
        bb,B=refs[j]
        B=cv.resize(B,a.shape[1::-1],interpolation=cv.INTER_AREA)
        pcontrols[str(j)]={'boxes_xyxy_figure_archive_jpg_and_pdf':[b,bb],
            'match_inliers_hull_highpass_r':match(U['Chen_1',j][0],prep(B))}
    assert all(n>=12 and h>=400 and c is not None and c>=.65 for n,h,c in (v['match_inliers_hull_highpass_r'] for v in pcontrols.values())),pcontrols
    matches=[]
    for k,l in combinations(U,2):
        for flip in range(2):
            n,h,c=match(U[k][flip],U[l][0])
            matches.append((n,h,c,k,l,bool(flip)))
    return {'n_panels':{k:len(v) for k,v in imgs.items()},'boxes_half_open':{k:[b for _,b,_ in v] for k,v in imgs.items()},
            'n_distinct_pairs':len(matches)//2,'n_match_attempts':len(matches),'same_panel_archive_pdf_controls':pcontrols,
            'max_match_inliers':max(v[0] for v in matches),
            'n_distinct_eligible_attempts_affine_min_12_hull_400_r_.65':sum(
                a>=12 and b>=400 and c is not None and c>=.65 for a,b,c,*_ in matches)}


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('--cache-dir',type=Path,default=Path('cache'))
    p.add_argument('--offline',action='store_true')
    p.add_argument('--out',type=Path,default=Path('results.json'))
    a=p.parse_args(); c=fetch(a.cache_dir,a.offline)
    out={'zhou_HBSN':hbsn(c),'yang_West_China':yang(c),'public_histology_screen':microscopy(c)}
    a.out.write_text(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
