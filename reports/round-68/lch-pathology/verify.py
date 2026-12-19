#!/usr/bin/env python3
"""Reproduce public LCH source-figure grades, curve arithmetic, and denominators."""
import argparse
from collections import Counter
from hashlib import sha256
from io import BytesIO
from itertools import combinations,product
from math import comb, log, sqrt, hypot
import math
import json
from pathlib import Path
import re
import subprocess
from urllib.request import urlopen, Request
import cv2 as cv
import fitz
from lxml import etree
import numpy as np
from PIL import Image
from scipy.stats import chi2_contingency, fisher_exact, spearmanr

HERE=Path(__file__).resolve().parent
def px(a,z):
    q=a.extract_image(z)
    return np.array(Image.open(BytesIO(q['image'])).convert('RGB'))
def text(e):return ' '.join(' '.join(e.itertext()).split())
def require(s,*items):
    for i in items:
        assert i in s,i
def pdt(c,file,pg=None):
    cmd=['pdftotext','-layout']
    if pg is not None:
        cmd+=['-f',str(pg),'-l',str(pg)]
    return subprocess.check_output(cmd+[str(c/file),'-'],text=True,stderr=subprocess.DEVNULL)
def linefind(s,pat):
    lines=[x for x in s.splitlines() if re.search(pat,x)]
    assert len(lines)==1, (pat,lines)
    return lines[0]
def precis(x):return round(float(x),12)
def ffh(a):
    """Fisher–Freeman–Halton probability ordering with exactly fixed margins."""
    a=np.array(a,dtype=int); assert a.shape==(3,3)
    rs=list(map(int,a.sum(1))); cs=list(map(int,a.sum(0)))
    def arrangements(n,cols):
        for i in range(min(cols[0],n)+1):
            for j in range(min(cols[1],n-i)+1):
                k=n-i-j
                if 0<=k<=cols[2]: yield (i,j,k)
    def weight(row,cols):
        v=1
        for i,j in zip(row,cols):v*=comb(j,i)
        return v
    ar=list(map(int,a[0])); bc=[x-y for x,y in zip(cs,ar)]
    w0=weight(ar,cs)*weight(list(map(int,a[1])),bc)
    den=comb(sum(cs),rs[0])*comb(sum(cs)-rs[0],rs[1])
    tail=0;all_w=0;nt=0
    for u in arrangements(rs[0],cs):
        c=[x-y for x,y in zip(cs,u)];v=weight(u,cs)
        for w in arrangements(rs[1],c):
            q=v*weight(w,c);all_w+=q;nt+=1
            if q<=w0:tail+=q
    assert all_w==den
    return dict(P=precis(tail/den),fixed_margin_tables=nt)
def cs(a,correction=False):
    u=chi2_contingency(a,correction=correction)
    return dict(chi2=precis(u.statistic),P=precis(u.pvalue),df=int(u.dof),min_expected=precis(u.expected_freq.min()))
def test2(a):
    return dict(counts=a,Pearson=cs(a),Yates=cs(a,True),Fisher_2sided_P=precis(fisher_exact(a)[1]))
def paired(both,tissue_only,blood_only,neither):
    n=both+tissue_only+blood_only+neither
    d=tissue_only+blood_only
    return dict(n=n,counts=[both,tissue_only,blood_only,neither],
      positivity={'tissue':precis((both+tissue_only)/n),'blood':precis((both+blood_only)/n)},
      exact_two_sided_McNemar=precis(min(1,2*sum(comb(d,k) for k in range(min(tissue_only,blood_only)+1))/2**d)))
def panel_score(a,x,edges,minval,dx=0,dy=0):
    y=np.floor(edges[0]+(np.arange(48)+.5)*(edges[1]-edges[0])/48).astype(int)+dy
    rg=a[y,x+dx-10:x+dx+11,:2].mean((1,2))
    real=(1-rg/255)*(4-minval)+minval
    return np.rint(real).astype(int),real
def ccr6(c):
    d=fitz.open(str(c/'PMC12005938.1.pdf'));a=px(d,83)
    assert a.shape==(1600,978,3)
    assert any(t[0]==83 for t in d[5].get_images())
    rect=d[5].get_image_rects(83)[0]
    j=etree.parse(str(c/'PMC12005938.1.xml'))
    T=lambda n:j.xpath('//table-wrap[@id=$x]',x='T'+str(n))[0]
    tb3=T(3); t=text(tb3)
    require(t,'n = 48','17.188','0.002','includes “−” and “+,”','includes “+ −” and “++,”','“+++.”')
    f=j.xpath('//fig[label="Figure 3."]|//fig[label="Figure 3"]')[0]
    require(text(f),'48 children with LCH')
    sec=j.xpath('//sec[starts-with(title,"3.3.")]')[0]
    require(text(sec),'in the same samples')
    get=lambda tb,indices:[[int(text(td)) for td in tr.xpath('./td')[indices[0]:indices[1]]] for tr in tb]
    vals=np.array(get(tb3.xpath('.//tbody/tr'),(2,5)))
    assert vals.tolist()==[[15,4,2],[5,17,0],[1,3,1]]
    spec={
        'B6_RNA':(120,(1336,1575),0),'B6_Pro':(192,(1336,1575),0),
        'B7_RNA':(418,(1336,1575),0),'B7_Pro':(504,(1336,1575),0),
        'C6_Pro':(806,(1341,1580),1),'C7_Pro':(878,(1341,1580),1)}
    scores={k:panel_score(a,*v)[0] for k,v in spec.items()}
    stable={};dev={}
    for k,v in spec.items():
        stable[k]=min(int(np.count_nonzero(scores[k]==panel_score(a,*v,dx=dx,dy=dy)[0])) for dx,dy in product((-7,0,7),(-1,0,1)))
        q,e=panel_score(a,*v)
        dev[k]=round(float(max(abs(q-e))),7)
    match={str(k):int(np.count_nonzero(scores[f'B{k}_Pro']==scores[f'C{k}_Pro'])) for k in (6,7)}
    two=scores['C6_Pro'];seven=scores['C7_Pro']
    grade=lambda n:n//2 # 0/1=low, 2/3=med, 4=high
    observed=np.zeros((3,3),dtype=int)
    np.add.at(observed,(grade(seven),grade(two)),1)
    assert observed.tolist()==[[14,9,1],[5,12,0],[2,3,2]],observed
    delta=observed-vals
    aggr=lambda q:dict(counts=q.tolist(),CCR6_columns=q.sum(0).tolist(),CCR7_rows=q.sum(1).tolist(),Pearson=cs(q),exact=ffh(q))
    t2=T(2);eg=get(t2.xpath('.//tbody/tr')[-3:],(2,5))
    require(text(t2),'18.776','0.009')
    return {'PDF_page':6,'PDF_xref':83,'PDF_rectangle_points':list(rect),'native_wh':[978,1600],
      'sampling_x_y_edges_and_colorbar_min':spec,'prototype_RGB_for_blue_scale':'R=G=255*(4-grade)/(4-min), B=255',
      'panel_B_vs_C_protein_cell_agreements_out_of_48':match,'native_center_error_score_max':dev,'neighbor_sample_min_agreements_out_of_48':stable,
      'score_histograms':{k:[int(np.sum(v==i)) for i in range(5)] for k,v in scores.items()},
      'Fig3C_grade_table':aggr(observed),'Table3_published_grade_table':aggr(vals),'Fig3C_minus_Table3':delta.tolist(),
      'minimum_count_of_relabels_given_same_48_and_same_CCR6_class':int(abs(delta).sum()//2),
      'control_T3_reported_pearson':{'chi2':17.188,'P':.002},
      'control_Fig3B_RNA_protein_rank_correlations':{str(k):precis(spearmanr(scores[f'B{k}_RNA'],scores[f'B{k}_Pro']).statistic) for k in (6,7)},
      'Table2_risk_groups_110':{'counts':eg,'reported_chi2':18.776,'reported_P':.009,'published_three_grade_Pearson':cs(eg),'exact':ffh(eg)}}
def jiang(c):
    nm='ji72-journal.pdf'
    p2=pdt(c,nm,2);p3=pdt(c,nm,3);p4=pdt(c,nm,4);p5=pdt(c,nm,5)
    require(p2,'Pearson','Fisher','Kaplan-');require(p4,'Kaplan-Meier')
    row=lambda z:[int(x) for x in re.findall(r'\b(\d+)\s*\(',z)]
    require(linefind(p4,r'\b10\(23\).*\b9\(32\)|\b10\s+\(23\).*\b9\s+\(32\)'),'10','9')
    age_y=row(linefind(p4,r'\b10\s*\(23\).*\b9\s*\(32\)'))
    age_o=row(linefind(p4,r'\b34\s*\(77\).*\b19\s*\(68\)'))
    require(p4,'4.470','0.034','6.796','0.009')
    require(p3,'12(23)','7(37)','41(77)','12(63)')
    require(p5,'98.2±6.2','94.7±5.1','90.2±4.5','87.5±11.7')
    assert age_y==[10,9] and age_o==[34,19]
    require(p4,'35(80)','18(64)','43(98)','21(75)','2(5)','2(7)')
    reg=test2([age_y,age_o]);reg['printed']={'chi2':4.470,'P':.034}
    same=[]
    for u in range(20):
        v=44-u
        if 0<=v<=53:
            for k in (False,True):
                ch=cs([[u,19-u],[v,53-v]],k)['chi2']
                if round(ch,3)==4.470:same.append([u,k,ch])
    yy=52/53
    # If the displayed +/- is Greenwood standard error, algebraic lower bound
    # at a survival estimate S and D observed failures: S*(-log S)/sqrt(D).
    band=(.9015,.9025)
    no_risk_se_lower_bound=min(s*(-log(s))/sqrt(3) for s in band)
    return dict(
       age_six_week=reg,same_margins_possible_tests_matching_printed_chi2=same,
       positive_controls={'system_vs_six_week':test2([[35,18],[9,10]]),
        'risk_organ_vs_six_week':test2([[1,7],[43,21]]),
        'baseline_sex':test2([[34,19],[11,8]])},
       unweighted_KM_age_above_2={'starting_n':53,'reported_five_year_OS':.982,'reported_rounded_lower_edge':.9815,
        'upper_bound_if_at_least_one_death':precis(yy),'if_no_death':1,
        'possible_one_decimal_percent_at_upper_bound_if_death':round(100*yy,1),
        'age_le_2_control_one_death_at_risk_19':{'OS':precis(18/19),'Greenwood_SE':precis(18/19*sqrt(1/(19*18)))}},
       risk_organs_no_reported_OS_SE_check={'starting_n':64,'total_deaths_across_both_groups':4,
        'maximum_deaths_without_risk_organ_if_positive_group_has_death':3,'published_OS_percent_and_plus_minus':[90.2,4.5],
        'Greenwood_SE_min_under_same_KM_estimate_and_counts':precis(no_risk_se_lower_bound)},
       paired_BRAF=paired(14,8,0,27), PDF_physical_pages={'Table1':3,'Table2':3,'Table3':4,'Table4':5})
def bch(c,transcripts):
    f='bch449-rg.pdf';p2=pdt(c,f,2);p3=pdt(c,f,3);p4=pdt(c,f,4);p5=pdt(c,f,5);p6=pdt(c,f,6)
    require(p2,'From January 1, 2014, to June 30, 2018','ChiCTR2000030457')
    require(p4,'Kaplan–Meier method','46 (45.1%)','32 (31.4%)','24 (23.5%)')
    require(p4,'97.6 months','12.5 months','99.3 months','the 402 treated patients','median PFS of 58.3 months','the skin (33.0%)')
    require(p5,'the 396 patients','54.5%','57.7 months')
    require(p6,'median: 71.4 months','Kaplan–Meier curves')
    doc=fitz.open(str(c/f));obj=px(doc,80)
    rr,gg,bb=obj.astype('int16').transpose(2,0,1)
    red=(rr>74)&(rr>gg+32)&(rr>bb+36)
    # Panel E: same exact PDF image, red S1 curve; use color maxima away from labels.
    def y_at(x):
        yy=red[787:865,x-12:x+13].sum(1)
        assert yy.max()>=4
        return int(np.argmax(yy)+787)
    yys={str(x):y_at(x) for x in (1150,1208,1290)}
    cs0=transcripts['conference_skin_subgroup']
    ns,kt,ks=cs0['method_skin_label_n'],cs0['results_subgroup_n'],cs0['source_main_n']
    nn,nd=cs0['effective_printed_numerator'],cs0['effective_printed_denominator']
    assert ns==ks==449 and kt==148 and nn==35 and nd==135
    return dict(publication_physical_pages={'methods':2,'statistics_and_outcomes':4,'first_line':5,'Fig3':6},
       enrollment_year_months=['2014-01','2018-06'], registered=511,OS_initial_total=449,
       OS_fig3a_groups=[236,126,87],PFS_relapse_fig3bc_groups=[190,126,86],PFS_relapse_initial_total=402,
       OS_5y=.982,OS_total_deaths=8,OS_last_death_month=12.5,OS_printed_median_month=97.6,
       OS_area_range_at_last_follow_99_3_if_60_month_rate_as_printed=[precis(.982*99.3),precis(12.5+.982*(99.3-12.5))],
       PFS_reported_as_medians_and_later_survival=[{'n':402,'five_year_PFS':.546,'printed_median_month':58.3},
         {'n':396,'five_year_PFS':.545,'printed_median_month':57.7},
         {'n':72,'five_year_PFS':.692,'printed_median_month':71.4,
         'figure_E_Native_S1_raster_y':yys,'figure_E_y100_and_y0':[686,1118],'pdf_xref':80,'fig_E_pixel_wh':[2093,1197]}],
       paired_BRAF=paired(46,24,0,32), main_skin_percentage_printed=33.0,conference_skin=cs0,
       conference_skin_subgroup_calculated_percent=precis(100*kt/ks),
       conference_first_line_calculated_percent=precis(100*nn/nd),
       possible_responders_in_135_rounding_to_printed_43_percent=[a for a in range(nd+1) if round(100*a/nd,1)==43.0])
def prep(a,flip=False):
 if flip:a=a[:,::-1].copy()
 g=cv.cvtColor(a,cv.COLOR_RGB2GRAY);size=245/max(g.shape)
 return cv.createCLAHE(2.,(8,8)).apply(cv.resize(g,None,fx=size,fy=size,interpolation=cv.INTER_AREA if size<1 else cv.INTER_CUBIC))
def kp(g):
 s=cv.SIFT_create(nfeatures=450,contrastThreshold=.02)
 k,d=s.detectAndCompute(g,None)
 return np.array([x.pt for x in k],np.float32),d
def compare(a,b,af,bf):
 p,ad=af;q,bd=bf
 if ad is None or bd is None or ad.shape[0]<2 or bd.shape[0]<2: return (0,0,None,None)
 m=[x for x,y in cv.BFMatcher().knnMatch(ad,bd,k=2) if x.distance<.75*y.distance]
 if len(m)<5:return (len(m),0,None,None)
 x=np.asarray([p[z.queryIdx] for z in m]);y=np.asarray([q[z.trainIdx] for z in m])
 A,i=cv.estimateAffinePartial2D(x,y,method=cv.RANSAC,ransacReprojThreshold=2.3,maxIters=900)
 if A is None or not .14<=math.hypot(A[0,0],A[1,0])<=8:return (len(m),0,None,None)
 n=int(i.sum())
 def highpass(a):
  a=a.astype('float32');return a-cv.GaussianBlur(a,(0,0),1.9)
 sh=(b.shape[1],b.shape[0]); Aimg=cv.warpAffine(a,A,sh)
 valid=cv.erode(cv.warpAffine(np.ones_like(a),A,sh),np.ones((7,7),np.uint8)).astype(bool)
 ha=highpass(Aimg)[valid];hb=highpass(b)[valid]
 r=float(np.corrcoef(ha,hb)[0,1]) if ha.size>50 and ha.std()>1 and hb.std()>1 else 0.
 return (len(m),n,round(r,6),np.round(A,5).tolist())
def microscopy(c):
    cv.setNumThreads(1);cv.setRNGSeed(6849)
    pool={}
    cache={}
    def add(n,f,p,z,b,style):
        if f not in cache:cache[f]=fitz.open(str(c/f))
        a=px(cache[f],z);h,w=a.shape[:2]
        if b is None:
            i,j=round(.055*w),round(.055*h);b=(i,j,w-i,h-j)
        x,y,u,v=b
        assert 0<=x<u<=w and 0<=y<v<=h
        pool[n]=(a[y:v,x:u],{'source_file':f,'physical_page':p,'object_xref':z,'xyxy':list(b),'label':style})
    for k,z,t in [('A',7,'skin H&E'),('B',9,'bone H&E'),('C',11,'CD1a'),('D',13,'S100')]:
        add('Zhao-2'+k,'multi8.pdf',3,z,None,t)
    for n,p,z,t in [('5left',4,16,'H&E'),('5right',4,18,'H&E'),('6',5,26,'CD1a'),('7',5,28,'S100')]:
        add('Liu-'+n,'high30.pdf',p,z,None,t)
    for i,t in enumerate(('H&E','CD1a','Langerin')):
        add('Xu160-3'+chr(65+i),'PMC7342166.1.pdf',3,12,(i*487+28,27,(i+1)*487-24,350),'adult '+t)
    for n,b,t in [('2A',(90,30,410,275),'H&E'),('2B1',(565,30,888,270),'CD1a'),('2B2',(991,30,1308,270),'Langerin')]:
        add('Yao-'+n,'PMC12005938.1.pdf',5,75,b,t)
    for i,(y,k) in enumerate([(55,'CCR6 RNA'),(284,'CCR6 IHC'),(551,'CCR7 RNA'),(784,'CCR7 IHC'),(1050,'H&E')]):
        for v,(x,t) in enumerate([(53,'Hi'),(362,'Med'),(675,'Low')]):
            add(f'Yao-3A-{i+1}{t}','PMC12005938.1.pdf',6,83,(x,y,x+253,y+182),k+' '+t)
    fs={};imgs={}
    for k,(a,_) in pool.items():
        for m in (False,True):
            g=prep(a,m);imgs[k,m]=g;fs[k,m]=kp(g)
    positive={}
    for k in ('Zhao-2A','Liu-6','Xu160-3A','Yao-3A-1Hi'):
        a,_=pool[k];h,w=a.shape[:2]
        tmp=BytesIO();Image.fromarray(a[h//12:h-h//13,w//11:w-w//16][:,::-1]).save(tmp,format='JPEG',quality=77)
        b=prep(np.array(Image.open(BytesIO(tmp.getvalue())).convert('RGB')),True)
        positive[k]=compare(imgs[k,False],b,fs[k,False],kp(b))
    all_pairs=[]
    for k,l in combinations(pool,2):
        for m in (False,True):
            pos=(k,l,m,*compare(imgs[k,False],imgs[l,m],fs[k,False],fs[l,m]))
            all_pairs.append(pos)
    group=lambda k:k.split('-')[0]
    between=[q for q in all_pairs if group(q[0])!=group(q[1])]
    qualifying=[q for q in all_pairs if q[4]>=14 and (q[5] or 0)>=.59]
    by=lambda q:(-q[4],-(q[5] or 0),q[0],q[1],q[2])
    return dict(n_panels=len(pool),panel_pairs=len(all_pairs)//2,oriented_comparisons=len(all_pairs),
        cross_paper_oriented_comparisons=len(between),cross_paper_max_inliers=max(v[4] for v in between),
        image_windows={k:x[1] for k,x in pool.items()},known_geometric_positives=positive,
        top_candidates=sorted(all_pairs,key=by)[:12],qualifying_cross_paper=[x for x in qualifying if x in between],
        qualifying_within_paper=[x for x in qualifying if x not in between])
def main(c,manifest):
    return dict(Yao=ccr6(c),Jiang=jiang(c),Cui=bch(c,manifest['publisher_transcription']),pathology_scan=microscopy(c))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True)
    ap.add_argument('--download',action='store_true')
    args=ap.parse_args();manifest=json.loads((HERE/'sources.json').read_text())
    args.cache.mkdir(exist_ok=True,parents=True)
    for f in manifest['inputs']:
        p=args.cache/f['file']
        if args.download and not p.exists():
            with urlopen(Request(f['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=40) as q:p.write_bytes(q.read())
        assert p.stat().st_size==f['bytes'] and sha256(p.read_bytes()).hexdigest()==f['sha256'],p
    args.output.write_text(json.dumps(main(args.cache,manifest),sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
