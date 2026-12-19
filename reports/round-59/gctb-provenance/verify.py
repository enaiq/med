#!/usr/bin/env python3
"""Audit aggregate results and public histology panels in GCTB publications."""
from argparse import ArgumentParser
from decimal import Decimal, ROUND_HALF_UP as HALF_UP
from hashlib import sha256
from itertools import product
import json
from math import comb, exp, prod, sqrt
from pathlib import Path
import re
import subprocess
from PIL import Image
import fitz
import numpy as np
from lxml import etree,html
from scipy.stats import chi2, chi2_contingency, t as tdist

ROOT=Path(__file__).resolve().parent
SOURCES=json.loads((ROOT/'sources.json').read_text())
def normalize(t):return ' '.join(t.replace('\xa0',' ').replace('−','-').split())
def text(el):return normalize(''.join(el.itertext()))
def normline(s):return normalize(s).replace(' ','')
def readpdf(p):return subprocess.check_output(['pdftotext','-layout',str(p),'-']).decode()
def pairs(t):
    a=re.match(r'(\d+)\s*\((\d+(?:\.\d+)?)\s*%?\)',t)
    assert a,t
    return int(a[1]),Decimal(a[2])
def tab(e,k):
    return [[text(v) for v in r] for r in e.xpath("//table-wrap[label=$k]//tbody/tr",k='Table '+str(k))]
def groups(e,k):
    out={}
    for r in tab(e,k):
        if len(r)>=5 and not r[1] and not r[2] and r[3] and r[4]:
            st=re.match(r'\d+(?:\.\d+)?',r[3])
            if st:
                name=r[0];out[name]={'print_chi2':float(st[0]),'print_p':r[4],'rows':[]}
        elif len(r)>2 and r[1] and r[2]:
            out[name]['rows'].append((r[0],pairs(r[1]),pairs(r[2])))
    return out
def pc(x,n):return Decimal(x*100).__truediv__(n).quantize(Decimal('.01'),rounding=HALF_UP)
def pear(t):
    v=chi2_contingency(t,correction=False)
    return [float(v.statistic),float(v.pvalue)]
def ff(ns,xs):
    k=sum(xs); bound=prod(comb(n,x) for n,x in zip(ns,xs))
    q=[]
    for cr in product(*(range(n+1) for n in ns[:-1])):
        r=k-sum(cr)
        if 0<=r<=ns[-1]:
            w=prod(comb(n,x) for n,x in zip(ns,(*cr,r)))
            if w<=bound:q.append(w)
    return sum(q)/comb(sum(ns),k)
def kappa(cm):
    cm=np.asarray(cm)
    n=cm.sum(); obs=np.trace(cm)/n; chance=np.dot(cm.sum(axis=0),cm.sum(axis=1))/(n*n)
    return float((obs-chance)/(1-chance))
def fetch(c,offline):
    c.mkdir(parents=True,exist_ok=True)
    for v in SOURCES['files']:
        p=c/v['name']
        if not p.exists():
            if offline:raise FileNotFoundError(p)
            pp=p.with_suffix(p.suffix+'.partial')
            subprocess.run(['curl','-fsSL','--retry','1','--max-time','45',v['url'],'-o',str(pp)],check=True);pp.replace(p)
        assert p.stat().st_size==v['bytes'] and sha256(p.read_bytes()).hexdigest()==v['sha256'],(p,'source bytes')
    return c
def du(c):
    e=etree.parse(c/'du.xml')
    main=readpdf(c/'du.pdf'); alt=readpdf(c/'du-pub.pdf')
    for p in ('4 (10.00)','2 (16.67)','0.049*','0.657','0.175','0.309'):
        assert p in main and p in alt
    fig= text(e.xpath("//fig[label='Figure 3']/caption")[0])
    assert re.search(r'\(A\).*?IHC-positive.*?\(C\).*?G34W negative.*?\(D\).*?IHC negative.*?\(F\).*?G34W positive',fig)
    g=groups(e,4)
    back={}
    for name,o in g.items():
        nn=[]; printed=[]; labels=[]; poss=[]
        for lab,(w,pw),(m,pm) in o['rows']:
            labels.append(lab)
            printed.append((w,m))
            pp=[n for n in range(max(w,1),97) if pc(w,n)==pw and pc(n-w,n)==pm]
            nn.append(pp)
            poss.append([int(w),int(m)])
        if not printed:
            continue
        o2={'labels':labels,'printed_counts':printed,'printed_n':sum(sum(r) for r in printed),'printed_percent_total_candidates_per_line':nn,
            'published_chi2':o['print_chi2'],'published_p':o['print_p'],'recompute_on_printed_counts':pear(printed)}
        if all(len(n)==1 for n in nn):
            tt=[(w,choices[0]-w) for (w,m),choices in zip(printed,nn)]
            o2.update({'percent_implied_counts':tt,'percent_implied_n':sum(sum(r) for r in tt),'recompute_on_percent_implied':pear(tt),
                       'change_in_mutation_rows':[(m-b) for (w,m),(a,b) in zip(printed,tt)]})
        back[name]=o2
    eight=[k for k,v in back.items() if v.get('percent_implied_n')==93 and round(v.get('recompute_on_percent_implied',[0])[0],3)==v['published_chi2']]
    assert len(eight)==8 and all(back[k]['printed_n']==96 for k in eight)
    m=back['Pathological nuclear mitotic']; n=[sum(r) for r in m['printed_counts']]
    wt=sum(r[0] for r in m['printed_counts'])
    comp=[]
    for j in range(min(n[-1],wt)+1):
        aa=[[wt-j,n[0]-(wt-j)],[j,n[1]-j]]
        if min(min(r) for r in aa)>=0 and round(pear(aa)[0],3)==m['published_chi2']:comp.append(aa)
    assert comp==[[[10,79],[1,6]]]
    g2=groups(e,2)['Campanacci grade']
    cc=[[a[0],b[0]] for _,a,b in g2['rows']]
    t3=[list(map(int,r[1:7])) for r in tab(e,3) if r[0] in ['Negative','Positive']]
    raw=[r[:-1] for r in t3]
    pub_g34w=76
    q=list(map(sum,raw))
    mut_any=[[r[0],sum(r[1:])] for r in raw]
    mut_g34w=[[sum(r)-r[1],r[1]] for r in raw]
    assert round(kappa(mut_any),3)==.657 and sum(r[1] for r in raw)==75
    g5=groups(e,5)
    keys=['Pathological nuclear mitotic','Soft tissues invasion','Intravascular tumor thrombus','P53','P63']
    pp={}
    for k in keys:
        tb=[[a[0],b[0]] for _,a,b in g5[k]['rows']]
        pp[k]={'n':tb,'pearson':pear(tb),'published_p':g5[k]['print_p'],'fisher_exact':ff([sum(r) for r in tb],[r[1] for r in tb])}
    pp['postoperative_recurrence_rows_present']='Recurrence' in g5 or 'Postoperative recurrence' in g5
    assert not pp['postoperative_recurrence_rows_present']
    possr=[{'rare_recurrences':r,'common_recurrences':13-r,'fisher_exact':ff([9,76],[r,13-r])} for r in range(3,10)]
    content=' '.join(text(x) for x in e.xpath('//body//p'))
    assert 'tumor size of 1 case was between 3 and 6 cm' in content and 'all 3 cases recurred' in content
    review=normalize(readpdf(c/'review.pdf')); share=normalize(readpdf(c/'datashare.pdf'))
    assert 'all three cases were recurred after surgery' in review and 'original information of the 96 GCTB cases' in share
    return {'denominator_localization':back,'eight_common_93_fields':eight,'mitosis_96_margin_table_matching_print_chi2':comp[0],
      'IHC_fig3_caption_labels':{'A':'case 1 positive','C':'case 1 negative','D':'case 2 negative','F':'case 2 positive'},
      'IHC_table3':{'columns':['Sanger-negative','G34W','G34V','G34L','Y41H'],'IHC_negative_positive_rows':raw,
                    'IHC_negative_positive_total':q,'sequenced_g34w_sum':sum(r[1] for r in raw),'body_g34w':pub_g34w,
                    'Sanger_any_mutation_total':sum(sum(r[1:]) for r in raw),'body_any_mutation_total':85,
                    'binary_any_variant_kappa':kappa(mut_any),'binary_g34w_kappa':kappa(mut_g34w),'published_kappa':.657,
                    'positive_IHC_PPV_g34w':raw[1][1]/q[1]},
      'table2_grade_pearson':pear(cc),'table2_grade_fisher_freeman_halton':ff([sum(r) for r in cc],[r[1] for r in cc]),
      'table2_grade_p_over_printed_chi2_rounding':[float(chi2.sf(g2['print_chi2']+t,2)) for t in (.0005,-.0005)],
      'table2_grade_original':{'table':cc,'chi2':g2['print_chi2'],'p':g2['print_p']},
      'rare_table5':pp,'rare_9_from_85_recurrence_completions':possr,
      'Y41H_body_diameter_class_n':[0,1,2], 'peer_review_quotes_submitted_three_case_recurrence':True, 'published_data_sharing_statement_cohort_n':96}

def bounded_agep(a,b,n1,n2):
    # Include rounding uncertainty. Bound the Welch t and its degrees of freedom
    # separately, using monotonicity of the two-sided t tail in both quantities.
    gap=abs(a[0]-b[0])
    delta0,delta1=max(0,gap-.01),gap+.01
    alo,ahi=a[1]-.005,a[1]+.005
    blo,bhi=b[1]-.005,b[1]+.005
    df=n1+n2-2
    s0=sqrt(((n1-1)*alo**2+(n2-1)*blo**2)/df)*sqrt(1/n1+1/n2)
    s1=sqrt(((n1-1)*ahi**2+(n2-1)*bhi**2)/df)*sqrt(1/n1+1/n2)
    x0,x1=alo**2/n1,ahi**2/n1
    y0,y1=blo**2/n2,bhi**2/n2
    df0=max(1,(x0+y0)**2/(x1*x1/(n1-1)+y1*y1/(n2-1)))
    df1=min(df,(x1+y1)**2/(x0*x0/(n1-1)+y0*y0/(n2-1)))
    return [float(tdist.sf(delta1/s0,df)*2),float(tdist.sf(delta0/s1,df)*2),
            float(tdist.sf(delta1/sqrt(x0+y0),df1)*2),float(tdist.sf(delta0/sqrt(x1+y1),df0)*2)]
def prop(t):return text(t)
def luo(c):
    e=etree.parse(c/'nonlong.xml'); p=readpdf(c/'nonlong.pdf')
    body=' '.join(text(x) for x in e.xpath('//body//p'))
    assert '31/150' in body and '11/43' in body and '45 cases had recurrence' in body
    assert 'two independent samples t-test' in body
    assert '0.681' in p and '0.991' in p and '0.062' in p
    t2=tab(e,2);t3=tab(e,3);t4=tab(e,4)
    i=next(i for i,r in enumerate(t3) if r[0]=='Recurrence')
    tab3=[[int(r[k]) for k in (1,2)] for r in t3[i+1:i+3]]
    assert tab3==[[117,31],[34,11]]
    i=next(i for i,r in enumerate(t4) if r[0]=='Recurrence')
    rare=[[int(r[k]) for k in (1,2)] for r in t4[i+1:i+4]]
    assert rare==[[123,15],[43,0],[34,2]]
    ns2=(217,13);ns3=(181,49);ns4=(200,17)
    items={}
    for label,rr,nn in [('T2',t2,ns2),('T3',t3,ns3),('T4',t4,ns4)]:
        for meas in ['Age','Size']:
            row=next(r for r in rr if r[0]==meas)
            nums=[tuple(float(i) for i in re.findall(r'\d+[.]\d+',x)) for x in row[1:3]]
            assert all(len(n)==2 for n in nums)
            n_total=sum(nn) if meas=='Age' else sum(nn)-(27 if label=='T4' else 29)
            a,b=nums
            vals=[]
            for n1 in range(2,nn[0]+1):
                n2=n_total-n1
                if 2<=n2<=nn[1]:
                    vals.extend(bounded_agep(a,b,n1,n2))
            items[label+'_'+meas]={'source_means_sd':nums,'table_p':float(row[-1]),'allowed_total':n_total,'source_group_n_caps':nn,
                                  'pooled_or_Welch_conservative_rounding_bounds':[min(vals),max(vals)]}
    assert all(not(v['pooled_or_Welch_conservative_rounding_bounds'][0]<=v['table_p']<=v['pooled_or_Welch_conservative_rounding_bounds'][1]) for v in items.values())
    return {'body_location_recurrences':[[31,150],[11,43]],'T3_location_recurrences':[[tab3[1][j],tab3[0][j]+tab3[1][j]] for j in range(2)],
            'T3_location_recurrence_fisher':ff([151,42],[34,11]),'T3_location_recurrence_pearson':pear(tab3),
            'T4_rare_followed_recurrence_yes':[43,0],'T4_rare_followed_n':[166,15],'T4_missing':[34,2],
            'T4_rare_fisher':ff([166,15],[43,0]),'time_comparisons':items}
def wu(c):
    d=html.parse(c/'fujian2019.html')
    lines=[normalize(x.text_content()) for x in d.xpath('//p')]
    methods=[t for t in lines if '均数±标准差' in t][0]
    row=[t for t in lines if '11±2.1' in t and '451' in t][0]
    m=re.search(r'(\d+)例复发.*?复发时间为(\d+)~(\d+)月，平均（(\d+)±(\d+\.\d+)）月',row)
    assert m and '标准差' in methods
    n,lo,hi,mean=map(int,m.groups()[:-1]);sd=float(m[5])
    def bound(a,b,x,divisor):
        return sqrt(((a-x)**2+(b-x)**2+(2*x-a-b)**2/(n-2))/divisor)
    return {'n':n,'range_months':[lo,hi],'mean_months':mean,'reported_pm':sd,
            'sample_SD_min_months':bound(lo,hi,mean,n-1),
            'sample_SD_min_conservative_rounding_months':bound(lo+.5,hi-.5,mean+.5,n-1),
            'population_SD_min_conservative_rounding_months':bound(lo+.5,hi-.5,mean+.5,n)}
def gong(c):
    e=etree.parse(c/'nlm.xml')
    a,b=(text(e.xpath("//PubmedArticle[MedlineCitation/PMID=$p]/MedlineCitation/Article/Abstract",p=p)[0]) for p in ['33677880','33021329'])
    assert '164 (90.61%) cases of GCTB' in a and '163/180' in b and '171/180' in b
    assert all(q in a and q in b for q in ['G34L','G34V','G34R'])
    return {'Gong_CN_total':181,'Gong_CN_IHC_positive':164,'Gong_CN_sequence_negative_arm_variants':[3,3,2,9],
            'Gong_EN_conventional_total':180,'Gong_EN_sequence_variants':[163,3,3,2,9],
            'Gong_EN_conventional_IHC_pos_Sanger_neg_explicit':1,'classification_distinct_methods': ['IHC+ among all; sequencing of IHC-','sequence and IHC of 180 conventional cases']}

def image_audit(c):
    import cv2 as cv
    from io import BytesIO
    cv.setNumThreads(1)
    # The jpg and PDF representations are cropped independently in their own coordinates.
    pics={}
    for k,ref in {'AME_1':11,'AME_3':29,'AME_4':38,'PMC_1':11,'PMC_3':29,'PMC_4':38}.items():
        j=int(k[-1])
        fname='du-pub.pdf' if k.startswith('AME') else 'du.pdf'
        with fitz.open(c/fname) as d:
            pics[k+'_pdf']=np.asarray(Image.open(BytesIO(d.extract_image(ref)['image'])).convert('RGB'))
        if k.startswith('AME'):
            pics[k+'_jpg']=np.asarray(Image.open(c/f'du{j}-pub.jpg').convert('RGB'))
        else:
            pics[k+'_jpg']=np.asarray(Image.open(c/f'du{j}.jpg').convert('RGB'))
    def box(image,fig,label):
        h,w=image.shape[:2]
        bounds={1:([0,231,461,708],[0,180,364,539,742,922],None),
                3:([0,235,466,709],[0,185,372],None),
                4:([0,245,711],[0,205,426,666,901],None)}
        xx,yy,_=bounds[fig]; j=ord(label)-ord('A'); row,col=divmod(j,len(xx)-1)
        x,y,X,Y=[round(q) for q in ((xx[col]+6)*w/xx[-1],(yy[row]+24)*h/yy[-1],(xx[col+1]-8)*w/xx[-1],(yy[row+1]-20)*h/yy[-1])]
        return x,y,X,Y
    def crops(kind,fig,panel):
        p=pics[f'{kind[0]}_{fig}_{kind[1]}']
        x,y,X,Y=box(p,fig,panel)
        sub=p[y:Y,x:X]
        return [x,y,X,Y],sub
    def measure(rgb):
        h=cv.cvtColor(rgb,cv.COLOR_RGB2HSV)
        s=(h[:,:,0]>=3)&(h[:,:,0]<=35)&(h[:,:,2]<220)
        return {'analysis_pixels':int(len(s.ravel())),
                'brown_like_fraction':{str(t):round(float(np.mean(s&(h[:,:,1]>=t))),8) for t in [30,45,60]}}
    obs={}
    for k in [('AME','jpg'),('AME','pdf'),('PMC','pdf'),('PMC','jpg')]:
        obs['_'.join(k)]={}
        for r in ('C','F'):
            b,q=crops(k,3,r)
            obs['_'.join(k)][r]={'box_half_open':b,'image_dims_xy':list(pics[f'{k[0]}_3_{k[1]}'].shape[:2][::-1]),**measure(q)}
    assert all(v['C']['brown_like_fraction']['45']<v['F']['brown_like_fraction']['45']/10 for v in obs.values())
    sift=cv.SIFT_create(2300,contrastThreshold=.012)
    def reg(q,r):
        a=cv.cvtColor(q,cv.COLOR_RGB2GRAY); b=cv.cvtColor(r,cv.COLOR_RGB2GRAY)
        kg,dd=sift.detectAndCompute(a,None); jg,ee=sift.detectAndCompute(b,None)
        rr=[m for m,n in cv.BFMatcher().knnMatch(dd,ee,k=2) if m.distance<.74*n.distance]
        if len(rr)<4:return {'pre_match':len(rr)}
        X=np.float32([kg[m.queryIdx].pt for m in rr]); Y=np.float32([jg[m.trainIdx].pt for m in rr])
        cv.setRNGSeed(2026)
        M,z=cv.estimateAffinePartial2D(X,Y,ransacReprojThreshold=3.5,maxIters=2300,refineIters=15)
        if M is None:return {'pre_match':len(rr)}
        zz=z.ravel()>0; area=cv.contourArea(cv.convexHull(Y[zz])) if zz.sum()>=3 else 0
        o={'pre_match':len(rr),'inliers':int(zz.sum()),'target_hull_area_px2':round(area,2),'scale':round(float(np.linalg.norm(M[:,0])),6)}
        if zz.sum()<10 or area<450:return o
        dstsize=tuple(b.shape[::-1])
        # Fit full affine within consensus to account for minor layout non-isotropy.
        inv=np.column_stack([X[zz],np.ones(zz.sum())]); A=np.linalg.lstsq(inv,Y[zz],rcond=None)[0].T
        war=cv.warpAffine(a,A,dstsize,flags=cv.INTER_LINEAR)
        v=cv.warpAffine(np.ones(a.shape,np.uint8),A,dstsize,flags=cv.INTER_NEAREST)
        mask=cv.erode(v,np.ones((11,11),np.uint8)).astype(bool)
        if mask.sum()<300:return o
        band=lambda a:a.astype('float32')-cv.GaussianBlur(a.astype('float32'),(0,0),2)
        o.update({'affine_crop_to_crop':A.round(6).tolist(),'overlap_px':int(mask.sum()),
                  'gray_pearson':round(float(np.corrcoef(war[mask],b[mask])[0,1]),6),
                  'highpass_pearson':round(float(np.corrcoef(band(war)[mask],band(b)[mask])[0,1]),6)})
        return o
    rr={}
    todo=[(3,'A',3,'B'),(3,'D',3,'E'),(1,'B',4,'A'),(3,'A',3,'D'),(3,'B',3,'E')]
    for k in [('AME','jpg'),('AME','pdf')]:
        for f,x,g,y in todo:
            u,q=crops(k,f,x);v,r=crops(k,g,y)
            rr['_'.join(k)+f'_Fig{f}{x}_to_Fig{g}{y}']={'source_crop':u,'target_crop':v,**reg(q,r)}
    return {'IHC_same_caption_target_C_F':obs,'aligned_HE_controls':rr}
def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('--cache-dir',type=Path,default=Path('cache'))
    p.add_argument('--offline',action='store_true')
    p.add_argument('--out',type=Path,default=Path('results.json'))
    a=p.parse_args(); c=fetch(a.cache_dir,a.offline)
    d={'du':du(c),'luo':luo(c),'wu':wu(c),'gong_context':gong(c),'images':image_audit(c)}
    a.out.write_text(json.dumps(d,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':main()
