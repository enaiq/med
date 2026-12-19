#!/usr/bin/env python3
"""Independent audit of three public classic Hodgkin lymphoma papers."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from pathlib import Path
from urllib.request import Request,urlopen
import json,math,re,subprocess
import cv2 as cv
import fitz
from lxml import etree as E, html
import numpy as np
from PIL import Image
from scipy.stats import fisher_exact,chi2_contingency,binomtest
HERE=Path(__file__).resolve().parent
def pdf(c,n,page=None):
    p=['pdftotext','-layout']
    if page:p+=['-f',str(page),'-l',str(page)]
    return subprocess.check_output(p+[str(c/f'PMC{n}.1.pdf'),'-'],text=True,stderr=subprocess.DEVNULL)
def xml(c,n):return E.parse(str(c/f'PMC{n}.1.xml'))
def tx(x):return ' '.join(''.join(x.itertext()).split())
def tag(s,*pattern):
    for a in pattern:assert a in s,a
def rx(s,*pattern):
    for a in pattern:assert re.search(a,s,re.S),a
def table(d,i):return d.xpath('/article/body//table-wrap')[i-1]
def rows(d,i):
    return [[tx(t) for t in x.findall('./td')] for x in table(d,i).findall('.//tbody/tr')]
def N(s):return int(re.match(r'^\s*(\d+)',s).group(1))
def rnd(x):return float(f'{float(x):.12g}')
def fitzdoc(c,n):return fitz.open(str(c/f'PMC{n}.1.pdf'))
def img(doc,idx):return np.array(Image.open(BytesIO(doc.extract_image(idx)['image'])).convert('RGB'))
def peak_col(im,col,y0,y1):
    ar=im[y0:y1,col,:].astype(int)
    return int(y0+np.where(ar[:,1]-ar[:,0]>28)[0][0])
def survival(c,m):
    n='7342425';d=xml(c,n)
    ab=' '.join(tx(z) for z in d.xpath('/article/front/article-meta/abstract'))
    tag(ab,'25例（48.1%）','42例（80.8%）')
    rx(pdf(c,n,1),r'p16\s*INK4A\s*阳性者\s*25\s*例',r'p53\s*阳性者\s*42\s*例')
    p3=pdf(c,n,3)
    b=' '.join(tx(t) for t in d.xpath('/article/body//p'))
    tag(b,'p16INK4A阳性者24','p53阳性者41例','平均OS时间为32.9个月','中位OS时间为79.0',
       '5年预计OS率81%','平均EFS时间为28.7个月','中位EFS时间为55.4','5年预计EFS率45%',
       '尚无法准确统计5年EFS率差异','3、5年EFS率较阴性组患者低','差异均有统计学意义',
       'HR=0.091，95%CI 0.017~0.505，P=0.006')
    rx(p3,r'p53\s*阳\s*性\s*者\s*41\s*例')
    t2=rows(d,2);t3=rows(d,3)
    # The four-valued sex rows of Table 2 cross-check each marker column total.
    male=next(r for r in t2 if r[0]=='男');female=next(r for r in t2 if r[0]=='女')
    n2=[N(male[i])+N(female[i]) for i in (1,2,4,5,7,8)]
    assert n2==[28,24,24,28,41,11],(n2,male,female)
    sb=[[N(r[i]) for i in (7,8)] for r in t2 if r[0] in ('Ⅰ~Ⅱ期','Ⅲ~Ⅳ期')]
    assert sb==[[19,1],[15,7]],sb
    ru={r[0]:r for r in t3 if r[0] in ('阳性','阴性')}
    assert len(t3)>=6 and ru['阳性'][1]=='41' and ru['阴性'][1]=='11'
    pp=[[19,22],[5,6]];assert [[N(ru[k][j]) for j in (5,6)] for k in ('阳性','阴性')]==pp,ru
    ph=rnd(chi2_contingency(pp,correction=False).pvalue)
    assert round(ph,3)==.958 and '0.958' in ab and '0.985' in tx(table(d,3))
    pp_ctrl={}
    for name,k,cells,rep in [('COX2_by_p16','p16INK4A',[[15,9],[13,15]],.246),('COX2_by_p53','p53',[[26,15],[2,9]],.008)]:
        ix=next(i for i,r in enumerate(t3) if r[0].casefold()==k.casefold())
        assert [[N(r[j]) for j in (2,3)] for r in t3[ix+1:ix+3]]==cells,t3
        pp_ctrl[name]=rnd(chi2_contingency(cells,correction=False).pvalue)
        assert round(pp_ctrl[name],3)==rep

    w=fitzdoc(c,n);assert len(w[4].get_image_rects(12))==1
    im=img(w,12);assert im.shape[:2]==(637,827)
    g=m['Fig4_pixel_coordinates']
    assert tuple(g['width_height'])==(im.shape[1],im.shape[0])
    xa,xb=g['x_zero_80'];y0,y1=g['y_zero_100']
    months=lambda x:80*(x-xa)/(xb-xa)
    percent=lambda y:100*(y0-y)/(y0-y1)
    posx=g['COX2positive_terminal_vertical_x'];xgreen=g['slice_x_36m'];zg=peak_col(im,xgreen,275,299)
    # Isolate blue trace around its 36-mo plateau, avoiding the printed black text.
    raw=im[114:137,xgreen,:].astype(int);zb=int(114+np.argmax(raw[:,2]-raw[:,0]))
    color=im[287:506,posx,:].astype(int)
    cnt_green=int(np.sum((color[:,1]-color[:,0]>34)&(color[:,1]-color[:,2]>20)))
    assert cnt_green>180,(cnt_green,im[300,posx])
    assert .0<=abs(percent(zg)-48.3)<1.0 and abs(percent(zb)-82.9)<1,(zg,zb)
    # Survival monotonicity bounds if the means are restricted Kaplan–Meier integrals to at least the listed medians/5 y.
    boundos=60*.805+(79-.05-60)*.5
    boundefs=(55.4-.05)*.5+(60-(55.4-.05))*.445
    return dict(p16_p53_by_record={'Chinese_and_English_abstract':[25,42],'body_and_tables':[n2[2],n2[4]]},
        p16_vs_p53_pearson_P=ph,p16_vs_p53_reported_P=[.958,.985],p16_vs_p53_Table3=pp,other_Table3_pearson_controls=pp_ctrl,p53_stage_table=sb,p53_stage_pearson_P=rnd(chi2_contingency(sb,correction=False).pvalue),
        p53_stage_exact_Fisher_P=rnd(fisher_exact(sb).pvalue),
        figure4=dict(positive_group_n=28,negative_group_n=24,figure_logrank_P=.003,
          positive_terminal_zero_approx_months=rnd(months(posx)),colored_pixels_on_last_positive_drop=cnt_green,
          y_pixel_36mo=dict(positive=zg,negative=zb),
          graphical_36mo_EFS_percent=[rnd(percent(zg)),rnd(percent(zb))]),
        Results_written_5yr_comparison_cannot_be_accurately_estimated=True,
        Discussion_written_3_and_5yr_comparisons_both_significant=True,
        same_KM_definition_sensitivity=dict(published_means_months=[32.9,28.7],
          lower_bounds_KM_area_with_reporting_rounding_months=[rnd(boundos),rnd(boundefs)],
          printed_5yr_estimates_rounded_whole_percent=[81,45],printed_KM_medians_if_applicable=[79,55.4]))
def cd137_years(c,meta,cases,ctrl):
    d=fitzdoc(c,'7348333');assert len(d[4].get_image_rects(10))==1
    a=img(d,10).mean(axis=2);assert a.shape==(536,801)
    yd,yu=meta['y_zero_100']
    result={}
    for label,n,p in [('cHL',sum(cases),cases[0]),('reference',sum(ctrl),ctrl[0])]:
        y=[]
        for x,(a0,a1) in zip(meta[label+'_bar_x'],meta[label+'_search_y']):
            black=(a[a0:a1,x-5:x+6]<100).mean(axis=1)
            top=np.where(black>=.8)[0]
            assert top.size
            y.append(int(a0+top[0]))
        h=[100*(yd-yi)/(yd-yu) for yi in y]
        options=[]
        for n1 in range(1,n):
          for k1 in range(0,min(p,n1)+1):
            n2,k2=n-n1,p-k1
            if k2<=n2 and all(abs(100*k/n-h0)<=meta['tolerance_percentage_points'] for k,n,h0 in [(k1,n1,h[0]),(k2,n2,h[1])]):
               options.append([[k1,n1],[k2,n2]])
        assert options,(label,h)
        result[label]=dict(bar_y_pixels=y,plot_y_pct=list(map(rnd,h)),candidates_by_figure_and_recent_total=options)
    assert result['cHL']['candidates_by_figure_and_recent_total']==[[[8,11],[10,10]]]
    assert result['reference']['candidates_by_figure_and_recent_total']==[[[2,14],[3,17]],[[3,20],[2,11]]]

    return result
def cd137(c,s):
    n='7348333'; d=xml(c,n)
    p3=pdf(c,n,3);p4=pdf(c,n,4)
    rx(p3,r'9\.4%\s*（3/29）',r'0\.002')
    rx(p4,r'CD20\s+0\.600\s+0\.128',r'5（50\.0）\s+18\s+3（16\.7）',r'26（59\.1）\s+3\s+2（66\.7）')
    b=' '.join(tx(t) for t in d.xpath('/article/body//p'))
    tag(b,'NS) 32例','21例','55例非cHL患者','9.4%（3/29）','P=0.002','2013年为界')
    t1=rows(d,1);t2=rows(d,2)
    ih1=[i for i,r in enumerate(t1) if r[0].startswith('CD137')][0]
    ih2=next(i for i,r in enumerate(t2) if r[0].strip()=='CD20')
    def read(r):return [[N(r[0][i]),N(r[0][j])],[N(r[1][i]),N(r[1][j])]]
    cc=t2[ih2+1:ih2+3]
    allv=[[N(r[1]),N(r[2])] for r in cc];recent=[[N(r[4]),N(r[5])] for r in cc]
    assert allv==[[10,5],[44,26]] and recent==[[18,3],[3,2]],(allv,recent,cc)
    ta=t1[ih1+1:ih1+3]
    assert [N(r[4]) for r in ta]==[18,3] and [N(r[5]) for r in ta]==[5,26],ta
    w=[[p,n-p] for n,p in recent];pw=fisher_exact(w).pvalue
    assert round(pw,3)==float(t2[ih2][-1])==.128,(w,pw,t2[ih2])
    grand=[[p,n-p] for n,p in allv]; rt=[18,3]
    nvalid=[]
    for n in range(allv[0][0]+1):
      for a in range(n+1):
        cand=[[a,n-a],[rt[0]-a,rt[1]-n+a]]
        if any(not 0<=cand[i][j]<=grand[i][j] for i in (0,1) for j in (0,1)):continue
        p=fisher_exact(cand).pvalue
        if round(p,3)==.128:nvalid.append((cand,p))
    assert len(nvalid)==1 and nvalid[0][0]==[[3,2],[15,1]]
    assert [[sum(col) for col in zip(*nvalid[0][0])],nvalid[0][0][0]]==[[18,3],[3,2]]
    t=[[3,26],[11,10],[0,1]];u=[[3,29],[11,10],[0,1]]
    ep=[rnd(chi2_contingency(r,correction=False).pvalue) for r in (t,u)]
    assert round(ep[1],3)==.002 and round(ep[0],3)==.004
    old=[[13,20],[18,3]]
    main_pp=rnd(chi2_contingency([[31,23],[8,47]],correction=False).pvalue)
    ctr=[[3,21],[5,26]]
    out=dict(n_all=54,overall_CD137_cHL_vs_controls_pearson_P=main_pp,Fig2_2013_and_2014_bar_reconstruction=cd137_years(c,s['CD137_year_figure'],[N(r[4]) for r in ta],[N(r[5]) for r in ta]),recent_n=21,CD137_positive_recent_from_Table1=18,recent_Table2_CD20_labels_printed_n_cd137pos=recent,
      all_Table2_CD20_labels_n_cd137pos=allv,recent_unique_feasible_table_given_margins_and_rounded_Fisher=nvalid[0][0],
      exact_Fisher_reversed_condition_P=rnd(pw),n_feasible_tables_rounding_to_p_128=len(nvalid),
      correct_condition_rate_percent=[60,93.75],printed_condition_rate_percent=[16.666666667,66.666666667],
      EBV_NS_reported=[3,29],EBV_NS_full_subtype=[3,32],NS_percent_with_printed_denominator=rnd(100*3/29),
      NS_percent_with_full_subtype_denominator=rnd(100*3/32),EBV_subtype_Pearson_3x2_reported_and_full_denominator_P=ep,
      CD137_calendar_two_by_two_controls={'cHL': {'table':old,'pearson_P':rnd(chi2_contingency(old,correction=False).pvalue)},
          'comparison':{'table':ctr,'pearson_P':rnd(chi2_contingency(ctr,correction=False).pvalue),'two_sided_Fisher_P':rnd(fisher_exact(ctr).pvalue)}})
    return out
def fish_54(c):
    d=xml(c,'7348485');b=' '.join(tx(q) for q in d.xpath('/article/body//p'))
    tag(b,'2006年11月至2014年9月','男34例，女20例','45.5（22.0~68.0）','32例','21例','3/32','14例','76.5%（26/34）对70.0%（14/20）')
    d2=xml(c,'7348333');v=' '.join(tx(q) for q in d2.xpath('/article/body//p'))
    tag(v,'2008年12月至2014年12月','男34例，女20例','45.5（22.0~68.0）','32例','21例')
    z=pdf(c,'7348485',3);rx(z,r'9\.4%（3/32）',r'76\.5%（26/34）对\s*70\.0%（14/20）')
    r=rows(d,1)
    groups={q[0].rstrip('岁'):[N(q[1]),N(q[2])] for q in r if q[0] in ('男','女','<60岁','≥60岁','混合细胞型','结节硬化型','淋巴细胞丰富型')}
    assert groups['男']==[8,26] and groups['女']==[6,14] and groups['结节硬化型']==[3,29],groups
    sig=[[8,26],[6,14]];age=[[9,36],[5,4]]
    for key in ('男','女','结节硬化型','混合细胞型','淋巴细胞丰富型'):
       assert key in groups
    assert sum(map(sum,[groups['男'],groups['女']]))==54
    pos=[rnd(100*a/(a+b)) for a,b in sig]
    neg=[rnd(100*b/(a+b)) for a,b in sig]
    p0=rnd(chi2_contingency(sig,correction=False).pvalue);assert round(p0,3)==.600
    return dict(Table1_EBV_by_subtype={'NS':groups['结节硬化型'],'MC':groups['混合细胞型'],'LR':groups['淋巴细胞丰富型']},
        EBV_male_female_table_positive_negative=sig,Results_EBV_detection_rate_prints=neg,
        Table1_EBV_positive_rates=pos,sex_comparison_Pearson_P=p0,age_positive_control_Fisher_P=rnd(fisher_exact(age).pvalue),
        same_aggregate_as_CD137_n_sex_histology=dict(n=54,men=34,women=20,median_age=45.5,age_range=[22,68],subtype_NS_MC_LR=[32,21,1],EBV_positive=14),
        two_archive_date_windows={'FISH_54':'2006-11 to 2014-09','CD137_54':'2008-12 to 2014-12'})
def abstract235(c):
    v=cn_abstract((c/'shi235-cn-mirror.html').read_bytes()).decode()
    tag(v,'淋巴结内原发者217例,淋巴结外原发者8例','235例','21～35岁','总体符合率达85.2％')
    en=E.parse(str(c/'cma-pubmed.xml'))
    ar=en.xpath('//PubmedArticle[MedlineCitation/PMID="25916637"]')[0]
    s=' '.join(tx(t) for t in ar.xpath('.//AbstractText'))
    tag(s,'lymph nodes in 217 cases, and extranodal sites in 18 cases','25 and 35 years','85.2%')
    assert ar.xpath('string(.//MedlinePgn)')=='84-9' and ar.xpath('string(.//Volume)')=='44'
    bx=xml(c,'7348333').xpath('//ref[.//pub-id="10.3760/cma.j.issn.0529-5807.2015.02.002" and .//pub-id="25916637"]')
    assert len(bx)==1,bx

    tag(s,'101 cases','30 cases among those EBER-positive cases','5 cases of the EBER-negative cases')
    b=[[30,10],[5,56]]
    return dict(chinese_abstract_nodal_extranodal=[217,8],pubmed_english_abstract_nodal_extranodal=[217,18],
        n_total=235,concordance_from_101=86/101,paired_exact_McNemar_P=binomtest(5,15,.5).pvalue,paired_LMP1_EBER_table=b)
def citing_2024(c):
    d=xml(c,'11318683')
    r=d.xpath('//ref[.//pub-id="10.3760/cma.j.issn.0253-2727.2016.06.009"]')
    assert len(r)==1
    x=d.xpath('//xref[@rid=$id]',id=r[0].get('id'))[0]
    tag(tx(x.getparent().getparent()),'57% to 86% of cHL cases')
    return dict(doi='10.1080/2162402X.2024.2388304',original_2016_DOI='10.3760/cma.j.issn.0253-2727.2016.06.009',
                cited_prior_expression_range_percent=[57,86])
def local_56(c):
    n='7342110';d=xml(c,n)
    b=' '.join(tx(t) for t in d.xpath('/article/body//p'))
    tag(b,'CHL 56例','CD30','35/54','22/46','7/9','10/15','5/21')
    p=pdf(c,n)
    rx(p,r'35/54',r'22/46')
    return dict(n_cHL=56,n_HL=57,CD30=[56,56],CD15=[35,54],EBV_by_tested_subtypes=[(7,9),(10,15),(5,21),(0,1)],EBV_total=[22,46])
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
def images(c,source):
    cv.setNumThreads(1);cv.setRNGSeed(0)
    cal=[];m={}
    for pname,f,page,xref,wh,box in source['panel_crop_coordinates']:
        d=fitzdoc(c,f);assert len(d[page-1].get_image_rects(xref))==1
        k=img(d,xref);assert k.shape[:2]==tuple(reversed(wh)),(pname,k.shape)
        x0,y0,x1,y1=box;m[pname]=k[y0:y1,x0:x1]
    def prepare(a):
        z0=prep(a);z1=prep(a,True)
        return [(z,kp(z)) for z in (z0,z1)]
    def compare2(A,B):
        a,b=A[0],B[0];flip=A[1]
        outs=[]
        for lab,z in [('initial',a),('mirror',flip)]:
            n,i,r,f=compare(z[0],b[0],z[1],b[1])
            outs.append(dict(orientation=lab,rank_matches=n,inliers=i,residual_correlation=r,affine=f))
        return max(outs,key=lambda r:(r['inliers'],r['residual_correlation'] or 0))
    q={k:prepare(v) for k,v in m.items()}
    for a in ['Gu_Fig1B','Gu_Fig2A','Shi52_Fig3','Shi54_Fig1C']:
        z=m[a];h,w=z.shape[:2]
        v=cv.resize(z[h//10:h*9//10,w//10:w*9//10][:,::-1,:],None,fx=.81,fy=.81,interpolation=cv.INTER_AREA)
        _,b=cv.imencode('.jpg',v,[cv.IMWRITE_JPEG_QUALITY,73]);j=cv.imdecode(b,cv.IMREAD_COLOR)
        cal.append(dict(A=a,**compare2(q[a],prepare(j))))
    rows=[dict(A=A,B=B,**compare2(q[A],q[B])) for A,B in combinations(q,2)]
    rule=lambda r:r['inliers']>=14 and (r['residual_correlation'] or 0)>=.59
    assert all(map(rule,cal)),cal
    cross=[r for r in rows if r['A'].split('_')[0]!=r['B'].split('_')[0]]
    return dict(n_panels=len(q),n_pairs=len(rows),n_cross_article_pairs=len(cross),
       intrasite_52_to_54_pairs=sum(r['A'].startswith('Shi52') and r['B'].startswith('Shi54') for r in rows),
       candidates=[r for r in rows if rule(r)],positive_controls=cal,
       all_pair_diagnostics=rows)
def sha(data):return sha256(data).hexdigest()
def cn_abstract(raw):
    d=html.fromstring(raw)
    ns=d.xpath('//*[contains(text(),"淋巴结内原发者")]')
    assert len(ns)==1,len(ns)
    return ' '.join(ns[0].xpath('string(.)').split()).encode()
def canonical(r,data):
    return cn_abstract(data) if r.get('normalization')=='whitespace_normalized_chinese_abstract' else data

def main():
    a=ArgumentParser(description=__doc__);a.add_argument('--offline',action='store_true')
    a.add_argument('--cache',type=Path,default=HERE/'cache');a.add_argument('--output',type=Path);u=a.parse_args()
    s=json.loads((HERE/'sources.json').read_text())
    for r in s['native_files']:
        p=u.cache/r['name']
        if not p.exists() and not u.offline:
            req=Request(r['url'],headers={'User-Agent':'Mozilla/5.0'})
            data=urlopen(req,timeout=90).read()
            assert sha(canonical(r,data))==r['sha256'],r['name']
            u.cache.mkdir(parents=True,exist_ok=True);p.write_bytes(data)
        data=canonical(r,p.read_bytes())
        assert len(data)==r['bytes'] and sha(data)==r['sha256'],r['name']
    o=dict(CD137_54=cd137(u.cache,s),COX2_52=survival(u.cache,s),Gu_56_control=local_56(u.cache),TNFAIP3_54=fish_54(u.cache),upstream_235_abstracts=abstract235(u.cache),citing_2024_study=citing_2024(u.cache),pathology_screen=images(u.cache,s))
    j=json.dumps(o,ensure_ascii=False,sort_keys=True,indent=2)+'\n'
    if u.output:u.output.write_text(j)
    else:print(j,end='')
if __name__=='__main__':main()
