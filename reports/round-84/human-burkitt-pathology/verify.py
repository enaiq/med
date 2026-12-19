#!/usr/bin/env python3
"""Verify published aggregate denominators and preselected original-PDF pathology fields."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from pathlib import Path
from subprocess import run, PIPE
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import json
import re
import shutil

import fitz
import numpy as np
import cv2 as cv
from PIL import Image

def text(e):
    return ' '.join(''.join(e.itertext()).split())

def xml(p):
    return ET.parse(p).getroot()

def table(r, ident):
    return [[text(c) for c in tr] for tr in r.find(f".//table-wrap[@id='{ident}']").findall(".//tr")]

def wtable(path):
    ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    with ZipFile(path) as z: d=ET.fromstring(z.read('word/document.xml'))
    return [[' '.join(''.join(i.text or '' for i in c.findall('.//w:t',ns)).split())
             for c in r.findall('./w:tc',ns)] for r in d.findall('.//w:tr',ns)]

def word2003(path, cache, provided):
    if provided:
        return wtable(provided)
    with TemporaryDirectory(dir=cache,prefix='libreoffice-') as root:
        root=Path(root).resolve()
        run(['soffice',f'-env:UserInstallation={(root/"user").as_uri()}', '--headless',
             '--convert-to','docx','--outdir',str(root),str(path.resolve())],check=True,stdout=PIPE,stderr=PIPE)
        return wtable(root/(path.stem+'.docx'))

def native(path,page,xref):
    with fitz.open(path) as d:
        assert xref in {x[0] for x in d[page-1].get_images()}, (path,page,xref)
        b=d.extract_image(xref)['image']
    return np.asarray(Image.open(BytesIO(b)).convert('RGB'))

def match_pdf(pdf,page,*words):
    with fitz.open(pdf) as d:
        t=' '.join(d[page-1].get_text().split())
    assert all(w in t for w in words), (pdf,page,[w for w in words if w not in t])

def result(s,p):
    return dict(positive=s,total=p,percentage=round(s/p*100,7))

def bi(cache, converted):
    o=xml(cache/'bi12.xml'); b=text(o.find('body')); t=table(o,'T1')
    agg=word2003(cache/'bi12-s1.doc',cache,converted)
    assert 'Lymphoma-specific survival time was calculated' in b
    assert 'date of diagnosis to the date of death or last follow-up' in b
    assert 'The mean follow-up time was 86.5 months, ranging from 1 to 172 months' in b
    m=re.search(r'(\w+)-seven of them \(62\.8 %\) died of the tumor with average survival of (\d+\.\d+) months.*? (\d+) patients were alive with average survival of (\d+\.\d+) months', b)
    assert m and m[1]=='Twenty' and m[3]=='16'
    def outcomes(src):
        return [(int(r[1]),float(re.search(r'average (\d+\.\d+)',r[2])[1]))
                for r in src if r and r[0] in ('Dead','Alive')]
    out=outcomes(t)
    assert out==outcomes(agg)==[(27,float(m[2])),(16,float(m[4]))]
    total=sum(n for n,_ in out)
    w=sum(n*mu for n,mu in out)/total
    assert total==43
    assert '28 patients (66.7 %) were in stage I and II; nine (21.4 %) were in stage III' in b
    assert 'remaining five (11.9 %) were in stage IV' in b and 'One patient suffered from Burkitt leukemia' in b
    code=['Ⅰ','Ⅱ','Ⅲ','Ⅳ']
    aggnorm=lambda s: ''.join(dict(zip(code,('I','II','III','IV'))).get(ch,ch) for ch in s).replace(' ','')
    def stage(src):
        return [[r[1],r[2]] for r in src if r and aggnorm(r[0]) in ('I/II','III/IV')]
    stages=stage(t)
    assert stages==stage(agg)==[['8/20','19.1/47.6'],['9/6','21.4/11.9']]
    sw=[int(a) for v,_ in stages for a in v.split('/')]
    assert sum(sw)==43 and 'Nineteen patients (23.3 %)' in b
    treat=('Surgery alone','Chemotherapy alone','Surgery and chemotherapy')
    a=lambda src: [int(next(r[1] for r in src if r and r[0]==ky)) for ky in treat]
    tcounts=a(t)
    assert tcounts==a(agg)==[10,11,9]
    f=text(o.find(".//fig[@id='F6']/caption"))
    num=[int(x) for x in re.findall(r'n\s*=\s*(\d+)',f)]
    assert f.startswith('Survival curves of 30 treated patients') and num==[11,23,20,10,20,10,5,25]
    tests=next(r for r in t if r[0]=='Lab findings (n = 34)')
    ld=next(r for r in t if r[0]=='Increased serum level of LDH')
    assert tests and ld[1]=='23' and ld[2]=='67.6'
    source=cache/'bi12.pdf'
    match_pdf(source,2,'date of death or last follow-up')
    match_pdf(source,3,'19.1/47.6','21.4/11.9')
    match_pdf(source,6,'The mean follow-up time was 86.5 months','48.7 months')
    match_pdf(source,8,'Survival curves of 30 treated patients','normal level of LDH')
    return dict(
        follow_up_n=total,partitions=[dict(count=n,mean_months=q) for n,q in out],
        printed_all_mean_months=86.5,printed_observed_month_range=[1,172],
        midrange_months=(1+172)/2,common_clock_grand_mean_months=round(w,9),
        nearest_tenth_rounding_grand_mean_bound_months=[round(w-.05,9),round(w+.05,9)],
        printed_total_mean_nearest_tenth_low_months=86.45,
        staging=dict(prose_I_II_III_IV=[28,9,5],prose_total=42,table_I_II_III_IV=sw,
                     table_total=43,stage_IV_printed_pct=11.9,
                     stage_IV_if_6_over_table_n=result(6,43),
                     stage_IV_if_6_over_text_n=result(6,42),
                     stage_IV_if_5_over_text_n=result(5,42)),
        surgery=dict(printed_n_with_pct=19,printed_pct=23.3,list_n=tcounts,
                     surgery_all=result(tcounts[0]+tcounts[2],43),
                     surgery_only=result(tcounts[0],43),positive_control_any_treatment=sum(tcounts)),
        fig6=dict(caption_treated_N=30,LDH_groups=num[:2],LDH_sum=sum(num[:2]),
                  table1_entire_measured_ldh=34, table1_high_ldh=result(23,34),
                  figure6_other_three_panel_group_sums=[sum(num[k:k+2]) for k in (2,4,6)]),
        tissue_positive_control=result(5,43))

def ocr(arr, boxes=()):
    if boxes:
        arr=np.concatenate([arr[a:b] for a,b in boxes],axis=0)
    pp=BytesIO(); Image.fromarray(arr).save(pp,format='PPM')
    return run(['tesseract','stdin','stdout','--psm','6'],input=pp.getvalue(),
               stdout=PIPE,stderr=PIPE,check=True).stdout.decode()

def forest(cache, pdf):
    arr=native(pdf,18,172)
    assert arr.shape[:2]==(5038,1561)
    # Re-read the eligible named rows and overall line of the exact publisher forest image; OCR outputs stay local.
    txt=ocr(arr,((879,1182),(4950,5000)))
    def lookup(rx): return next(line for line in txt.splitlines() if re.search(rx,line,re.I))
    q=lookup(r'Qin\s+2018\s+18\s+59')
    h=lookup(r'Huang\s+2009\s+6\s+21')
    alln=lookup(r'Random effects model\s+4837')
    assert all(s in q for s in ('30.5','19.3','42.9')) and '28.6' in h
    assert all(s in alln for s in ('59.4','54.1','64.6'))
    return dict(pdf_page=18,embedded_xref=172,raster_width=1561,raster_height=5038,
                qin=dict(events=18,tested=59,rate_pct=30.5,ci_pct=[19.3,42.9]),
                huang2009=dict(events=6,tested=21,rate_pct=28.6),
                random_effects=dict(n=4837,pct=59.4,ci_pct=[54.1,64.6]))

def supplement(cache):
    z=cache/'met23-s1.zip'
    with ZipFile(z) as f:
        mem=f.read('diagnostics-2281093-supplementary.pdf')
    with fitz.open(stream=mem,filetype='pdf') as d:
        assert len(d)==23
        cap=' '.join(d[16].get_text().split())
        assert '(A) excluding small studies' in cap
        assert '(F) considering only studies where the age was less than 18 years old' in cap
        imgs=[]
        for page,xref in [(11,57),(15,70)]:
            assert xref in {g[0] for g in d[page-1].get_images()}
            imgs.append(np.asarray(Image.open(BytesIO(d.extract_image(xref)['image'])).convert('RGB')))
    a,f=imgs
    assert a.shape[:2]==(1638,1270) and f.shape[:2]==(504,1269)
    at=ocr(a)
    ft=ocr(f)
    assert re.search(r'where age [>≥].?18',at)
    # English OCR loses the equals stroke. Pin and verify the isolated stroke below the chevron.
    sign=np.asarray(Image.fromarray(a[108:128,1108:1128]).convert('L'))<130
    assert int(sign[18,2:18].sum())>=15 and not sign[16].any() and sign[2].sum() < 10
    assert re.search(r'Qin 2018\s+18\s+59',at)
    def total(t,keys): return next(l for l in t.splitlines() if re.search('Random effects model',l)
                                   and all(x in l for x in keys))
    total(at,['2187','64.9','55.4','74.0'])
    assert re.search(r'Excluding small studies, <\s*100',ft)
    total(ft,['1613','64.0','40.3','84.9'])
    return dict(legend_pdf_page=17, figS2A=dict(pdf_page=11,xref=57,n=2187,pct=64.9,
                      ci_pct=[55.4,74.0],raster_title_age='≥18',
                      legend_group='excluding small studies',printed_qin=[18,59]),
                figS2F=dict(pdf_page=15,xref=70,n=1613,pct=64.0,ci_pct=[40.3,84.9],
                      raster_title='Excluding small studies, < 100',legend_age='<18'))

def meta(cache):
    b=xml(cache/'met23.xml')
    ab=' '.join(text(h) for h in b.findall('.//abstract'))
    bt=text(b.find('body'))
    assert '57.5% (95% CI: 51.5 to 63.4, n = 4837)' in ab
    assert '59.4% (95% CI, 54.1–64.6%, n = 4837)' in bt
    assert 'incidence of BL was higher in children (≤18) at 64.9%' in bt
    t=table(b,'diagnostics-13-02068-t002')
    rows=[r for r in t if r[0].isdigit()]
    assert len(rows)==135
    q=next(r for r in rows if r[0]=='109')
    h=next(r for r in rows if r[0]=='57')
    assert q[1]=='Qin, 2018 [169]' and q[5:9]==['≤18','105 (100)','105 (15.2)','18/59 (30.5)']
    assert h[1]=='Huang, 2009 [162]' and h[7:9]==['21 (19.0)','6 (28.6)']
    t4=table(b,'diagnostics-13-02068-t004')
    child=next(a for a in t4 if 'less than 18 years old' in a[0])
    childrefs=re.search(r'less than 18 years old \(64\.9%; 95% CI: 55\.4 to 74\.0\) \[([^\]]+)\]',bt)
    assert childrefs is not None
    refs=[int(x) for x in childrefs[1].split(',')]
    assert len(refs)==44 and 169 in refs
    assert child[1:5]==['64.9 [55.4–74.0]','5.5% higher','44','2187']
    archive=xml(cache/'qin18.xml'); a=text(archive.find('body'))
    assert '662 cases of lymphoma in children and adolescents (≦20 years old)' in a
    assert 'January 2010 to January 2014' in a
    assert 'Sun Yat-sen University Cancer Center' in a
    st=next(r for r in wtable(cache/'qin18-s1.docx') if r[0]=='BL')
    assert st==['BL','105','21.0','5.6','70.5','30.5 (18/59)']
    original09=' '.join(text(e) for e in xml(cache/'cjc09.xml').findall('.//AbstractText'))
    for s in ('21 cases','Six cases (28.57%)','2000','2007'): assert s in original09,(s,original09)
    h15=xml(cache/'huang15.xml')
    assert '41.3% (38 cases)' in text(h15.find('body'))
    assert '92 children' in text(h15.find('body'))
    for ref, doi in [('194','10.1186/1746-1596-7-72'),('195','10.4103/0366-6999.151106')]:
        assert not any(f'[{ref}]' in r[1] for r in rows)
        assert doi in text(b.find(f".//ref[@id='B{ref}-diagnostics-13-02068']"))
    official=cache/'met23.pdf'
    match_pdf(official,1,'57.5%','4837')
    match_pdf(official,18,'59.4%','4837')
    match_pdf(cache/'qin18.pdf',2,'20 years old','January 2010 to January 2014')
    fp=forest(cache,official)
    return dict(forest=fp,supplement=supplement(cache),abstract=dict(n=4837,pct=57.5,ci_pct=[51.5,63.4]),
                article_and_figure_minus_abstract_percentage_points=1.9,
                china2018=dict(enrolment_upper_age_years=20,other_report_upper_age_years=18,
                   enrolled_Burkitt=105,tested=59,unknown_outcome=46,enrolled_all_NHL=501,
                   testing_fraction=result(59,105),where_positive_known=result(18,59),
                   all_enrolled_extremes_percentages=[result(18,105)['percentage'],result(18+46,105)['percentage']]),
                subanalysis=dict(printed_pooled_marker_frequency_pct=64.9,ci_pct=[55.4,74.0],
                                 studies=44,enrolled=2187,includes_qin_ref169=True,discussion_variable='BL incidence'),
                reference_controls=dict(table2_studies=len(rows),by_country_table2=Counter(r[3] for r in rows)['China'],
                    discussion_references_not_in_table2=[194,195],
                    huaxi2012_tested=result(5,43),jiangxi2015_tested=result(38,92),
                    guangzhou2009=result(6,21)),
                cohort_control=dict(huang2009_sampling_year_month=['2000-01','2007-10'],
                                    qin2018_sampling_year_month=['2010-01','2014-01']))

# Native PDF RGB boxes (x0,y0,x1,y1), preselected H&E panels, excluding dividers and lettering.
BOX={
 'Huang 2009 Fig 1 A':('huang09alt.pdf',4,54,(22,26,347,240)),
 'Huang 2009 Fig 1 B':('huang09alt.pdf',4,54,(397,26,717,240)),
 'Huang 2009 Fig 1 C':('huang09alt.pdf',4,54,(770,26,1080,240)),
 'Bi 2012 Fig 2 a':('bi12.pdf',5,36,(58,47,675,511)),
 'Bi 2012 Fig 2 b':('bi12.pdf',5,36,(756,47,1364,511)),
 'Bi 2012 Fig 2 c':('bi12.pdf',5,36,(58,570,675,1025)),
 'Bi 2012 Fig 2 d':('bi12.pdf',5,36,(756,570,1364,1025)),
 'Huang 2015 Fig 2':('huang15.pdf',3,66,(45,48,930,681)),
 'Qin 2018 Fig 3 a':('qin18.pdf',5,137,(45,42,655,528)),
}

def reg(cache):
    cv.setNumThreads(1)
    cv.setRNGSeed(27419)
    imgs={}
    for lab,(path,page,ref,(a,b,c,d)) in BOX.items():
        v=native(cache/path,page,ref)
        imgs[lab]=cv.cvtColor(v[b:d,a:c],cv.COLOR_RGB2GRAY)
    def feats(im):
        k,d=cv.SIFT_create(nfeatures=850).detectAndCompute(im,None)
        return np.array([p.pt for p in k],dtype=np.float32),d
    bank={k:tuple(feats(q) for q in (im,np.fliplr(im).copy())) for k,im in imgs.items()}
    bf=cv.BFMatcher(cv.NORM_L2)
    def pairs(a,b):
        pa,da=a; pb,db=b
        if da is None or db is None or min(len(da),len(db))<2:return 0
        def ids(x,y):
            return {(m.queryIdx,m.trainIdx) for candidates in bf.knnMatch(x,y,k=2)
                    if len(candidates)==2 for m,n in [candidates] if m.distance < .72*n.distance}
        ok=sorted(ids(da,db)&{(j,i) for i,j in ids(db,da)})
        if len(ok)<4:return 0
        i,j=np.asarray(ok).T
        mat, vote=cv.estimateAffinePartial2D(pa[i],pb[j],method=cv.RANSAC,
                            ransacReprojThreshold=3,maxIters=2000,confidence=.99)
        return int(vote.sum()) if mat is not None else 0
    out={(a,b):max(pairs(bank[a][0],x) for x in bank[b]) for a,b in combinations(imgs,2)}
    original=imgs['Qin 2018 Fig 3 a']
    center=(original.shape[1]/2,original.shape[0]/2)
    moved=cv.warpAffine(original,cv.getRotationMatrix2D(center,11,.89),(original.shape[1],original.shape[0]))
    moved=cv.convertScaleAbs(moved[24:-27,32:-30],alpha=.92,beta=12)
    positive=pairs(bank['Qin 2018 Fig 3 a'][0],feats(moved))
    hi=max(out.values())
    assert positive>=12
    return dict(fields=len(imgs),pairs=len(out),threshold=12,
                maximum_between_selected_distinct_panels_inliers=hi,
                pairs_reaching_threshold=sum(v>=12 for v in out.values()),
                inset_same_field_control_inliers=positive)

def main():
    p=ArgumentParser()
    p.add_argument('--cache',type=Path,default=Path('cache'))
    p.add_argument('--out',type=Path,default=Path('results.json'))
    p.add_argument('--offline',action='store_true')
    p.add_argument('--converted',type=Path,help='optional locally generated Bi Word conversion')
    a=p.parse_args()
    a.cache.mkdir(parents=True,exist_ok=True)
    ss=json.loads(Path(__file__).with_name('sources.json').read_text())
    for s in ss['files']:
        f=a.cache/s['file']
        if not f.exists():
            if a.offline: raise FileNotFoundError(f)
            req=Request(s['url'],headers={'User-Agent':'Mozilla/5.0','Accept':'*/*'})
            with urlopen(req,timeout=60) as source, f.open('wb') as d: shutil.copyfileobj(source,d)
        assert f.stat().st_size==s['bytes'] and sha256(f.read_bytes()).hexdigest()==s['sha256'], f
    out=dict(bi2012=bi(a.cache,a.converted),qin2018_and_2023_review=meta(a.cache),
             image_screen=reg(a.cache))
    a.out.write_text(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2)+'\n',encoding='utf8')

if __name__=='__main__': main()
