#!/usr/bin/env python3
"""Recalculate published aggregate tables and figure geometry; never read individual-level supplements."""
from argparse import ArgumentParser
from fractions import Fraction
from math import comb
from subprocess import run, PIPE
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from pathlib import Path
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET
import json,re,shutil
import fitz
from lxml import html
import numpy as np
import cv2 as cv
from PIL import Image

def tx(e):
    return ' '.join(''.join(e.itertext()).split())

def body(root):
    return tx(root.find('body'))

def table(root,id):
    return [[tx(c) for c in r] for r in root.find(f".//table-wrap[@id='{id}']/table").findall('.//tr')]

def pdftext(path,page):
    with fitz.open(path) as d:
        return ' '.join(d[page-1].get_text().split())

def native(path,page,x):
    with fitz.open(path) as d:
        assert x in {i[0] for i in d[page-1].get_images()},(path,page,x)
        return np.asarray(Image.open(BytesIO(d.extract_image(x)['image'])).convert('RGB'))

def xml(p):
    return ET.parse(p).getroot()

def n(s):
    return int(re.match(r'\s*(\d+)',s)[1])

def fraction(s):
    m=re.match(r'(\d+)/(\d+)',s)
    return [int(m[1]),int(m[2])]

def find(xs,q):
    return next(r for r in xs if r[0].startswith(q))

def ftest(c,g,d,n):
    K=c+d; N=g+n
    mass={j:comb(K,j)*comb(N-K,g-j) for j in range(max(0,g+K-N),min(g,K)+1)}
    total=comb(N,g)
    direction=(lambda j:j<=c) if c*N<=K*g else (lambda j:j>=c)
    tail=Fraction(sum(v for j,v in mass.items() if direction(j)),total)
    two=Fraction(sum(v for v in mass.values() if v<=mass[c]),total)
    return float(tail),float(two)

def printed_fisher(root, id, sizes):
    out=[]
    for row in table(root,id):
        if len(row)!=4 or not re.fullmatch(r'(?:0|1)\.\d+',row[-1]):continue
        A=[]
        for v,n0 in zip(row[1:3],sizes):
            q=re.match(r'^(\d+)\s*/\s*(\d+)',v)
            if q:A.append((int(q[1]),int(q[2])))
            else:
                q=re.match(r'^(\d+) \((?:[0-9.]+)\)$',v)
                if q:A.append((int(q[1]),n0))
        if len(A)!=2:continue
        (d,n0),(c,g)=A
        if min(n0-d,g-c)<0:continue
        one,two=ftest(c,g,d,n0); pp=float(row[-1])
        out.append((pp,one,two))
    return dict(rows=len(out),matching_observed_direction_exact_fisher=sum(round(a,3)==q for q,a,b in out),
                matching_probability_ordered_two_sided_fisher=sum(round(b,3)==q for q,a,b in out),
                nominal_point05_crossings_vs_two_sided=sum((q<.05)!=(b<.05) for q,a,b in out))

def flow(cache,r,tab):
    src=cache/'dai24.pdf'
    tile=Image.fromarray(native(src,2,9))
    assert tile.size==(1709,936)
    def read(box):
        fp=BytesIO();tile.crop(box).save(fp,format='PPM')
        return run(['tesseract','stdin','stdout','--psm','6'],input=fp.getvalue(),
                   stdout=PIPE,stderr=PIPE,check=True).stdout.decode()
    top=read((480,28,1190,103))
    assert re.search(r'n[=—-]176',top)
    ext=read((881,726,1282,926)); ut=read((1302,726,1705,926))
    def nums(p):
        pat=r'(?:[Rr]ecurrence|follow.up|Death)\s*\(n\s*[=—-]\s*(\d+)\)'
        return list(map(int,re.findall(pat,p)))
    ext_g=nums(ext);ut_g=nums(ut)
    assert ext_g==[5,3,4] and ut_g==[25,10,8],(ext,ut)
    rec=find(tab,'Repeated recurrence')
    utr,etr=(fraction(row) for row in rec[1:3])
    assert etr==[6,7] and utr==[24,36] and ext_g[0]+ut_g[0]==etr[0]+utr[0]==30
    one,two=ftest(*etr,*utr)
    one_f,two_f=ftest(ext_g[0],etr[1],ut_g[0],utr[1])
    return dict(recurrent_extrauterine_n=10,recurrent_uterine_n=46,
       group_order=['extrauterine','uterine'],figure_recurrences=[ext_g[0],ut_g[0]],
       table_recurrences=[etr[0],utr[0]],same_aggregate_recurrences=30,
       figure_and_table_lost=[ext_g[1],ut_g[1]],figure_and_table_deaths=[ext_g[2],ut_g[2]],
       table_denoms=[etr[1],utr[1]],figure_unique_head_n=176,primary_n=143,recurrent_n=56,
       shared_people_if_two_sets_exhaust_figure_head=143+56-176,
       original_table_printed_p=float(rec[-1]),table_counts_fisher=[round(one,9),round(two,9)],
       figure_counts_fisher=[round(one_f,9),round(two_f,9)])

def recurrence(cache):
    old=xml(cache/'pumch21.xml')
    new=xml(cache/'dai24.xml')
    a,b=body(old),body(new)
    assert 'from February 2012 to June 2019' in a and 'from February 2012 to June 2019' in b
    assert 'until June 1, 2020' in a and 'up to 1 June 2020' in b
    assert '56 patients with repeated LGESS were included' in a and '56 patients with recurrent disease' in b
    assert 'two-sided significance level (P values) of 0.05' in b
    assert '143 patients with primary disease' in b and 'three patients with primary diseases experienced recurrences' in b
    ppublication='the results presented in this work have not been previously presented or published'
    assert ppublication in tx(new)
    assert 'have not been previously presented or published' in pdftext(cache/'dai24.pdf',9)
    assert 'Fertility sparing after first treatment' in pdftext(cache/'pumch21.pdf',3)
    assert 'Figure 3.' in pdftext(cache/'dai24.pdf',7) and 'Fig. 2' in pdftext(cache/'pumch21.pdf',4)
    assert '10.1186/s13023-021-01802-8' not in ' '.join(tx(x) for x in new.findall('.//ref'))
    def authors(r):
        return {tx(x.find('name')) for x in r.findall('.//contrib[@contrib-type="author"]') if x.find('name') is not None}
    assert len(authors(new)&authors(old))==5
    oldt,newt=table(old,'Tab1'),table(new,'T2')
    cols=[
        ('estrogen_receptor','Positive estrogen receptor',True),
        ('progesterone_receptor','Positive proge',True),
        ('extrapelvic_first_recurrence','Extrapelvic recurrence',False),
        ('symptomatic_first_recurrence','Symptomatic recurrence',False),
        ('repeat_surgery','Repeated surgeries for first recurrence',False),
        ('residual_after_repeat_surgery','With residual lesions',True),
        ('chemotherapy_for_recurrence','Chemotherapy for recurrence',False),
        ('radiotherapy_for_recurrence','Radiotherapy for recurrence',False),
        ('hormone_treatment_for_recurrence','Hormone treatment for recurrence',False),
        ('ovary_preservation_initial','Ovarian preservation after first treatment',False),
        ('loss_to_followup','Loss to follow-up',False),
        ('repeat_recurrence','Repeated recurrence',True),
        ('death','Death, n/',True),
    ]
    controlled={}
    for key,p,frac in cols:
        o=find(oldt,'Positive progesterone receptor' if key=='progesterone_receptor' else p)
        d=find(newt,'Positive progestrone receptor' if key=='progesterone_receptor' else p)
        n1=n(o[1]); n2=n(d[1])+n(d[2])
        assert n1==n2,(key,n1,n2)
        if frac:
            y=sum(fraction(q)[1] for q in d[1:3])
            z=fraction(o[1])[1] if '/' in o[1] else 56
            assert y==z
            controlled[key]=[n1,y]
        else: controlled[key]=[n1,56]
    p=n(find(oldt,'Fertility sparing after first treatment')[1]); q=sum(
        n(x) for x in find(newt,'Fertility sparing after first treatment')[1:3])
    o=n(find(oldt,'Extrauterine LGESS')[1]); m=int(re.search(r'Primary extrauterine LGESS \(n=(\d+)\)',newt[0][2])[1])
    assert [p,q,o,m]==[9,17,9,10]
    assert 'HR 4.5, 3.1, and 0.2, 95% CI 1.5–13.1, 1.3–7.3, and 0.1–0.7, p = 0.006, 0.009 and 0.006' in a
    eff=[
        ('ovary_retention_pfi',3.1,[1.3,7.3],.009,'HR 3.1, 95% CI: 1.3–7.3, P=0.009'),
        ('repeat_surgery_pfi',.2,[.1,.7],.006,'HR 0.2, 95% CI: 0.1–0.7, P=0.006'),
        ('ovary_retention_os',.3,[.04,2.5],.276,'HR 0.3, 95% CI: 0.04–2.5, P=0.276'),
        ('repeat_surgery_os',.3,[.1,1.0],.052,'HR 0.3, 95% CI: 0.1–1.0, P=0.052')
    ]
    assert 'HR 0.3 [95% CI 0.04–2.5], p = 0.276' in a
    assert 'HR 0.3 [95% CI 0.1–1.0], p = 0.052' in a
    assert all(e[-1] in b for e in eff)
    tests=dict(T1=printed_fisher(new,'T1',[135,8]),T2=printed_fisher(new,'T2',[46,10]))
    assert tests['T1']==dict(rows=13,matching_observed_direction_exact_fisher=13,
                            matching_probability_ordered_two_sided_fisher=2,nominal_point05_crossings_vs_two_sided=0)
    assert tests['T2']==dict(rows=18,matching_observed_direction_exact_fisher=18,
                            matching_probability_ordered_two_sided_fisher=3,nominal_point05_crossings_vs_two_sided=0)
    return dict(published_recurrent_n_both=56, categorical_printed_tests=tests,
                figure1_vs_table2=flow(cache,new,newt),publication_new_primary_n=143,
                entry=['2012-02','2019-06'],followup_cutoff='2020-06-01',
                common_authors=5,matched_aggregate_counts_and_denominators=controlled,
                primary_fertility_sparing_published_counts=[p,q],
                extrauterine_published_counts=[o,m],
                matched_printed_HR_CI_P={k:[h,c,v] for k,h,c,v,_ in eff},
                later_article_states_results_not_previously_presented_or_published=True)

P={'2021_2B':('pumch21.pdf',4,56,(750,1132,66,495)),
   '2021_2C':('pumch21.pdf',4,56,(1417,1799,65,494)),
   '2024_3C':('dai24.pdf',7,77,(1264,1664,47,494)),
   '2024_3E':('dai24.pdf',7,77,(686,1086,661,1108))}
def curves(cache):
    samples={}
    def extract(x):
        path,page,i,(x0,x120,y1,y0)=x
        a=native(cache/path,page,i).astype(np.int16)
        R,G,B=[a[:,:,k] for k in (0,1,2)]
        masks=[(B-R>12)&(B-G>10)&(R<205),(G-R>16)&(G-B>12)&(B<205)]
        seen={}
        for hue,mask in enumerate(masks):
            for t in range(1,120):
                cx=round(x0+t*(x120-x0)/120)
                rows=np.flatnonzero(mask[y1-8:y0+9,cx-1:cx+2].sum(1)>=2)+y1-8
                if not len(rows):continue
                blocks=[r for r in np.split(rows,np.flatnonzero(np.diff(rows)>3)+1) if len(r)>=2]
                if not blocks or len(blocks[-1])>13:continue
                seen[(hue,t)]=float((y0-np.median(blocks[-1]))/(y0-y1))
        return seen
    for k,o in P.items(): samples[k]=extract(o)
    out={}
    for u,v in [('2021_2B','2024_3C'),('2021_2C','2024_3E'),('2021_2B','2024_3E'),('2021_2C','2024_3C')]:
        mat={}
        for i,hue in enumerate(('blue','green')):
            joint=sorted(k for k in samples[u] if k[0]==i and k in samples[v])
            delta=np.array([100*abs(samples[u][k]-samples[v][k]) for k in joint])
            mat[hue]=dict(common_integer_month_points=len(delta),
                          median_absolute_difference_pp=round(float(np.median(delta)),6),
                          mean_absolute_difference_pp=round(float(np.mean(delta)),6),
                          p90_absolute_difference_pp=round(float(np.quantile(delta,.9)),6),
                          months_with_absolute_difference_under_1p5pp=int((delta<1.5).sum()))
            assert (np.median(delta)<.1) if u[-1]==('B' if v[-1]=='C' else 'C') else (np.median(delta)>30)
        out[u+'__'+v]=mat
    return out

def zhang(cache):
    p=cache/'zhang25.pdf'; x=xml(cache/'zhang25.xml')
    h=body(x)
    t=table(x,'Tab2'); rows=[r for r in t if r[0].isdigit()]
    assert len(rows)==4 and len(rows[0])==14
    spans=[[min(a),max(a)] for a in [list(map(float,[r[i] for r in rows])) for i in (8,9,10)]]
    m=re.search(r'Copy number were (\d+\.\d+) to (\d+\.\d+), (\d+\.\d+) to (\d+\.\d+) and (\d+\.\d+) to (\d+\.\d+)',h)
    yy=list(map(float,m.groups())); bodyranges=[yy[i:i+2] for i in range(0,6,2)]
    assert spans==[[8.63,17.91],[10.47,26.81],[10.02,20.29]]
    assert spans[0]!=bodyranges[0] and spans[1:]==bodyranges[1:]
    assert '9.59 to 17.91' in pdftext(p,4) and '8.63' in pdftext(p,5)
    f=tx(x.find(".//fig[@id='Fig1']/caption"))
    u=re.search(r'abdominal recurrences.*?\(Case (\d+), Fig\. 1G\)',h)
    v=re.search(r'Case (\d+); G, ×200',f)
    assert u and v and u[1]!=v[1]
    assert '×200' in pdftext(p,6) or '× 200' in pdftext(p,6)
    t3=table(x,'Tab3')
    c=t3[0].index('CyclinD1')
    cy=sorted(n(r[c]) for r in t3[1:] if r[0].isdigit())
    assert cy==[20,20,70,70]
    assert 'CyclinD1 positivity was seen in 2 tumors tested' in h
    return dict(four_cases=True,table_copy_ranges=dict(zip(('GLI1','MDM2','CDK4'),spans)),
                body_copy_ranges=dict(zip(('GLI1','MDM2','CDK4'),bodyranges)),
                gli1_table_min_printed_body_delta=round(bodyranges[0][0]-spans[0][0],2),
                original_Fig1G_body_case_differs_from_caption=True,
                cyclinD1_percentages=cy,cyclinD1_body_positive_n=2,
                cyclinD1_any_nonzero_n=4,cyclinD1_at_least_50pct_n=sum(q>=50 for q in cy))

def histology(cache):
    cv.setNumThreads(1);cv.setRNGSeed(7381)
    za=native(cache/'zhang25.pdf',6,113)
    le=native(cache/'lewis18.pdf',4,43)
    assert za.shape[:2]==(1528,2008) and le.shape[:2]==(1101,1468)
    A=[cv.cvtColor(za[a:b,c:d],cv.COLOR_RGB2GRAY)
       for a,b in ((77,475),(574,985),(1095,1490))
       for c,d in ((80,628),(749,1306),(1418,1973))]
    A += [cv.cvtColor(le[a:b,c:d],cv.COLOR_RGB2GRAY)
          for a,b in ((70,520),(620,1075)) for c,d in ((58,692),(782,1425))]
    def feature(v):
        k,d=cv.SIFT_create(nfeatures=850).detectAndCompute(v,None)
        return np.array([q.pt for q in k],dtype=np.float32),d
    B=[(feature(i),feature(np.fliplr(i).copy())) for i in A]
    matcher=cv.BFMatcher(cv.NORM_L2)
    def votes(a,b):
        pa,da=a;pb,db=b
        if da is None or db is None or min(len(da),len(db))<2:return 0
        def active(p,q):
            return {(m.queryIdx,m.trainIdx) for hits in matcher.knnMatch(p,q,k=2)
                    if len(hits)==2 for m,n0 in [hits] if m.distance<.72*n0.distance}
        pairs=sorted(active(da,db)&{(k,j) for j,k in active(db,da)})
        if len(pairs)<4:return 0
        j,k=np.array(pairs).T
        M,v=cv.estimateAffinePartial2D(pa[j],pb[k],method=cv.RANSAC,
                                      ransacReprojThreshold=3,maxIters=2000,confidence=.99)
        return int(v.sum()) if M is not None else 0
    r={ij:max(votes(B[ij[0]][0],d) for d in B[ij[1]]) for ij in combinations(range(len(B)),2)}
    v=A[6]
    moved=cv.warpAffine(v,cv.getRotationMatrix2D((v.shape[1]/2,v.shape[0]/2),10,.91),(v.shape[1],v.shape[0]))
    moved=cv.convertScaleAbs(moved[22:-23,24:-26],alpha=.95,beta=9)
    pos=votes(B[6][0],feature(moved))
    assert pos>=12
    return dict(total_panels=len(A),total_pairs=len(r),cutoff=12,within_Zhang_F_vs_G_geometric_inliers=r[5,6],
                max_distinct_published_panel_inliers=max(r.values()),
                n_distinct_pairs_at_cutoff=sum(v>=12 for v in r.values()),
                same_field_technical_control_inliers=pos)

def early_lineage(cache,manifest):
    f=cache/'pumch08.html'
    s=' '.join(html.fromstring(f.read_text(encoding='utf8')).text_content().split())
    assert all(k in s for k in ['1983年1月至2005年12月','子宫内膜间质肉瘤70例','低度恶性47例、高度恶性23例','46例(66%)子宫增大','17例(24%)','21例行诊刮术','术前诊断26例(37%)'])
    j=xml(cache/'pumch11e.xml')
    ab=tx(j.find('.//Abstract'))
    assert all(k in ab for k in ('from 1983 to 2005','51 of them','Uterine cavity lesions were found in 17 patients','uterine enlargement were presented in 71.0% and 65.7%'))
    picked=manifest['online_source_manual_transcription']['Jin_2010_original_Table1']
    assert picked['subtype_denominators']==[47,23]
    sums={k:sum(a) for k,a in picked.items() if k!='subtype_denominators'}
    assert sums==dict(preoperative_curettage=29,uterine_enlargement=37,uterine_cavity_lesion=20)
    ctrlfile=cache/'cai18.html'
    o=html.fromstring(ctrlfile.read_text(encoding='utf8'))
    ab=' '.join(o.xpath('//meta[@name="description"]/@content'))
    assert all(k in ab for k in ('78例经手术病理','72例','4例为高级别','2例为未分化'))
    return dict(treatment_center='Peking Union Medical College Hospital',shared_period=[1983,2005],
                shared_main_group_n=70,table_subtype_n=[47,23],jin_followup_n=51,
                china_2008_curettage_n=21,china_2008_uterine_enlargement_n=46,
                jin_2010_pubmed_abstract_uterine_enlargement_equivalent_count=46,
                jin_2010_pubmed_abstract_cavity_lesion_count=17,
                jin_2010_pubmed_abstract_preoperative_diagnoses=26,
                jin_2010_publisher_Table1_manual_transcription_subtotals=sums,
                fudan_2018_subtype_positive_control=[72,4,2])

def main():
    p=ArgumentParser()
    p.add_argument('--cache',type=Path,default=Path('cache'))
    p.add_argument('--out',type=Path,default=Path('results.json'))
    p.add_argument('--offline',action='store_true')
    a=p.parse_args()
    a.cache.mkdir(parents=True,exist_ok=True)
    manifest=json.loads(Path(__file__).with_name('sources.json').read_text())
    for s in manifest['files']:
        f=a.cache/s['file']
        if not f.exists():
            if a.offline:raise FileNotFoundError(f)
            with urlopen(Request(s['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=55) as n0, f.open('wb') as o:
                shutil.copyfileobj(n0,o)
        assert f.stat().st_size==s['bytes'] and sha256(f.read_bytes()).hexdigest()==s['sha256'],f
    data=dict(recurrent_cohort=recurrence(a.cache),curves=curves(a.cache),gli1_pathology=zhang(a.cache),
              pathology_limited_screen=histology(a.cache),domestic_historical_pathology=early_lineage(a.cache,manifest))
    a.out.write_text(json.dumps(data,ensure_ascii=False,sort_keys=True,indent=2)+'\n',encoding='utf8')

if __name__=='__main__':main()
