#!/usr/bin/env python3
"""Provenance and denominator checks using public Rosai–Dorfman pathology records."""
import argparse,json,math,re,subprocess
from collections import Counter
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from pathlib import Path
from statistics import median
from urllib.request import Request,urlopen
import cv2 as cv
import fitz
from docx import Document
from lxml import etree as E,html
import numpy as np
from PIL import Image
from scipy.stats import chi2
ROOT=Path(__file__).resolve().parent
def tx(x):return ' '.join(''.join(x.itertext()).split())
def xml(c,n):return E.parse(str(c/f'PMC{n}.1.xml'))
def pdf(c,n,p=None):
    f=f'PMC{n}.1.pdf' if isinstance(n,int) else n
    q=['pdftotext','-layout']
    if p:q+=['-f',str(p),'-l',str(p)]
    return subprocess.check_output(q+[str(c/f),'-'],text=True,stderr=subprocess.DEVNULL)
def tags(s,*keys):
    for k in keys:assert k in s,k
def rxs(s,*keys):
    for k in keys:assert re.search(k,s,re.S),k
def fx(v):return float(f'{float(v):.12g}')
def tbl(d,n):
    return d.xpath(f'(/article/body//table-wrap)[{n}]')[0]
def rr(d,n):
    return [[tx(v) for v in r.findall('./td')] for r in tbl(d,n).findall('.//tbody/tr')]
def doc(c,n):
    f=f'PMC{n}.1.pdf' if isinstance(n,int) else n
    return fitz.open(str(c/f))
def pic(d,idx):
    return np.array(Image.open(BytesIO(d.extract_image(idx)['image'])).convert('RGB'))
def body(d):return ' '.join(tx(p) for p in d.xpath('/article/body//p'))
def abstract(d):return ' '.join(tx(p) for p in d.xpath('/article/front/article-meta/abstract|/article/front/article-meta/trans-abstract'))
def refseq(c):
    raw=(c/'refseq-kmt2d-nrxn3.gb').read_text()
    ans={}
    for rec in raw.split('\n//'):
        if 'VERSION' not in rec:continue
        ver=re.search(r'^VERSION\s+(\S+)',rec,re.M).group(1)
        g=re.search(r'/gene="([^"]+)"',rec).group(1)
        st,ed=map(int,re.search(r'^     CDS\s+(\d+)\.\.(\d+)',rec,re.M).groups())
        seq=''.join(re.findall(r'[a-z]+',rec.split('\nORIGIN')[1])).upper()
        ans[g]=(ver,seq[st-1:ed])
    assert {k:v[0] for k,v in ans.items()}=={'NRXN3':'NM_004796.6','KMT2D':'NM_003482.4'}
    def codon(g,p,edit):
        v,a=ans[g]
        idx=(p-1)//3*3; i=(p-1)%3;cod=a[idx:idx+3]
        return dict(transcript=v,reference_triplet=cod,triplet_applying_the_reported_alternate=cod[:i]+edit+cod[i+1:],
                    reference_matches_published_ref_at_base=(cod[i]=='G'))
    out={k:codon(k,1285,'A') for k in ('NRXN3','KMT2D')}
    assert out['NRXN3']['reference_triplet']=='GTG' and out['KMT2D']['reference_triplet']=='CAG'
    return out
def fu(c):
    d=xml(c,7342879);s=body(d)
    tags(s,'3例患者（33%）检测到KMT2D基因错义突变','c.1285G>A（p. V429M）','25个SNV或InDel','9例患者')
    r=rr(d,2);raw=[]
    for x in r:
        assert len(x) in (6,8),(len(x),x[:1])
        if len(x)==8:sample=x[0]
        raw.append((sample,*x[-6:]))
    assert len(raw)==25 and len({x[0] for x in raw})==9 and len({x[1].upper() for x in raw})==16
    hit={p:(g,tx,c0) for _,g,tx,k,e,c0,p in raw}
    kmt=[x[-1] for x in raw if x[1]=='KMT2D']
    assert hit['p. V429M'][:2]==('NRXN3','NM_004796'),hit.get('p. V429M')
    assert sorted(kmt)==['p. A2939S','p. D2037E','p. P2913S'],kmt
    rxs(pdf(c,7342879,4),r'NRXN3\s+NM_004796\s+SNV\s+Exon 9\s+c\.1285 G>A\s+p\. V429M',
        r'KMT2D\s+NM_003482\s+SNV\s+Exon 34\s+c\.8737 C>T\s+p\. P2913S')
    rxs(pdf(c,7342879,5),r'KMT2D\s*基因错义突变',r'c\.1285G[＞>]A')
    a=rr(d,1);fs=[int(r[-2]) for r in a if r[-2].isdigit()]
    assert len(a)==23 and len(fs)==19 and median(fs)==24
    assert Counter(x[-1] for x in a)=={'无复发生存':19,'失访':4}
    return dict(WES_n=9,observed_table_n_genes=16,observed_table_variants=25,
        KMT2D_count_unchanged=len(kmt),variant_misattributed_in_discussion='p.V429M',
        reported_discussion_gene='KMT2D',Table2_gene='NRXN3',KMT2D_table_third_variant='p.P2913S',
        no_recurrence_with_followup=19,median_followup_months=24,lost_to_followup=4,reference_sequence_check=refseq(c))
def tang(c):
    d=xml(c,9064053);b=body(d)
    tags(b,'average age of 46.9 years','a median age of 50 years','showed a striated structure','no occlusive phlebitis or storiform structures were found',
         '10 cases were from the Changhai Hospital','from January 2014 to January 2022','19 cases with sequencing results')
    corr=xml(c,9270901)
    tag=' '.join(tx(x) for x in corr.xpath('//p'))
    tags(tag,'there is an error in affiliation 2','Yunnan Province Clinical Research Center for Hematologic Disease')
    a=rr(d,1)
    yrs=[int(r[2]) for r in a]
    assert len(a)==27 and sum(yrs)==1245 and median(yrs)==50
    dx=doc(c,9064053);assert len(dx[5].get_image_rects(67))==1 and pic(dx,67).shape[:2]==(750,1000)
    rxs(pdf(c,9064053,6),r'Figure 4\s+Obvious fibrous tissue hyperplasia with storiform structure')
    def state(s):
        return s if s in ('Negative','Failed','No paraffin block') else 'variant'
    sc=Counter(state(r[-1]) for r in a)
    assert sc=={'Negative':15,'Failed':3,'No paraffin block':5,'variant':4}
    return dict(Table1_n=27,Table1_age_sum=1245,Table1_mean_age=fx(sum(yrs)/len(yrs)),printed_mean_age=46.9,
        Table1_median_age=median(yrs),printed_median_age=50,Table1_variant_positive=4,Table1_results_received=19,
        Changhai_institution_part_n=10,
        Figure4_storiform_page=6,Figure4_storiform_xref=67,formal_corrigendum_scope='affiliation 2')
def weng(c):
    d=xml(c,9520307);b=body(d)
    tags(b,'22.7% (15/66)','5-year PFS of the patients with primary intraosseous RDD was 57.5%',
         'p = 0.031','some cases'.capitalize()+' were included in two articles')
    summ=next(r for r in rr(d,2) if r[0].startswith('Outcome'))
    assert summ[1:4]==['0/4','15/47','16/50'],summ
    z=pdf(c,9520307,4);rxs(z,r'Outcome.{0,100}0/4\s+15/47\s+16/50')
    t=Document(str(c/'weng-Table_2.docx')).tables[0]
    a=[[v.text.strip() for v in r.cells] for r in t.rows[1:]]
    def tstock(s):
        m=re.fullmatch(r'(NED|Progression|Recurrence),\s*(\d+(?:\.\d+)?)',s)
        assert m,s
        return m.group(1),float(m.group(2))
    zz=rr(d,1)
    assert len(zz)==4 and len(a)==62
    def parse(rows,orig):
        o=[]
        for row in rows:
            st,tm=tstock(row[-1])
            o.append((row[2],tm,st!='NED',row[0] if orig else 'institution',st))
        return o
    ex=parse(a,True);in0=parse(zz,False);total=ex+in0
    assert Counter(r[-1] for r in ex)=={'NED':47,'Progression':10,'Recurrence':5}
    assert all(r[-1]=='NED' for r in in0)
    def km(data,T=60.):
        h=1.
        for t in sorted({time for _,time,event,_,_ in data if event and time<=T}):
            n=sum(r[1]>=t for r in data);n1=sum(r[1]==t and r[2] for r in data);h*=1-n1/n
        return fx(h),sum(r[1]>=T for r in data)
    def log_rank(data):
        o=v=0.
        for t in sorted({z[1] for z in data if z[2]}):
            a,b=[sum(z[1]>=t and z[0]==g for z in data) for g in ('M','F')]
            k=sum(z[1]==t and z[2] for z in data);m=sum(z[1]==t and z[2] and z[0]=='M' for z in data);n=a+b
            o+=m-k*a/n
            if n>1:v+=k*(n-k)*a*b/(n*n*(n-1))
        return fx(chi2.sf(o*o/v,1))
    terms=Counter(x[3] for x in total)
    drop={k:log_rank([x for x in total if x[3]!=k]) for k,v in terms.items() if v>=4}
    h=log_rank(total);zz=km(total)
    assert round(100*zz[0],1)==57.5 and round(h,3)==.031
    # Aggregate extreme sensitivity if the one discrepant event were made at one possible censored row's follow-up time.
    options=[]
    for i,row in enumerate(total):
        if row[2]:continue
        vals=total[:];vals[i]=(row[0],row[1],True,row[3],row[4]);options.append(log_rank(vals))
    return dict(Table2_printed_outcome_totals=[16,50],Table2_literature_and_institution_counts=[[15,47],[0,4]],
        aggregate_documented_event_censored_counts=[15,51],Supplement2_categories=dict(Counter(x[-1] for x in ex)),
        N_66_5y_KM=zz[0],N_66_at_risk_before_5y=zz[1],
        male_and_female_5y_KM={g:km([x for x in total if x[0]==g])[0] for g in ('M','F')},
        gender_log_rank_P=h,largest_sources_leave_one_out_P=drop,one_row_5year_event_sensitivity_P_range=[min(options),max(options)],
        gender_log_rank_p_gte_05_when_one_censored_row_flipped=sum(x>=.05 for x in options),n_one_row_sensitivity=len(options))
def changmethods(raw):
    d=html.fromstring(raw,parser=html.HTMLParser(encoding='utf-8'))
    x=[' '.join(v.xpath('string(.)').split()) for v in d.xpath('//p')]
    t=[k for k in x if k.startswith('Patients with RDD diagnosed between January 2005')]
    assert len(t)==1
    tags(t[0],'December 2022','Peking Union Medical College Hospital','Tongji Medical College Union Hospital','first-line treatment initiation to the first event','January 15, 2023')
    return t[0].encode()
def chang(c):
    d=xml(c,10428892);v=body(d)
    tags(v,'104 RRD patients','59 (55.6%)','4 (3.4%)','31 (23.7%)','Among the 46 patients','22.2%','17.8%','11.1%','from diagnosis to the first event')
    w=changmethods((c/'chang104.html').read_bytes()).decode()
    cand=[]
    for n in range(1,47):
        vs=[sum(round(100*k/n,1)==p for k in range(n+1)) for p in [22.2,17.8,11.1]]
        if all(vs):cand.append(n)
    assert cand==[45]
    yes=[(k,q,fx(100*k/104)) for k,q in [(59,55.6),(4,3.4),(31,23.7)]]
    for k,q,_ in yes:assert not [j for j in range(k,105) if round(100*k/j,1)==q]
    return dict(conference_n=104,counts_reported_percent_crude_full_cohort_percent=yes,
      among_46_all_three_variant_frequencies_joint_integer_denominator=cand[0],
      conference_EFS_time_zero='diagnosis',final_publisher_preview_EFS_time_zero='first-line treatment initiation',
      case_window_shared='2005-01 through 2022-12',formal_published_last_followup_date='2023-01-15')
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
def screens(c,meta):
    cv.setNumThreads(1);cv.setRNGSeed(0)
    q={};prior=None
    for name,n,pg,xr,w,h,xy in meta['histology_windows']:
        if prior!=(n,pg,xr):
            f=doc(c,n);assert len(f[pg-1].get_image_rects(xr))==1
            ar=pic(f,xr);assert ar.shape[:2]==(h,w)
            prior=(n,pg,xr)
        a,b,A,B=xy;q[name]=ar[b:B,a:A].copy()
    del ar,f
    def pre(x):
        aa,bb=prep(x),prep(x,True);return [(aa,kp(aa)),(bb,kp(bb))]
    def comp(A,B):
        options=[]
        for i,(g,gc) in enumerate(A):
            h,hc=B[0];n,j,r,a=compare(g,h,gc,hc)
            options.append(dict(flip=bool(i),matched=n,geometric_inliers=j,highpass_r=r))
        return max(options,key=lambda x:(x['geometric_inliers'],x['highpass_r'] or -1))
    A={k:pre(v) for k,v in q.items()}
    rt=[dict(i=i,j=j,**comp(A[i],A[j])) for i,j in combinations(A,2)]
    pos=[]
    for k in meta['synthetic_positive_panels']:
        x=q[k];h,w=x.shape[:2]
        z=cv.resize(x[h//12:h*9//10,w//11:w*9//10][:,::-1,:],None,fx=.82,fy=.82,interpolation=cv.INTER_AREA)
        _,j=cv.imencode('.jpg',z,[cv.IMWRITE_JPEG_QUALITY,77])
        pos.append(dict(source=k,**comp(A[k],pre(cv.imdecode(j,cv.IMREAD_COLOR)))))
    pass0=lambda i:i['geometric_inliers']>=14 and (i['highpass_r'] or 0)>=.59
    assert all(map(pass0,pos)),pos
    return dict(n_windows=len(q),all_pair_count=len(rt),cross_article_pairs=sum(r['i'].split('_')[0]!=r['j'].split('_')[0] for r in rt),
       high_matching_pairs=[r for r in rt if pass0(r)],synthetic_positive_controls=pos,all_pairs=rt)
def wang_phase(c,meta):
    # Fig 2 six published rasters, same lesion; no tissue-data merge.
    w=doc(c,'rd17-native.pdf')
    X={}
    for name,idx,s in meta['Wang_Fig2_images']:
        assert len(w[2].get_image_rects(idx))==1
        z=pic(w,idx);assert z.shape[:2]==tuple(s)
        z=cv.cvtColor(z,cv.COLOR_RGB2GRAY)[50:850,100:900]
        q=cv.createCLAHE(1.4,(8,8)).apply(z)
        K,S=cv.SIFT_create(nfeatures=2500,contrastThreshold=.017).detectAndCompute(q,None)
        X[name]=q,np.float32([k.pt for k in K]),S
    def match(a,b):
        g,pt,q=X[a];h,rt,s=X[b]
        good=[m for m,n in cv.BFMatcher().knnMatch(q,s,2) if m.distance<.8*n.distance]
        A,ins=cv.estimateAffinePartial2D(np.float32([pt[m.queryIdx] for m in good]),
          np.float32([rt[m.trainIdx] for m in good]),method=cv.RANSAC,ransacReprojThreshold=3.5,maxIters=3500)
        g=cv.warpAffine(g.astype('f'),A,(800,800)); h=h.astype('f')
        mask=(g>22)&(h>22)&(g<245)&(h<245)
        mask=cv.erode(mask.astype('uint8'),np.ones((5,5),'uint8'))>0
        rr=[]
        for sig in [0.,1.0,2.0,5.0]:
            hp=lambda x:x-cv.GaussianBlur(x,(0,0),sig) if sig else x
            rr.append(fx(np.corrcoef(hp(g)[mask],hp(h)[mask])[0,1]))
        return dict(pair=a+b,geometric_inliers=int(ins.sum()),valid_pixels=int(mask.sum()),correlation_sigmas_0_1_2_5=rr)
    cv.setNumThreads(1);cv.setRNGSeed(0)
    all0=[match(i,j) for i,j in combinations(X,2)]
    e=next(z for z in all0 if z['pair']=='ef');assert .70<e['correlation_sigmas_0_1_2_5'][0]<.95
    return dict(all_same_public_fig2_pair_diagnostics=all0,n_panels=len(X),association='same lesion according to native p3 legend; figure uses distinct named CT/MR sequence and contrast labels')
def h(data):return sha256(data).hexdigest()
def canonical(r,data):return changmethods(data) if r.get('normalize')=='nature_preview_methods' else data
def main():
    g=argparse.ArgumentParser();g.add_argument('--offline',action='store_true')
    g.add_argument('--cache',type=Path,default=ROOT/'cache');g.add_argument('--output',type=Path);a=g.parse_args()
    m=json.loads((ROOT/'sources.json').read_text())
    for r in m['native_files']:
        p=a.cache/r['file']
        if not p.exists() and not a.offline:
            req=Request(r['url'],headers={'User-Agent':'Mozilla/5.0'})
            q=urlopen(req,timeout=110).read()
            assert h(canonical(r,q))==r['sha256'],r['file']
            a.cache.mkdir(parents=True,exist_ok=True);p.write_bytes(q)
        q=canonical(r,p.read_bytes())
        assert h(q)==r['sha256'] and len(q)==r['bytes'],p
    d=dict(Fu23=fu(a.cache),Tang27=tang(a.cache),Weng66=weng(a.cache),Chang104=chang(a.cache),histology_compare=screens(a.cache,m),Wang_MRI_same_lesion_control=wang_phase(a.cache,m))
    s=json.dumps(d,ensure_ascii=False,sort_keys=True,indent=2)+'\n'
    if a.output:a.output.write_text(s)
    else:print(s,end='')
if __name__=='__main__': main()
