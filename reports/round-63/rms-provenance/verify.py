#!/usr/bin/env python3
"""Independent audit of published RMS aggregate tables and selected original images."""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from itertools import combinations
import json, math, re, subprocess, gzip
from pathlib import Path

import fitz
from lxml import etree
import numpy as np
from openpyxl import load_workbook
from PIL import Image


def clean(s):
    return re.sub(r'\s+', ' ', s).strip()


def run(c, offline):
    m = json.loads(Path(__file__).with_name('sources.json').read_text())['files']
    c.mkdir(exist_ok=True,parents=True)
    for f,v in m.items():
        p=c/f
        if not p.is_file() and not offline:
            subprocess.run(['curl','-fLsS','--max-time','95','--retry','2',v['url'],'-o',str(p)],check=True)
        assert sha256(p.read_bytes()).hexdigest()==v['sha256'],f
    return c


def rnd(v):
    return round(float(v),9)


def fisher(a,n,b,m):
    k=a+b
    def prob(x):
        return Fraction(math.comb(k,x)*math.comb(n+m-k,n-x), math.comb(n+m,n))
    return rnd(sum(z for i in range(max(0,k-m),min(n,k)+1) if (z:=prob(i))<=prob(a)))


def frac_phi(a,b,c,d):
    return rnd((a*d-b*c)/math.sqrt((a+b)*(c+d)*(a+c)*(b+d)))


def pdftext(path):
    with fitz.open(path) as d:
        return [clean(p.get_text()) for p in d]


def pilimg(path):
    return np.array(Image.open(path).convert('RGB'))


def imgobj(path, ref):
    with fitz.open(path) as d:
        z=d.extract_image(ref)
        return np.array(Image.open(BytesIO(z['image'])).convert('RGB'))


def rows(path, tablename):
    w=load_workbook(path, read_only=True, data_only=True)
    arr=list(w[tablename].values)
    w.close()
    return arr


def pie(a):
    # Original archived and PDF image are different encodings/sizes. These
    # coordinates reference the figure scaled to 450 px wide, height 786.
    h,w=a.shape[:2]
    mul=np.array([w/450,h/786])
    def at(x,y):
        b=np.rint(np.array([x,y])*mul).astype(int)
        return a[b[1],b[0]].astype(float)
    anchors=[(315,261),(246,262),(237,261),(232,254)]
    pal=np.array([at(*z) for z in anchors])
    # Angular median over a radial annulus away from the printed percentages, outer border and centre.
    angles=np.arange(-90,270,.1)
    th=np.deg2rad(angles)
    pv=[]
    for rad in [40,43,46,49,52]:
        pp=np.stack([280+rad*np.cos(th),240+rad*np.sin(th)],axis=-1)
        xy=np.rint(pp*mul).astype(int)
        pv.append(a[xy[:,1],xy[:,0]])
    vals=np.median(np.stack(pv,axis=1).astype('float64'),axis=1)
    ix=np.argmin(np.linalg.norm(vals[:,None,:]-pal[None,:,:],axis=2),axis=1)
    q=np.bincount(ix,minlength=4)/len(ix)*100
    return {'dimensions_xy':[w,h],'center_xy_in_normalized_450x786':[280,240],
            'radii_px_in_normalized_450x786':[40,43,46,49,52],
            'color_anchors_xy_in_normalized_450x786':anchors,'palette_rgb':pal.astype(int).tolist(),
            'arc_percentages_by_key':[rnd(x) for x in q]}


def hu(c):
    E=etree.parse(str(c/'PMC11417342.1.xml'))
    tx=clean(' '.join(E.xpath('/article/body//text()')))
    assert '51 primary tumors' in tx and 'established 9 RMS PDCs from primary tumors' in tx
    assert 'all PAX3-FOXO1 fusion-positive by fluorescence' in tx
    assert 'PAX3 or FOXO1 break-apart probes' in tx and 'single individual' in tx
    # Uses only source and classification columns; written output contains no sample codes or case attributes.
    s1=rows(c/'mmc2.xlsx','Table S1')
    s2=rows(c/'mmc3.xlsx','Table S2')
    s4=rows(c/'mmc5.xlsx','Table S4')
    s5=rows(c/'mmc6.xlsx','Table S5')
    def named(a):
        return isinstance(a,str) and a.startswith('ZJUCH-RMS-')
    def clean_sample(t):
        return {q[0]:q for q in t if named(q[0])}
    tab={str(a).strip():b for a,b,_ in s1 if isinstance(b,(int,float))}
    assert [tab[z] for z in ('ERMS','ARMS','SRMS')]==[40,10,1]
    assert [tab[z] for z in ('Pelvis and genitourinary tract','Extremities','Head and neck','Others')]==[28,7,1,15]
    assert s2[1][4]=='Source (primary/metastasis/relapse)' and s2[1][6]=='Subtype'
    assert s2[1][10:12]==('PAX3 interrupted','FOXO1 interrupted')
    t=clean_sample(s2)
    assert len(t)==51 and len(t)==sum(named(q[0]) for q in s2)
    assay=Counter((q[10],q[11]) for q in t.values() if q[6]=='ARMS')
    assert assay=={('Yes','Yes'):7,('No','Yes'):2,('NA','Yes'):1}
    source=Counter(q[4] for q in t.values())
    assert source=={'Primary':37,'Relapse':9,'Metastasis':5}
    literal=Counter(q[6] for q in t.values())
    assert literal=={'ERMS':37,'ARMS':10,'EMRS':3,'SRMS':1}
    joint=Counter((q[4],q[6]) for q in t.values())
    # Table 1: published PDC Source column (not tissue or donor accession).
    P=E.xpath('//table-wrap[@id="tbl1"]//tbody/tr')
    pdc_sources=Counter(clean(' '.join(r.xpath('./td[5]//text()'))) for r in P)
    assert pdc_sources=={'Primary':7,'Relapse':1,'Metastasis':1}
    assert s4[1][5]=='Gene.refGene' and s5[1][5]=='Gene.refGene'
    recordset={q[0] for q in s4 if named(q[0]) and q[5]}
    assert recordset==set(t)
    ras={q[0] for q in s4 if named(q[0]) and q[5] in ('HRAS','KRAS','NRAS')}
    tp53={q[0] for q in s4 if named(q[0]) and q[5]=='TP53'}
    def compare(primary=False, strict=False):
        ER={'ERMS'} if strict else {'ERMS','EMRS'}
        selection={k for k,q in t.items() if not primary or q[4]=='Primary'}
        A=selection&{k for k,q in t.items() if q[6] in ER}
        B=selection&{k for k,q in t.items() if q[6]=='ARMS'}
        a,b=len(A&ras),len(B&ras)
        return {'ERMS_RAS_positive_total':[a,len(A)],'ARMS_RAS_positive_total':[b,len(B)],
                'two_sided_Fisher':fisher(a,len(A),b,len(B))}
    def anap(primary=False):
        g={k for k,q in t.items() if not primary or q[4]=='Primary'}
        xx=g&tp53; yy=g-tp53; a,b=(sum(t[q][7]=='Yes' for q in z) for z in (xx,yy))
        return {'TP53_present_anaplastic_total':[a,len(xx)],'TP53_other_anaplastic_total':[b,len(yy)],
                'two_sided_Fisher':fisher(a,len(xx),b,len(yy))}
    pdc_variant_keys={q[0] for q in s5 if named(q[0]) and q[5]}
    linked_variant_s5_sources=Counter(t[k][4] for k in pdc_variant_keys&set(t))
    picture={}
    for f, ar in [('gr1.jpg',pilimg(c/'gr1.jpg')),('pdf_object_97',imgobj(c/'PMC11417342.1.pdf',97))]:
        picture[f]=pie(ar)
        ans=picture[f]['arc_percentages_by_key']
        expected=[52.94,13.73,1.96,31.37]
        assert max(abs(x-y) for x,y in zip(ans,expected))<1.8,(f,ans)
    page=pdftext(c/'PMC11417342.1.pdf')
    assert any('51 pri- mary tumors' in b or '51 primary tumors' in b for b in page)
    assert any('FISH' in b and 'break-apart probes' in b for b in page)
    return {'tissue_sources_S2':dict(source),'PDC_sources_main_table1':dict(pdc_sources),
            'paired_S5_tissue_key_match_by_provenance_aggregates':dict(linked_variant_s5_sources),
            'S4_distinct_joined_tissues':len(recordset),'S2_cross_source_labeled_histology':{
                f'{a}/{b}':v for (a,b),v in sorted(joint.items())},
            'printed_S1_site_count':[28,7,1,15],'Figure1C_direct_label_percent':[52.94,13.73,1.96,31.37],
            'Figure1C_count_from_printed_percent':[27,7,1,16],'observed_image_arcs':picture,
            'ARMS_count_FOXO1_yes_with_PAX3_yes_no_unavailable':[7,2,1],
            'IHC_tested_S2_positive_as_control':{gene:Counter(q[j] for q in t.values()) for gene,j in [('MYOD1',8),('MYOG',9)]},
            'RAS_positive_tissues_by_source':Counter(t[k][4] for k in ras),
            'RAS_comparisons':{'full_with_S1_ERMS_mapping':compare(), 'primary_with_S1_ERMS_mapping':compare(True),
                              'primary_strict_ERMS_only':compare(True,True)},
            'TP53_anaplasia_aggregate_control':{'full':anap(),'primary':anap(True)}}


def wu(c):
    pp=pdftext(c/'wu-pub.pdf')
    assert all(x in pp[3] for x in ('37(84.091)','7(15.909)','9(26.471)','25(73.529)','0.518'))
    p=37+9; q=37+7; N=78
    # Midranks of a binary variable are affine in the indicator; Spearman = phi.
    r=frac_phi(37,7,9,25)
    X2=(r*r)*N
    ri=0.518
    # Example ordinal score cross-table with the same collapsed table:
    # constructed as an alternative; never attributed to the authors.
    scores=[0,1,2,3,4,6,9]
    mat=np.array([[1,1,1,0,0,0,0],[1,0,3,2,0,1,0],[3,2,1,3,0,1,1],
                  [4,1,1,1,1,4,1],[0,1,1,1,2,3,3],[1,0,0,2,6,2,4],[1,0,0,0,5,6,6]])
    assert [int(mat[a,b].sum()) for a,b in [(slice(4,7),slice(4,7)),(slice(4,7),slice(0,4)),
            (slice(0,4),slice(4,7)),(slice(0,4),slice(0,4))]]==[37,7,9,25]
    a=mat.sum(1); b=mat.sum(0)
    v=np.cumsum(a)-(a-1)/2-(N+1)/2
    w=np.cumsum(b)-(b-1)/2-(N+1)/2
    r0=(v@mat@w)/math.sqrt((a@v**2)*(b@w**2))
    assert abs(r0-ri)<.0005
    synthetic={'illustrative_only_valid_integer_product_score_levels':scores,
               'ordinal_table':mat.tolist(),'midrank_Spearman':rnd(r0)}
    return {'printed_n':78,'printed_binary_table':[[37,7],[9,25]],'positive_margins':[q,p],
            'printed_r':ri,'binarized_midrank_spearman':r,
            'binary_Pearson_chisquare':rnd(X2),'binary_fisher_two_sided_p':fisher(37,44,9,34),
            'non_binary_alternative_demonstrated_illustrative_only':synthetic}


def geo(c):
    def titles(fn):
        s=(c/fn).read_text(errors='replace')
        blocks=re.split(r'^\^SAMPLE = ',s,flags=re.M)[1:]
        return {x[1].strip() for b in blocks if (x:=re.search(r'^!Sample_title = (.+)',b,re.M))}
    R=titles('GSE108022-gsm.txt'); E=titles('GSE114621-gsm.txt')
    with gzip.open(c/'GSE108022_metadata.txt.gz','rt') as f:
        metadata={r[0]:r[1] for s in f.readlines()[1:] if len(r:=s.strip().split('\t'))==2}
    assert len(R)==106 and len(E)==101 and set(metadata)==R
    bins=Counter(metadata[x] for x in R&E)
    assert bins=={'PAX3-FOXO1':3,'PAX7-FOXO1':1,'Fusion_negative':3}
    # Authors already disclose this example; its presence checks the identifier parser only.
    pp=pdftext(c/'PMC9924292.1.pdf')
    assert any('seven of the 11 were included in GSE108022' in x for x in pp)
    return {'pre_disclosed_overlap_positive_control_only':[len(R),len(E),len(R&E)],
            'aggregate_shared_subtype_counts':dict(bins)}


def scan(c):
    import cv2 as cv
    cv.setNumThreads(1)
    definitions=[
      ('Wu_F1','wu-1.jpg',798,156,[(42,20,197,122),(225,20,390,122),(415,20,577,122),(610,20,759,122)]),
      ('Liu_F1','ACP2020-2563208.001.jpg',697,877,[(18,21,307,217),(373,21,674,218),
          (24,318,305,506),(374,319,670,503),(33,610,310,805),(399,611,669,806)]),
      ('Diao_F1','diao-f1.jpg',479,170,[(16,12,231,146),(260,12,463,146)]),
      ('Diao_F2','diao-f2.jpg',479,171,[(16,10,229,150),(271,11,462,148)]),
      ('Hu_F1DE','gr1.jpg',450,786,[(46,334,229,405),(250,334,434,405),(46,444,229,520),
          (250,444,434,520),(46,585,229,663),(250,585,434,663),(46,696,229,766),(250,696,434,766)])]
    index={}; crops={}
    def crop(a,ref,box):
        w,h=ref
        b=[round(x*a.shape[1-(i%2)]/(h if i%2 else w)) for i,x in enumerate(box)]
        x,y,X,Y=b
        return b,a[y:Y,x:X]
    sift=cv.SIFT_create(nfeatures=650,contrastThreshold=.015)
    def pre(a):
        g=cv.cvtColor(a,cv.COLOR_RGB2GRAY)
        f=220/max(g.shape)
        g=cv.resize(g,None,fx=f,fy=f,interpolation=cv.INTER_AREA if f<1 else cv.INTER_CUBIC)
        pts,d=sift.detectAndCompute(g,None)
        return g,np.float32([k.pt for k in pts]),d
    def match(A,B):
        q,x,d=A; r,y,e=B
        if d is None or e is None or min(len(d),len(e))<2:return (0,0,None)
        m=cv.BFMatcher(cv.NORM_L2)
        g=[u for u,v in m.knnMatch(d,e,k=2) if u.distance<.74*v.distance]
        if len(g)<4:return (0,0,None)
        X=np.float32([x[u.queryIdx] for u in g]); Y=np.float32([y[u.trainIdx] for u in g])
        cv.setRNGSeed(63)
        M,b=cv.estimateAffinePartial2D(X,Y,ransacReprojThreshold=2.5,maxIters=1400,refineIters=10)
        if M is None:return (0,0,None)
        b=b.ravel()>0;n=int(b.sum())
        h=float(cv.contourArea(cv.convexHull(Y[b]))) if n>=3 else 0.
        if n<10 or h<300:return (n,round(h,2),None)
        U=cv.warpAffine(q,M,r.shape[::-1])
        w=cv.warpAffine(np.ones(q.shape,np.uint8),M,r.shape[::-1],flags=cv.INTER_NEAREST)
        w=cv.erode(w,np.ones((7,7),np.uint8)).astype(bool)
        if int(w.sum())<500:return (n,round(h,2),None)
        z=lambda a:a.astype('float32')-cv.GaussianBlur(a.astype('float32'),(0,0),1.5)
        return (n,round(h,2),round(float(np.corrcoef(z(U)[w],z(r)[w])[0,1]),6))
    for z,f,W,H,boxes in definitions:
        a=pilimg(c/f)
        for i,b in enumerate(boxes):
            key=(z,i+1); bb,U=crop(a,(W,H),b)
            index[key]=[pre(U),pre(U[:,::-1].copy())]; crops[key]=bb
    controls={}
    # PDF figure elements are a second rendition of original optics.
    for root,f,ix,refs,coords in [('Wu_F1','wu-pub.pdf',124,(798,156),definitions[0][4]),
                                ('Hu_F1DE','PMC11417342.1.pdf',97,(450,786),definitions[-1][4])]:
        a=imgobj(c/f,ix)
        for j in (0,2):
            bb,Q=crop(a,refs,coords[j])
            # Shape matching done by the same descriptor pipeline. Downsample the high-res crop first.
            bw,bh=crops[root,j+1][2]-crops[root,j+1][0],crops[root,j+1][3]-crops[root,j+1][1]
            Q=cv.resize(Q,(bw,bh),interpolation=cv.INTER_AREA)
            result=match(index[root,j+1][0],pre(Q))
            controls[f'{root}_{j+1}']={'original_pdf_xref':ix,'pdf_box_xyxy':bb,'matches':result}
    assert all(q['matches'][0]>=12 and q['matches'][1]>=350 and q['matches'][2]>=.65 for q in controls.values())
    matches=[]
    for k,l in combinations(index,2):
        for flip in (0,1):
            n,h,r=match(index[k][flip],index[l][0])
            matches.append((n,h,r,k,l,bool(flip)))
    keep=[x for x in matches if x[0]>=12 and x[1]>=350 and x[2] is not None and x[2]>=.65]
    return {'panels':dict(Counter(k for k,j in index)),
            'n_distinct_pairs':len(matches)//2,'n_searches':len(matches),'n_above_all_thresholds':len(keep),
            'images_with_pair_above_thresholds':keep,'max_inliers_distinct':max(z[0] for z in matches),
            'controls_published_native_pdf_vs_jpg':controls,
            'archive_crops_xyxy':{f'{k}_{j}':v for (k,j),v in crops.items()}}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache-dir',type=Path,default=Path('cache'))
    p.add_argument('--offline',action='store_true')
    p.add_argument('--out',type=Path,default=Path('results.json'))
    a=p.parse_args(); c=run(a.cache_dir,a.offline)
    d={'hu_tissue_provenance':hu(c),'wu_IHC_binary_correspondence':wu(c),
       'frontiers_GEO_positive_control':geo(c),'histology_screen':scan(c)}
    a.out.write_text(json.dumps(d,ensure_ascii=False,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
