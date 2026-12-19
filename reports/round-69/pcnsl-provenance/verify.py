#!/usr/bin/env python3
"""Audit public PCNSL sample provenance, subgroup screening and clinical tables."""
import argparse
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from io import BytesIO
import json,math,re,subprocess,warnings
from urllib.request import Request,urlopen
import cv2 as cv
import fitz
from lxml import etree as E
import numpy as np
from openpyxl import load_workbook
from PIL import Image
from scipy.stats import mannwhitneyu
HOME=Path(__file__).resolve().parent
def p(c,f,page=None):
    cmd=['pdftotext','-layout']
    if page is not None:cmd+=['-f',str(page),'-l',str(page)]
    return subprocess.check_output(cmd+[str(c/f),'-'],text=True,stderr=subprocess.DEVNULL)
def asstr(e):return ' '.join(' '.join(e.itertext()).split())
def tags(s,*ts):
    for t in ts:assert t in s,t
def rnd(x):return float(f'{float(x):.12g}')
def xls(c,f,tab=None):
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='File contains an invalid specification')
        w=load_workbook(c/f,read_only=True,data_only=True)
        r=list((w[tab] if tab else w.active).values)
        w.close()
    return r
def jats(c,f):return E.parse(str(c/f))
def img(doc,xref):
    b=doc.extract_image(xref)
    return np.array(Image.open(BytesIO(b['image'])).convert('RGB'))
def shen(c):
    nm='path26.pdf';s=p(c,nm,4)+p(c,nm,5);t=' '.join(s.split())
    tags(t,'24例PCNS-DLBCL均表达','其中17例完整检测了CD10、BCL6','型共6例','非GCB型共11例')
    u=p(c,nm,6);tags(u,'“~”示患者健在','Treatment and prognosis of 26 cases of primary CNS lymphoma')
    cases=[];classif=Counter();outcome=Counter()
    for ln in u.splitlines():
        fields=re.split(r'\s{2,}',ln.strip())
        if not fields or not re.fullmatch(r'\d+',fields[0]):continue
        if len(fields)<5 or not re.match(r'DLBCL|PTCL-NOS|LYG',fields[1]):continue
        cases.append(int(fields[0]))
        g=fields[1].replace(' ','')
        classif[{'DLBCL，GCB':'GCB','DLBCL，非GCB':'non-GCB','DLBCL':'DLBCL_unsubtyped','PTCL-NOS':'PTCL-NOS','LYG':'LYG'}[g]]+=1
        fol=fields[-1]
        assert fol=='—' or re.fullmatch(r'\d+~?',fol),fol
        outcome['followup_not_recorded' if fol=='—' else 'alive' if fol.endswith('~') else 'death']+=1
    assert cases==list(range(1,27)),len(cases)
    assert classif=={'GCB':7,'non-GCB':10,'DLBCL_unsubtyped':7,'PTCL-NOS':1,'LYG':1},classif
    assert outcome=={'death':11,'alive':6,'followup_not_recorded':9}
    return dict(pathology_counts=dict(classif),followup_counts=dict(outcome),n_pathology=26,n_DLBCL=24,n_Hans_subtyped=17,
      body_pdf_page=5,table3_pdf_page=6,body_group_counts={'GCB':6,'non-GCB':11},
      minimum_label_changes_to_match_if_same_17=1)
def bh(x):
    a=np.asarray(x);n=len(a);q=np.zeros(n);r=np.argsort(a)
    q[r]=np.minimum(1,np.minimum.accumulate((a[r]*n/np.arange(1,n+1))[::-1])[::-1])
    return q
def ranks(p,s):
    p=p[:,:5]/p[:,:5].sum(1)[:,None];s=s[:,:5]/s[:,:5].sum(1)[:,None]
    z=mannwhitneyu(p,s,axis=0,method='exact',alternative='two-sided')
    return dict(n=[len(p),len(s)],B_cell_normalized_median_PCNSL=np.round(np.median(p,axis=0),10).tolist(),
      B_cell_normalized_median_sDLBCL=np.round(np.median(s,axis=0),10).tolist(),U=list(map(float,z.statistic)),
      two_sided_exact_P=list(map(rnd,z.pvalue)),BH_over_5=list(map(rnd,bh(z.pvalue))))
def cai(c):
    d=jats(c,'PMC13097095.1.xml');src=jats(c,'PMC10261103.1.xml')
    a=asstr(d.xpath('/article/front/article-meta/abstract')[0])
    tags(a,'171,322 cells from 31 patients')
    m=[' '.join(asstr(j).split()) for j in d.xpath('/article/body//p')];u=' '.join(m)
    tags(u,'14 PCNSL and 17 sDLBCL samples','9 PCNSL samples','70,934 malignant B cells and 34,321 normal B cells')
    assert d.xpath("//ref[@id='bib44']//pub-id[@pub-id-type='doi']")[0].text=='10.1038/s41421-023-00559-7'
    assert d.xpath("//ref[@id='bib45']//pub-id[@pub-id-type='doi']")[0].text=='10.1016/j.celrep.2022.110713'
    title=' '.join(asstr(n) for n in src.xpath('//sec[title="Single-cell landscape of PCNS DLBCL"]/p'))
    tags(title,'8 immunocompetent patients','two replicates for')
    rr=xls(c,'41421_2023_559_MOESM2_ESM.xlsx','S1B')
    cols=[x for x in rr if isinstance(x[0],str) and re.fullmatch(r'P\d+(?:-\d+)?',x[0]) and 'scRNA' in x[2]]
    base=lambda z:re.split(r'[-_]',str(z),1)[0]
    source=Counter(base(r[0]) for r in cols)
    assert len(cols)==9 and len(source)==8 and sorted(source.values())==[1]*7+[2]
    rep=next(k for k,v in source.items() if v==2)
    a=xls(c,'mmc2.xlsx');labels=[r[0] for r in a[1:]]
    assert a[0][:6]==('Sample','B0','B1','B2','B3','B4') and len(labels)==len(set(labels))==31
    x=np.array([r[1:] for r in a[1:]],int)
    maskS=np.array([str(n).startswith('DLBCL') for n in labels])
    maskG=np.array([base(n) in source for n in labels])
    maskD=np.array([base(n)==rep for n in labels]);maskH=~(maskG|maskS)
    assert (maskS.sum(),maskG.sum(),maskH.sum(),maskD.sum())==(17,9,5,2)
    mapped=Counter(base(n) for n,g in zip(labels,maskG) if g)
    assert mapped==source
    stats=xls(c,'mmc6.xlsx')
    bmods=[z for z in stats if z[0]=='Figure 2C']
    q=ranks(x[~maskS],x[maskS]);y=ranks(np.vstack([x[~maskS&~maskD],x[maskD].sum(0)]),x[maskS])
    z=ranks(x[maskH],x[maskS]);e=ranks(np.vstack([x[maskG&~maskD],x[maskD].sum(0)]),x[maskS])
    qs=[float(r[4]) for r in bmods]
    assert qs==[float(f'{v:.3g}') for v in q['two_sided_exact_P']],qs
    raw_adj=[r[5] for r in bmods]
    assert np.allclose(bh(qs),raw_adj,atol=1e-10)
    sf=[z for z in stats if z[0]=='Figure 4A']; P=np.array([float(j[4]) for j in sf]);Q=bh(P)
    written4=[float(j[5]) for j in sf]
    ft=dict(counts_by_input_type={
      'local_PCNSL':int(maskH.sum()),'public_PCNSL_rows':int(maskG.sum()),'public_PCNSL_people':len(source),
      'systemic_rows':int(maskS.sum()),'maximum_people_given_sources':len(source)+int(maskH.sum()+maskS.sum())},
      replicate_cell_total=int(x[maskD].sum()),all_annotated_cells_in_Table_S6=int(x.sum()),published_cell_total=171322,
      cell_difference=171322-int(x.sum()),B_cells_from_S6=int(x[:,:5].sum()),B_cells_published_malignant_plus_normal=70934+34321,
      published_and_reproduced_Fig2C_equals_at_3_significant_digits=qs,
      published_Fig2C_BH_column=list(map(float,raw_adj)),Fig2C_31_rows=q,Fig2C_merged_donor=y,
      sensitivity_5_local_only=z,sensitivity_8_public_only=e,
      Figure4A_multiple_testing_sensitivity=dict(n_family=len(sf),reported_p_equal_adjusted_count=int(np.sum(P==written4)),
       nominal_below_05=int(np.sum(P<.05)),BH_below_05=int(np.sum(Q<.05)),
       changed_significance_rows={sf[i][1]:[rnd(P[i]),rnd(Q[i])] for i in range(len(P)) if (P[i]<.05)!=(Q[i]<.05)}))
    assert ft['B_cells_from_S6']==ft['B_cells_published_malignant_plus_normal']
    return ft
def candidate_sheet(c,name):
    rows=xls(c,'41408_2025_1421_MOESM3_ESM.xlsx',name)
    assert rows[0][1:8]==('g1','g1_cases','g2','g2_cases','p_val','balance','ID')
    groups=defaultdict(dict);pp=defaultdict(list)
    for r in rows[1:]:
        if not r[7]:continue
        for g,n in [(r[1],r[2]),(r[3],r[4])]:
            assert g not in groups[r[7]] or groups[r[7]][g]==n
            groups[r[7]][g]=n
        pp[r[7]].append(float(r[5]))
    assert all(len(pp[k])==len(v)==3 for k,v in groups.items())
    return {k:dict(counts=v,pairwise_p=pp[k]) for k,v in groups.items()}
def hua(c,trans):
    d=jats(c,'PMC12783669.1.xml')
    s=' '.join(asstr(k) for k in d.xpath('/article/body//p'))
    tags(s,'yielding a total of 288 combinations','subgroup sample sizes greater than 8','seven candidate molecular subtype combinations','the WES data and OS data of 82 patients' if 'the WES data and OS data of 82 patients' in s else 'The WES data and OS data of 82 patients',
         '3-way P = 0. 0202','3-way P = 0. 0346','P = 0.0004','6,102, 41,548, and 73,440','518 mutated genes shared')
    ro=candidate_sheet(c,'Grp-Candis - ori (288x3)');sel=candidate_sheet(c,'Grp-Candis - selected');va=candidate_sheet(c,'Grp-Candis - valid')
    assert len(ro)==288 and len(sel)==len(va)==7 and set(va)==set(sel)
    mn=lambda z:min(z['counts'].values())
    minimum=sorted(mn(q) for q in sel.values());assert minimum==[6,6,7,7,9,9,12]
    filtered={}
    for n in (4,5,6,7,8,9):
        a={k for k,z in ro.items() if mn(z)>=n and max(z['pairwise_p'])<.05}
        filtered[str(n)]=dict(n_selections=len(a),equals_published_seven=a==set(sel))
    w=xls(c,'41408_2025_1421_MOESM2_ESM.xlsx')
    z={g:[r for r in w[1:] if r[5]==g+'_set'] for g in ['discovery','validation']}
    counts={g:dict(n=len(a),specimen=Counter(r[9] for r in a),paired_blood=Counter(r[10] for r in a),subtypes=Counter(r[2] for r in a)) for g,a in z.items()}
    assert counts['discovery']['subtypes']=={'BMI':16,'E3':9,'UC':33} and counts['validation']['subtypes']=={'BMI':10,'E3':18,'UC':54}
    v=trans['hua_fig5a_cells'];keys=('BMI','E3','UC')
    marginal={k:sum(n for v0,n in v.items() if k in v0.split('+')) for k in keys}
    u=sum(v.values());assert marginal=={'BMI':618,'E3':893,'UC':901}
    pf=fitz.open(str(c/'hua140-native.pdf'));r=pf[12].get_image_rects(393)
    assert len(r)==1 and img(pf,393).shape[:2]==(2500,1791)
    return dict(training_partition=counts,examined_candidates=len(ro),selected_candidates=len(sel),selected_candidate_min_group_sizes=minimum,
      number_of_selected_candidates_meeting_printed_strictly_greater_than_8=sum(n>8 for n in minimum),
      retrospective_filter_using_all_3_pairwise_nominal_p_lt_05=filtered,
      selected_in_82_validation_reported_p=[.0202,.0346],selected_p_simple_Bonferroni_sensitivity=.0202*7,
      separate_36_patient_validation_reported_global_OS_P=.0004,
      Fig5A_label_totals=marginal,Fig5A_disjoint_regions=v,Fig5A_union=u,Fig5A_all_intersection=v['BMI+E3+UC'],
      Fig5_main_Xref=393,Fig5_main_physical_page=13,Fig5_main_wh=[1791,2500],
      prose_mutated_gene_counts={'BMI':6102,'E3':41548,'UC':73440,'all_three_intersection':518})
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
    cv.setNumThreads(1);cv.setRNGSeed(0)
    a=fitz.open(str(c/'path26.pdf'));b=fitz.open(str(c/'PMC7342624.1.pdf'))
    refs=(8,10,12,14,18,20,24,22)
    m={}
    for i,r in enumerate(refs,1):
        f=a[3+(i>4)]
        assert len(f.get_image_rects(r))==1
        t=img(a,r);assert t.shape[:2]==(578,768)
        H,W=t.shape[:2];m[f'Shen_Fig{i}']=t[H*6//100:H*94//100,W*6//100:W*94//100]
    assert len(b[1].get_image_rects(3))==1
    t=img(b,3);assert t.shape[:2]==(1019,886)
    boxes={'Tianjin_1A2':(30,370,400,630),'Tianjin_1B2':(480,370,850,630),
           'Tianjin_1A3':(30,700,400,970),'Tianjin_1B3':(480,700,850,970)}
    for k,(x,y,X,Y) in boxes.items():m[k]=t[y:Y,x:X]
    def cached(x):
        g=prep(x);return (g,kp(g))
    def row(a,b):
        g,gc=a;h,hc=b;score=compare(g,h,gc,hc)
        rr=prep(cv.cvtColor(g,cv.COLOR_GRAY2RGB),True)
        flip=compare(rr,h,kp(rr),hc)
        return max([dict(orientation=z,ratio_test_pairs=r[0],RANSAC_inliers=r[1],residual_corr=r[2],affine=r[3]) 
                    for z,r in [('original',score),('horizontal_flip',flip)]],
                   key=lambda x:(x['RANSAC_inliers'],x['residual_corr'] if x['residual_corr'] is not None else -1))
    x={k:cached(v) for k,v in m.items()}
    ss=[dict(A=A,B=B,**row(x[A],x[B])) for A,B in combinations(x,2)]
    positive=[]
    for A in ('Shen_Fig3','Shen_Fig6','Tianjin_1A2','Tianjin_1B3'):
        t=m[A];H,W=t.shape[:2]
        T=t[H//18:9*H//10,W//12:9*W//10][:,::-1,:]
        T=cv.resize(T,None,fx=.84,fy=.84,interpolation=cv.INTER_AREA)
        _,buf=cv.imencode('.jpg',T,[cv.IMWRITE_JPEG_QUALITY,77])
        T=cv.imdecode(buf,cv.IMREAD_COLOR)
        positive.append(dict(A=A,B='synthetic_same_panel_crop_mirror_rescale_JPEG',**row(x[A],cached(T))))
    pass_rule=lambda x:x['RANSAC_inliers']>=14 and (x['residual_corr'] or 0)>=.59
    assert all(map(pass_rule,positive)),positive
    nn=sum(z['A'].split('_')[0]!=z['B'].split('_')[0] for z in ss)
    return dict(panels=len(m),all_pairs=len(ss),cross_article_pairs=nn,
      rows_meeting_gate=[z for z in ss if pass_rule(z)],positive_controls=positive,
      all_pairs_sorted_by_inliers=sorted(ss,key=lambda x:-x['RANSAC_inliers']),image_PDF_object_Shen=list(refs),
      independent_montage_windows_Tianjin=boxes,decision_rule={'min_inliers':14,'min_residual_r':.59})
def pull_file(record,path,offline):
    a=path/record['name']
    if not a.exists() and not offline:
        path.mkdir(parents=True,exist_ok=True)
        r=Request(record['download'],headers={'User-Agent':'Mozilla/5.0'})
        with urlopen(r,timeout=180) as f:data=f.read()
        assert sha256(data).hexdigest()==record['sha256'],record['name']
        a.write_bytes(data)
    b=a.read_bytes()
    assert len(b)==record['bytes'] and sha256(b).hexdigest()==record['sha256'],str(a)
def main():
    ag=argparse.ArgumentParser(__doc__);ag.add_argument('--cache',type=Path,default=HOME/'cache')
    ag.add_argument('--output',type=Path);ag.add_argument('--offline',action='store_true')
    a=ag.parse_args();m=json.loads((HOME/'sources.json').read_text())
    for r in m['native_files']:pull_file(r,a.cache,a.offline)
    sup=' '.join(p(a.cache,'41408_2025_1421_MOESM1_ESM.pdf',26).split())
    tags(sup,'Figure S15. Mutation profiles','Variant classification, type, and single-nucleotide variation (SNV)')
    d=dict(shen_consecutive_pathology=shen(a.cache),cai_sample_and_cell_counts=cai(a.cache),
       li_fudan_classifier_and_variant_counts=hua(a.cache,m['transcriptions']),
       image_screen=microscopy(a.cache))
    o=json.dumps(d,ensure_ascii=False,sort_keys=True,indent=2)+'\n'
    if a.output:a.output.write_text(o)
    else:print(o,end='')
if __name__=='__main__':main()
