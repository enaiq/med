#!/usr/bin/env python3
"""Audit published aggregate variables and original rendered elements. No person-level output."""
from argparse import ArgumentParser
from collections import Counter
from csv import DictReader
from hashlib import sha256
from itertools import combinations
from math import erfc, log, sqrt
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
import io, json, re

import cv2
import fitz
import numpy as np
from PIL import Image, ImageEnhance
from html import unescape

def compact(s):
    return re.sub(r'\s+', ' ', s).strip()

def xml(p,n):
    return ET.parse(p/(n+'.xml')).getroot()

def txt(e):
    return compact(' '.join(e.itertext())) if e is not None else ''

def rows(r,n):
    table=r.find(f'.//table-wrap[@id="{n}"]')
    assert table is not None, n
    return [[txt(cell) for cell in tr if cell.tag in ('th','td')] for tr in table.findall('.//tr')]

def entry(t,key):
    return next(x for x in t if x and x[0].startswith(key))

def part(s,*needles):
    clean=compact(s)
    for x in needles:
        assert x in clean, x

def page(p,n,i):
    with fitz.open(p/(n+'.pdf')) as pdf:
        return compact(pdf[i-1].get_text(sort=True))

def frow(r,n,key,num=1):
    return int(re.match(r'\d+',entry(rows(r,n),key)[num]).group())

def perc(a,b):
    return round(100*a/b,4)

def photo(d,xref):
    return Image.open(io.BytesIO(d.extract_image(xref)['image'])).convert('RGB')

def one_image_version(p,name):
    with fitz.open(p/(name+'.pdf')) as d:
        pg=d[6]
        painted=next(x for x in pg.get_image_info(xrefs=True) if x['xref']==28)
        v=photo(d,28)
        assert v.size==(1826,790), v.size
        assert 80 < painted['bbox'][1] < 160, painted
        part(pg.get_text(),'Median OS (mo)','27.4','Cumulative survival','Months')
        return v,{'pdf_xref':28,'pdf_page':7,'pdf_rect_pt':[round(x,2) for x in painted['bbox']],
                   'rgb_pixels_sha256':sha256(v.tobytes()).hexdigest()}

def sun(p):
    q=xml(p,'shijitan21')
    a=txt(q.find('./front/article-meta/abstract'))
    body=txt(q.find('./body'))
    part(a,'73 cases (57.3%)','HR): 1.798','P=0.018','HR: 1.263','P=0.002',
         'HR: 1.984','P=0.024','HR: 2.161','P=0.049')
    part(body,'66 (57.3%)','90.3%, 71%, and 50.2%','90.3% (112/124), 71% (88/124), and 50.2% (72/124)',
         'median OS was 27.4 months','(69.1 vs. 19.1 months')
    part(page(p,'shijitan21',3),'66 (57.3%)')
    part(page(p,'shijitan21',4),'90.3%, 71%, and 50.2%')
    part(page(p,'shijitan21',5),'50.2% (72/124)')
    part(page(p,'shijitan21',7),'27.4','43.0','65.8','15.3')
    part(page(p,'shijitan21',8),'73 (57.3)','38.0','65.8','15.3')
    part(page(p,'shijitan21',9),'1.972','1.997','3.067')
    v,v1=one_image_version(p,'shijitan21')
    w,v2=one_image_version(p,'shijitan-pub')
    assert v1['rgb_pixels_sha256']==v2['rgb_pixels_sha256'] and v.tobytes()==w.tobytes()
    b=np.asarray(v).astype('int16')
    blu=(b[:,:,2]-b[:,:,0]>38)&(b[:,:,2]-b[:,:,1]>30)
    y0,y1=688.5,39.0
    points={}
    for t,x in ((12,169),(24,232),(27.4,250),(36,295),(60,421)):
        sample=np.where(blu[:535,x])[0]
        assert len(sample)
        y=float(np.median(sample))
        points[str(t)]={'x_native':x,'blue_y_median':y,'survival_approx_pct':round(100*(y0-y)/(y0-y1),3)}
    r=rows(q,'t3')
    bodyvals=[(1.798,.018),(1.263,.002),(1.984,.024),(2.161,.049)]
    paired={}
    for term,bv in zip(('Age','Tumor site','Necrosis','Recurrence'),bodyvals):
        line=entry(r,term)
        h=float(line[1]); L,U=map(float,line[2].split('–')); pv=float(line[3].strip('*'))
        paired[term]={'prose_HR_P':list(bv),'table3_HR_CI_P':[h,[L,U],pv],
            'table_log_Wald_P_from_CI':round(erfc(abs(log(h))*1.96/sqrt(2)/((log(U)-log(L))/2)),7)}
    return {'original_n':124,'abstract_results_table_DDL_n':[73,66,frow(q,'t1','DDL')],
     'corresponding_percent_if_denominator_124':[perc(x,124) for x in (73,66)],
     'reported_OS_pct_12_36_60':[90.3,71,50.2],'discussion_OS_numerator':[112,88,72],
     'discussion_ratios_pct':[perc(x,124) for x in (112,88,72)],
     'figure3A':{'NLM':v1,'publisher':v2,'axis_calibration_native_y_at_0_1':[y0,y1],'point_samples_mo':points,
        'printed_median_months':27.4,'figure3D_age_low_median_mo':43.0},
     'table2_age_low_median_months':float(entry(rows(q,'t2'),'<56')[2]),
     'no_necrosis_vs_necrosis_median_text_months':[69.1,19.1],
     'no_necrosis_vs_necrosis_median_table_and_figB_months':[65.8,15.3],
     'multivariate_row_pairs':paired}

def pla(p):
    q=xml(p,'pla15')
    a=txt(q.find('./front/article-meta/abstract'))
    t=txt(q.find('./body'))
    part(a,'R1 or R2','96.7% (59/61)')
    part(t,'61 patients in the R1 and R2 resection groups, 59 patients')
    part(page(p,'pla15',1),'96.7% (59/61)')
    part(page(p,'pla15',3),'59 patients had a local recurrence')
    r=[frow(q,'T2',z) for z in ('R0 resection','R1 resection','R2 resection')]
    assert sum(r)==71
    return {'cohort_n':71,'R0_R1_R2':r,'R1_R2_total':sum(r[1:]),
      'abstract_R1_R2_total_and_local_recurrences':[61,59],
      'numerically_matching_other_pair_R0_R1':sum(r[:2]),'reported_59_over_61_recomputed_pct':perc(59,61),
      'events_above_printed_R1_R2_total_if_same_labels':59-sum(r[1:])}

def zhuang(p):
    cn=unescape((p/'zhongshan-cn-index.html').read_text())
    part(cn,'10.3760/cma.j.cn113855-20210401-00212','during Jul 2014 and Jun 2020','A total of 271 patients were included, and 127 (46.9%) were recurred','61.4%, 40.3%, and 30.9%')
    root=xml(p,'peking23')
    s=txt(root.find('./body'))
    part(s,'from August 2009 to December 2020','A total of 261 patients')
    t=rows(root,'T1'); t2=rows(root,'T2')
    symptoms=t.index(['Symptoms','','']);st=t[symptoms+1:symptoms+3]
    labels=['Laparoscopic surgery','Open surgery']
    sx,sy=[int(entry(t,l)[1]) for l in labels]
    split_open=[int(re.match(r'\d+',val).group()) for val in entry(t2,'Open surgery')[1:3]]
    dd=[int(entry(t,g)[1]) for g in ('WDLPS','DDLPS')]
    age=entry(rows(root,'T3'),'Age (continuous)')[1]
    gr=entry(rows(root,'T4'),'Grade 3 vs. Grade 1')[3]
    assert age=='1.071 (0.998–1.036)' and gr=='2.926 (0.947–3.915)',(age,gr)
    part(page(p,'peking23',5),'1.071 (0.998–1.036)')
    part(page(p,'peking23',7),'2.926 (0.947–3.915)')
    c=xml(p,'zhuang-cmar')
    f=xml(p,'zhuang-front')
    cc=txt(c.find('./body')); ff=txt(f.find('./body'))
    part(cc,'between August 2011 and December 2020','447 consecutively','complete surgical resection (R0 or R1)','internally validated on the test set')
    part(ff,'September 2009 and July 2021','no previous surgical resection','complete follow-up data')
    i=frow(c,'t0001','Primary')
    j=frow(c,'t0001','Recurrence')
    pfs_tab=rows(f,'T3')
    item=pfs_tab.index(['Complete resection','',''])
    complete=int(pfs_tab[item+1][1]); incomplete=int(pfs_tab[item+2][1])
    bodyh=txt(f.find('./body'))
    biopsy=rows(f,'T2')[2:6]
    diag=sum(int(z[k+1]) for k,z in enumerate(biopsy))
    part(bodyh,'concordant only in 44%')
    labels=rows(f,'T1')
    tumors=[int(entry(labels,a)[1]) for a in ['Well-differentiated (WDLPS)','Dedifferentiated (DDLPS)']]
    return {'Chinese_General_Surgery_271':{'postoperative_relapses':127,'n':271,'interval':'2014-07 to 2020-06'},'JCTR_261':{'symptoms_table1':st, 'table2_group_sizes':[116,145],'open_table1':sy,'laparoscopic_table1':sx,
                        'open_table2':split_open,'WD_DD':dd,'age_HR_CI':age,'age_log_interval_geometric_midpoint':round(sqrt(.998*1.036),6),
                        'DFS_grade3_adjusted_HR_CI':gr,'DFS_grade3_interval_geometric_midpoint':round(sqrt(.947*3.915),6)},
            'CMAR_447':{'primary_recurrent':[i,j],'training_test':[313,134],'interval':'2011-08 to 2020-12'},
            'Frontiers_211':{'primary_complete_incomplete':[complete,incomplete],'interval':'2009-09 to 2021-07','WD_DD':tumors,
                             'paired_biopsy_and_pathology_matching_histology':diag,'paired_biopsy_n':36,'concordance_pct':perc(diag,36)},
            'difference_primary_complete_resections_across_reported_cohort_aggregates':complete-i,
            'WD_DD_difference_Frontiers_minus_JCTR':sum(tumors)-sum(dd)}

def wang(p):
    q=xml(p,'peking24')
    s=txt(q.find('./body'))
    part(s,'48 tumor samples (19 WDLPS and 29 DDLPS)','The only significant determinants of OS')
    part(s,'preoperative status (initial treatment or recurrence), surgical margin (R0/R1 or R2), FNCLCC grade')
    part(s,'under the BioProject ID: PRJNA1053633.')
    t2=rows(q,'Tab2');t3=rows(q,'Tab3')
    z2=entry(t2,'Recurrent vs. Primary');z3=entry(t3,'Recurrent vs. Primary')
    assert z2[1:]==['1.928','1.101–3.376','','','',''] and z3[4:6]==['1.962','1.013–3.801'],(z2,z3)
    net=list(DictReader((p/'wang-ena.tsv').read_text().splitlines(),delimiter='\t'))
    ncbi=list(DictReader((p/'wang-runs.csv').read_text().splitlines()))
    assert {r['run_accession'] for r in net}=={r['Run'] for r in ncbi}
    assert all(r['study_accession']=='PRJNA1053633' and r['library_layout']=='PAIRED' for r in net)
    groups=Counter(re.match(r'(WDLPS|DDLPS)-\d+\Z',r['LibraryName']).group(1) for r in ncbi)
    assert len(net)==48 and groups=={'WDLPS':19,'DDLPS':29}
    return {'cohort_blood':128,'paper_tissue_RNA_n':48,'ENA_runs':len(net),
            'registry_unique_sample_and_experiment':[len({r[k] for r in net}) for k in ('sample_accession','experiment_accession')],
            'NCBI_BioSample_group_aggregates':dict(sorted(groups.items())),
            'OS_table2_recurrent_vs_primary_univariate':{'HR_CI':[1.928,1.101,3.376],'P':.022},
            'OS_table2_recurrent_vs_primary_adjusted_cells_populated':False,
            'RFS_table3_recurrent_vs_primary_adjusted':{'HR_CI':[1.962,1.013,3.801],'P':.046}}

FULL={
    ('shijitan21',22):(1, (0,630,1260,1880),(0,420,840,1260)),
    ('regions24',110):(1, (201,494,784,1073,1363,1653),(85,297,518)),
    ('varieties25',112):(1,(0,500,1000),(0,250,500,750,1000)),
}
def images(path):
    selected={}
    for (paper,xref),(on,x,y) in FULL.items():
        with fitz.open(path/(paper+'.pdf')) as f: im=Image.open(io.BytesIO(f.extract_image(xref)['image'])).convert('RGB')
        for iy,(s,t) in enumerate(zip(y,y[1:])):
            for ix,(u,v) in enumerate(zip(x,x[1:])):
                # Edges, labels, rulers omitted. Inner 73% of the vertical dimension.
                x0=u+int((v-u)*.09); x1=v-int((v-u)*.09)
                y0=s+int((t-s)*.12); y1=t-int((t-s)*.15)
                selected[f'{paper}/{xref}/{iy+1}.{ix+1}']=im.crop((x0,y0,x1,y1))
    return selected
def screener(path):
    allp=images(path)
    org=next(iter(allp.values()))
    ctrl=org.crop((31,14,org.width-12,org.height-18)).rotate(-6,resample=Image.Resampling.BICUBIC,expand=True)
    ctrl=ImageEnhance.Brightness(ctrl).enhance(.82)
    allp['control']=ctrl
    def get(im):
        a=np.asarray(im.convert('L'))
        # Normalize the smaller field dimension for consistent ratio test.
        h,w=a.shape
        a=cv2.resize(a,(round(w*240/min(h,w)),round(h*240/min(h,w))),interpolation=cv2.INTER_AREA)
        a=cv2.createCLAHE(2.,(8,8)).apply(a)
        return cv2.SIFT_create(nfeatures=430).detectAndCompute(a,None)
    S={k:get(v) for k,v in allp.items()}
    matcher=cv2.BFMatcher(cv2.NORM_L2)
    def same(a,b):
        p,x=S[a];q,y=S[b]
        if x is None or y is None or len(x)<3 or len(y)<3:return 0
        good=[(m.queryIdx,m.trainIdx) for m,n in matcher.knnMatch(x,y,k=2) if m.distance<.72*n.distance]
        back={(m.trainIdx,m.queryIdx) for m,n in matcher.knnMatch(y,x,k=2) if m.distance<.72*n.distance}
        pp=[(i,j) for i,j in good if (i,j) in back]
        if len(pp)<3:return 0
        P=np.float32([p[i].pt for i,j in pp]); Q=np.float32([q[j].pt for i,j in pp]);cv2.setRNGSeed(877)
        M,mask=cv2.estimateAffinePartial2D(P,Q,method=cv2.RANSAC,ransacReprojThreshold=2.5,maxIters=2000,confidence=.99,refineIters=10)
        if M is None:return 0
        return int(mask.sum())
    stats=[(same(a,b),a,b) for a,b in combinations(list(allp)[:-1],2)]
    stats.sort(reverse=True)
    positive=same(next(iter(allp)),'control')
    return {'fields':len(allp)-1,'tested_pairs':len(stats),'max_inliers_distinct':stats[0][0],'threshold_inliers':12,'passing_pairs':[list(q) for q in stats if q[0]>=12], 'same_crop_control_inliers':positive}

def get(p,offline):
    p.mkdir(parents=True,exist_ok=True)
    data=json.loads(Path(__file__).with_name('sources.json').read_text())
    for a in data['sources']:
        dest=p/a['file']
        if not dest.exists():
            if offline:
                raise FileNotFoundError(dest)
            e=urlopen(Request(a['url'],headers={'User-Agent':'Mozilla/5.0 research integrity verification'}),timeout=45)
            b=e.read()
            if sha256(b).hexdigest()!=a['sha256']:
                raise RuntimeError('Version changed: '+a['file'])
            dest.write_bytes(b)
        assert sha256(dest.read_bytes()).hexdigest()==a['sha256'],dest

def main():
    P=ArgumentParser(description=__doc__)
    P.add_argument('--cache',default='cache',type=Path)
    P.add_argument('--out',default='recomputed.json',type=Path)
    P.add_argument('--offline',action='store_true')
    args=P.parse_args()
    p=args.cache
    get(p,args.offline)
    cv2.setNumThreads(1)
    result={'shijitan_124':sun(p),'PLA_71':pla(p),'zhongshan_lineage':zhuang(p),'beijing_wang_tissue_48':wang(p),
            'limited_pathology_panel_registration':screener(p)}
    args.out.write_text(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2)+'\n')

if __name__=='__main__':
    main()
