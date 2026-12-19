#!/usr/bin/env python3
"""Audit published central neurocytoma figures, text and public array metadata."""
import argparse
from collections import Counter
from hashlib import sha256
from io import BytesIO
from itertools import combinations
import csv
import gzip
import json
import math
from pathlib import Path
import re
import subprocess
from urllib.request import urlopen,Request
import cv2 as cv
import fitz
from lxml import etree as E
import numpy as np
from PIL import Image
from scipy.stats import rankdata

ROOT=Path(__file__).resolve().parent
def text(e):return ' '.join(' '.join(e.itertext()).split())
def section(d,k):return text(d.xpath('//sec[@id=$i]',i=k)[0])
def cap(d,k):return text(d.xpath('//fig[@id=$i]/caption',i=k)[0])
def tags(x,*ss):
    for z in ss:
      assert z in x,z
def jats(c,f):return E.parse(str(c/f))
def image(d,ref):
    q=d.extract_image(ref)
    assert q and q['image']
    return np.array(Image.open(BytesIO(q['image'])).convert('RGB'))
def displays(d,p,ref):
    rect=d[p-1].get_image_rects(ref)
    assert len(rect)==1
    return [round(float(v),4) for v in tuple(rect[0])]
def pdf_lines(c,f,p):
    return subprocess.check_output(['pdftotext','-f',str(p),'-l',str(p),'-layout',str(c/f),'-'],text=True)
def soft(c):
    with gzip.open(c/'gcc-matrix.gz','rt') as f: rr=list(csv.reader(f,delimiter='\t'))
    get=lambda k:[r[1:] for r in rr if r and r[0]==k]
    src=get('!Sample_source_name_ch1')[0]
    aliases={'Tumor tissue, neurocytoma':'CN','Tumor tissue, pineocytoma':'PC','Tumor tissue, pineoblastoma':'PB','Brain tissue from healthy donor':'Normal brain'}
    groups=Counter(aliases[x] for x in src)
    assert dict(groups)=={'CN':5,'PC':2,'PB':2,'Normal brain':1}
    assert get('!Series_platform_id')==[['GPL2895']]
    assert set(get('!Sample_platform_id')[0])=={'GPL2895'}
    assert get('!Series_pubmed_id')==[['22816789']]
    tags(get('!Series_overall_design')[0][0],'Tumor tissues of 5 CNs, 2 PCs','2 PBs')
    tags(get('!Sample_data_processing')[0][0],'CodeLink','normalized hybridization signal')
    chars=get('!Sample_characteristics_ch1')
    labels=Counter(x for row in chars for x in row if x.lower().startswith('tissue:'))
    assert set(labels)=={'tissue: neurocytoma','tissue: pineocytoma','tissue: pineoblastoma','tissue: normal brain'}
    assert not any(re.search(r'\b(?:typical|atypical)\b',x,re.I) for row in chars for x in row)
    a=rr.index(['!series_matrix_table_begin'])+2;b=rr.index(['!series_matrix_table_end'])
    m=np.array([[float(v) if v else np.nan for v in r[1:]] for r in rr[a:b]])
    assert tuple(m.shape)==(54359,10)
    ranks=[];exact=0
    for i,j in combinations([i for i,v in enumerate(src) if aliases[v]=='CN'],2):
      use=np.isfinite(m[:,i])&np.isfinite(m[:,j]);x=m[use,i];y=m[use,j]
      ranks.append(float(np.corrcoef(rankdata(x),rankdata(y))[0,1]))
      exact+=int(np.array_equal(m[:,i],m[:,j],equal_nan=True))
    return dict(platform='GPL2895 CodeLink Whole Genome Bioarray',source_pubmed=22816789,array_counts=dict(groups),matrix_shape=list(m.shape),
      finite_cells=int(np.isfinite(m).sum()),pathology_subtype_labels_count=0,CN_column_pair_exact_duplicates=exact,
      CN_column_pair_count=len(ranks),CN_pairwise_spearman_range=np.round([min(ranks),max(ranks)],7).tolist())
def sun(c,s):
    pfit=c/'PMC11283444.1.pdf'
    p=fitz.open(str(pfit))
    tags(section(s,'Sec3'),'61 patients','April 2009 to August 2019')
    tags(section(s,'Sec4'),'atypical CN group (50 cases)','typical CN group (11 cases)')
    tags(section(s,'Sec5'),'Two tumor tissues from 50 primary atypical CNs')
    tags(section(s,'Sec6'),'GTEx Caudate RNAseq','central neurocytoma RNA reads count data selected as case','GSE35499','GEO2R')
    tags(section(s,'Sec14'),'4022 up-regulated genes and 6074 down-regulated genes','58 up-regulated genes','38 target genes')
    tags(cap(s,'Fig5'),'Two datasets result of typical central neurocytoma','GSE35499','38 genes')
    tags(section(s,'Sec10'),'vascular proliferation (4.00%, Fig.','necrosis (18.00%, Fig.')
    refs=[(text(e.getparent()),e.get('rid')) for e in s.xpath("//sec[@id='Sec10']/p/xref[@ref-type='fig']")]
    assert [q for _,q in refs][:3]==['Fig1','Fig2','Fig3'],refs
    tags(cap(s,'Fig2'),'large necrotic areas');tags(cap(s,'Fig3'),'Vascular proliferation')
    tags(section(s,'Sec12'),'5-year PFS rate among patients in the CR group','90.00% ± 9.49% vs. 50.00 ± 35.36%','two patients (28.57%, 2/7)')
    tags(cap(s,'Fig4'),'complete resection group who did not receive radiotherapy','incomplete resection group who received radiotherapy')
    coords={str(i):displays(p,5,z) for i,z in [(1,90),(2,88),(3,89)]}
    coords['4']=displays(p,6,109);coords['5']=displays(p,9,153)
    tags(pdf_lines(c,'PMC11283444.1.pdf',9),'Two datasets result of typical central neurocytoma')
    return dict(clinical_group_counts={'atypical':50,'typical':11},local_source_label='primary atypical CN',baseline='GTEx caudate',
      figure_5a_display_label='typical CN',figure_5_counts={'local_up':4022,'local_down':6074,'external_up':58,'external_down':302,'intersection_of_up':38},
      figure_reference_swap={'number_2':{'text':'vascular proliferation','caption':'large necrotic areas'},'number_3':{'text':'necrosis','caption':'vascular proliferation'}},
      figure_page_pdf_points=coords,figure_4c_text_PFS_percent={'CR_without_RT':90.,'IR_with_RT':50.})
def liu(c):
    fname='liu13-original.pdf'
    a=' '.join(pdf_lines(c,fname,1).split())
    b=' '.join(pdf_lines(c,fname,2).split())
    d=' '.join(pdf_lines(c,fname,5).split())
    tags(a,'13例中枢神经细胞瘤','术 后联合放射治疗，化学药物治疗效果有待进一步研究。') if '术 后联合' in a else tags(a,'13例中枢神经细胞瘤','化学药物治疗效果有待进一步研究')
    tags(b,'post-operative combined radiotherapy and chemotherapy can reduce the recurrence rate')
    tags(d,'13例患者术后均未行化学药物治','疗，1例')
    rows=[z for z in pdf_lines(c,fname,2).splitlines() if re.match(r'^\s*例\d+\s',z)]
    assert len(rows)==13
    r=Counter(('STR' if '次全切' in z else 'GTR', 'RT' if '放射治疗' in z else 'no_RT') for z in rows)
    assert r=={('GTR','no_RT'):7,('GTR','RT'):2,('STR','RT'):4}
    assert sum('肿瘤复' in z for z in rows)==1
    return dict(n=13,site='ventricular',postop_chemo=0,postop_rt=6,recurrences=1,
      series_table_1={':'.join(k):v for k,v in sorted(r.items())},
      english_summary='reduced recurrence asserted for combined postoperative RT and chemotherapy',
      chinese_summary='postoperative RT and chemotherapy benefit stated as requiring further study')
def xiangya(c,x):
    tags(section(x,'s3_1'),'32 received IMRT','4 received conventional 3D conformal','2 received HT','only 2 patients received HT treatment','Figure 1 shows the dose distributions of patients who were treated with HT')
    tags(cap(x,'f1'),'a CN patient treated with IMRT','HT, Helical tomotherapy')
    s=' '.join(pdf_lines(c,'xiangya-pub.pdf',5).split()).replace('ﬁ','fi')
    tags(s,'Dose distribution in a CN patient treated with IMRT')
    d=fitz.open(str(c/'xiangya-pub.pdf'))
    tags(section(x,'s3_3'),'median survival time was 124.43 months','83.03 months')
    tags(cap(x,'f2'),'effects of removal degree on OS and PFS in all patients (C, D)')
    return dict(panel='Fig 1 A-D',caption='one IMRT patient, multiple views',
      results_text='HT patients, 2 in study',modality_counts={'IMRT':32,'3DCRT':4,'HT':2,'SRS':1},
      pdf_page=5,pdf_image_ref=83,pdf_image_rectangle=displays(d,5,83),native_image_wh=list(image(d,83).shape[:2][::-1]))
def cite(c):
    q=jats(c,'PMC4236432.1.xml');y=jats(c,'PMC12313656.1.xml')
    s=section(q,'Sec9')
    tags(s,'96.4% and 100% respectively after STR + RT')
    g=[tr for tr in y.xpath("//table-wrap[@id='T2']//tr") if '15–129' in text(tr)]
    assert len(g)==1
    tags(text(g[0]),'Chen et al.','GTR + RT: 95%','STR + RT: 96%')
    b=g[0].xpath(".//xref[@ref-type='bibr']")[0].get('rid')
    tags(text(y.xpath("//ref[@id=$x]",x=b)[0]),'10.1186/s13014-014-0242-2')
    return dict(source='10.1186/s13014-014-0242-2',citing='10.3389/fsurg.2025.1534566',original_STR_RT_5y={'OS':96.4,'PFS':100},
        original_and_cited_GTR_RT_5y_PFS=95,citing_table_2_STR_RT_5y_PFS=96)
def color(a,k):
    r,g,b=a.astype('int16').transpose(2,0,1)
    if k=='r':return (r>102)&(g<164)&(r>g+70)&(r>b+70)
    if k=='g':return (g>100)&(g>r+32)&(g>b+44)
    if k=='y':return (r>158)&(g>128)&(b+75<g)&(abs(r-g)<125)
    if k=='b':return (b>100)&(b>r+45)&(b>g+35)
    if k=='teal':return (g>100)&(g>r+57)&(b>r+47)
    raise ValueError(k)
def mode_y(mask,x,yr):
    n=mask[yr[0]:yr[1],x-3:x+4].sum(1)
    assert n.max()>=4
    return int(yr[0]+np.argmax(n))
def step_x(mask,xy):
    x,y,w,h=xy;n=mask[y:h,x:w].sum(0)
    assert n.max()>=5
    return round(float(np.mean(np.flatnonzero(n>=.8*n.max())+x)),3)
def chart(c,s,h):
    a=image(fitz.open(str(c/'PMC11283444.1.pdf')),109)
    b=image(fitz.open(str(c/'han2020.pdf')),149)
    xie=image(fitz.open(str(c/'xiangya-pub.pdf')),101)
    assert tuple(a.shape)==(1429,2032,3) and tuple(b.shape)==(2550,2343,3)
    tags(section(h,'s2'),'From June 2008 to August 2019','Sanbo Brain Hospital')
    tags(section(h,'s3'),'data from 67 patients','55 patients')
    tags(cap(h,'F2'),'PFS between the CR-unRT and the IR-RT')
    return dict(xie_img_size=list(xie.shape),sun_a=a,han_b=b,xie=xie)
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
def screen(c):
    cv.setNumThreads(1);cv.setRNGSeed(271924)
    panels={}
    def add(fname,page,ref,key,box=None):
      d=fitz.open(str(c/fname));a=image(d,ref);h,w=a.shape[:2]
      if box is None:
        dx,dy=round(.06*w),round(.06*h)
        box=(dx,dy,w-dx,h-dy)
      x,y,u,v=box
      assert 0<=x<u<=w and 0<=y<v<=h
      panels[key]=(a[y:v,x:u],dict(file=fname,page=page,ref=ref,xyxy=list(box),group=key.split('-')[0]))
    for f,p,j in [(2,3,10),(3,3,12),(4,4,16),(5,4,18),(6,4,20),(7,4,22)]:
      add('liu13-original.pdf',p,j,f'Liu-F{f}')
    for f,j in [(1,90),(2,88),(3,89)]:add('PMC11283444.1.pdf',5,j,f'Sun-F{f}')
    for key,(x,y,u,v) in zip('ABCDEF',[(0,0,1510,780),(1555,0,3071,780),(0,817,1510,1600),(1555,817,3071,1600),(0,1639,1510,2421),(1555,1639,3071,2421)]):
      add('xiangya-pub.pdf',9,171,f'Xie-F4{key}',(x+60,y+75,u-56,v-61))
    a={};f={}
    for k,(x,_) in panels.items():
      for mir in (False,True):
        a[k,mir]=prep(x,mir);f[k,mir]=kp(a[k,mir])
    cmp=lambda u,v,m:compare(a[u,False],a[v,m],f[u,False],f[v,m])
    z=[]
    for u,v in combinations(panels,2):
      for m in (False,True):z.append((u,v,m,*cmp(u,v,m)))
    controls={}
    for k in ('Liu-F2','Liu-F5','Sun-F2','Xie-F4B'):
      im=panels[k][0];h,w=im.shape[:2]
      p=BytesIO();Image.fromarray(im[h//12:h-h//13,w//11:w-w//16][:,::-1]).save(p,format='JPEG',quality=77)
      b=prep(np.array(Image.open(BytesIO(p.getvalue())).convert('RGB')),True)
      controls[k]=compare(a[k,False],b,f[k,False],kp(b))
    cross=[r for r in z if panels[r[0]][1]['group']!=panels[r[1]][1]['group']]
    ze=sorted(z,key=lambda r:(-r[4],-(r[5] or 0),r[0],r[1],r[2]))
    distinct=[q for q in z if q[4]>=14 and (q[5] or 0)>=.59]
    context=[q for q in z if q[:2]==('Xie-F4A','Xie-F4B')]
    return dict(panel_n=len(panels),pairs=len(z)//2,transforms_tested=len(z),cross_paper_orientations=len(cross),coordinate_catalog={k:q[1] for k,q in panels.items()},
      known_crop_mirror_jpeg_controls=controls,maximum_cross_paper_inliers=max(q[4] for q in cross),top_geometry=ze[:8],
      cross_paper_hits=[r for r in distinct if r in cross],within_paper_hits=[r for r in distinct if r not in cross],
      within_study_HE_magnification_control=context)
def combo(c,s,h):
    z=chart(c,s,h);a,b,xie=z['sun_a'],z['han_b'],z['xie']
    rf,gf,bf=[color(a,k) for k in ('r','g','b')]
    rh,yh=[color(b,k) for k in ('r','y')]
    ends=lambda x,L:round((x-L[0])*(L[2]/(L[1]-L[0])),3)
    yy=lambda y,L:round(100*(L[1]-y)/(L[1]-L[0]),3)
    asun=(127.5,531.5,60);ahan=(1432.,2287.,144)
    sun_r=[step_x(rf,(545,786,615,815)),step_x(rf,(640,850,725,927))]
    sun_g=[step_x(gf,(331,850,389,1000)),step_x(gf,(530,1080,590,1260))]
    han_r=[step_x(rh,(1800,983,1850,1006)),step_x(rh,(1870,1030,1945,1110))]
    han_y=[step_x(yh,(1600,1880,1675,2025)),step_x(yh,(1790,2180,1850,2290))]
    f4c={}
    for k,f in [('r',rf),('g',gf)]:
      f4c[k]=[mode_y(f,x,(760,1260)) for x in (524,531,540)]
    f4b={k:mode_y(f,1603,(10,535)) for k,f in [('r',rf),('b',bf)]}
    p50=(53.,436.)
    xp=(235.,808.,144)
    xr,xt=[color(xie,k) for k in ('r','teal')]
    xvals=[step_x(xt,(550,167,584,233)),step_x(xr,(712,115,748,226))]
    return dict(
      Sun_Fig4C={'native_size':[2032,1429],'object_ref':109,'zero_x':asun[0],'60_month_guide_x':asun[1],
      'y_100_zero':[771,1308],'pre_at_post_guide_x':[524,531,540],'color_mode_y':f4c,
      'curve_at_60_months_percent':{k:yy(v[1],(771,1308)) for k,v in f4c.items()},'event_x_red_green':[sun_r,sun_g],
      'event_approx_months_red_green':[[ends(x,asun) for x in v] for v in (sun_r,sun_g)]},
      Sun_Fig4B_same_page_control={'guide_x':1603,'axis_y_100_zero':[20,558],'mode_y':f4b,
      'curve_at_60_months_percent':{k:yy(v,(20,558)) for k,v in f4b.items()}},
      Han_Fig2D_F={'pdf_page':5,'object_ref':149,'zero_x':ahan[0],'144_month_tick_x':ahan[1],
      'event_x_red_yellow':[han_r,han_y],'event_approx_months_red_yellow':[[ends(x,ahan) for x in v] for v in (han_r,han_y)]},
      Xie_Fig2C_median_control={'pdf_page':6,'object_ref':101,'zero_x':xp[0],'144_month_tick_x':xp[1],
      'y_100_zero':list(p50),'median_crossing_x_STR_GTR':xvals,
      'median_crossing_approx_months_STR_GTR':[ends(x,xp) for x in xvals],'published_median_months_STR_GTR':[83.03,124.43]})
def main(c):
    s=jats(c,'PMC11283444.1.xml');x=jats(c,'PMC9185842.1.xml');h=jats(c,'PMC7457043.1.xml')
    return dict(Sun=sun(c,s),GSE35499=soft(c),Liu=liu(c),Xie=xiangya(c,x),citation_chain=cite(c),
                chart_native_pixel_geometry=combo(c,s,h),pathology_panel_registration=screen(c))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    ap.add_argument('--download',action='store_true');args=ap.parse_args()
    args.cache.mkdir(exist_ok=True,parents=True)
    for f in json.loads((ROOT/'sources.json').read_text())['inputs']:
      p=args.cache/f['file']
      if args.download and not p.exists():
        with urlopen(Request(f['url'],headers={'User-Agent':'med-repro 1.0'}),timeout=40) as q:p.write_bytes(q.read())
      assert p.stat().st_size==f['bytes'] and sha256(p.read_bytes()).hexdigest()==f['sha256'],p
    args.output.write_text(json.dumps(main(args.cache),sort_keys=True,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
