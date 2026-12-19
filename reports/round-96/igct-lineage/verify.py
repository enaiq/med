"""Audit publication-level summaries; never emit participant rows or reconstructed figures."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import groupby
from pathlib import Path
from urllib.request import Request,urlopen
from math import sqrt
from collections import Counter
import unicodedata
import json
import re
import fitz
import numpy as np
from scipy.stats import t as tdist
from lxml import etree as E

def digest(b):return sha256(b).hexdigest()
def tx(v):
    if not isinstance(v,str):v=''.join(v.itertext())
    return ' '.join(unicodedata.normalize('NFKC',v).split())
def text(x,path):return tx(' '.join(tx(e) for e in x.xpath(path)))
def ck(q,*ss):
    for s in ss:
        assert s in q, f'missing printed marker: {s}'
def pdf(d,f):return fitz.open(stream=d[f],filetype='pdf')
def pdftxt(p,i):return tx(p[i-1].get_text())
def figure(doc,page,xref,size):
    assert xref in {q[0] for q in doc[page-1].get_images()}
    p=fitz.Pixmap(doc,xref)
    assert (p.width,p.height)==size
    if p.n!=3 or p.colorspace.name!='DeviceRGB':p=fitz.Pixmap(fitz.csRGB,p)
    return np.frombuffer(p.samples,dtype='uint8').reshape(p.height,p.width,3)
def groups(ids):
    return [list(g) for _,g in groupby(ids,lambda i,ii=iter(range(len(ids))):i-next(ii))]
def centers(ids):
    return [float(np.median(g)) for g in groups(ids) if len(g)>1]
def med(a):return float(np.median(a))
def ax(q):
    b=(q.max(axis=2)<95)
    x=centers(np.nonzero(b[790,:])[0]); y=centers(np.nonzero(b[:,8])[0])
    assert len(x)==len(y)==6
    mx,bx=np.polyfit([0,50,100,150,200],x[:-1],1)
    my,by=np.polyfit([100,80,60,40,20,0],y,1)
    return (mx,bx,my,by), x,y

def trails(q,isf=False):
    a=q[:218,:,:].astype('int16'); r,g,b=np.moveaxis(a,-1,0)
    m0=(r-g>65)&(r-b>50)&(g<195)
    m1=(g-r>35)&(g-b>36)&(r<195) if isf else ((b-r>33)&(b-g>24)&(r<170))
    m=[]
    for s in (m0,m1):
        m.append(np.array([med(z) if len(z) else np.nan for z in map(np.flatnonzero,s.T)]))
    return m

def grids(q,f=False):
    (mx,bx,my,by),x,y=ax(q)
    ts=np.arange(2,237.01,.25)
    ix=np.round(mx*ts+bx).astype('int')
    v=np.array([(p[ix]-by)/my for p in trails(q,f)])
    return v,x,y,ts
def close_stats(a,b,t,stop=237):
    e=np.abs(a-b);m=np.isfinite(e)&(t<=stop); e=e[m]
    return {'available_positions':len(e),'mean_abs_percentage_points':float(e.mean()),'median_abs_percentage_points':med(e),
        'p95_abs_percentage_points':float(np.quantile(e,.95)),'max_abs_percentage_points':float(e.max()),
        'share_within_half_percentage_point':float(np.mean(e<=.5))}
def curves(doc):
    o={tag:figure(doc,4,xr,(1063,798)) for tag,xr in zip('ABCDEF',(10,11,12,13,14,9))}
    gc={k:grids(a,k=='F') for k,a in o.items()}
    c,x0,y0,t=gc['C']; f,x1,y1,_=gc['F']
    per={}
    for j,label in enumerate(['lower_red','upper_blue_to_green']):
        per[label]={'full':close_stats(c[j],f[j],t),'until_130_months':close_stats(c[j],f[j],t,130)}
    negative={}
    for key in 'ABDE':
        g=gc[key][0]
        # Match each pair by height rank, rather than assuming colors across unrelated figures.
        a=np.sort(c,axis=0); b=np.sort(g,axis=0)
        negative[key]=[close_stats(a[j],b[j],t,130) for j in [0,1]]
    assert all(v['until_130_months']['mean_abs_percentage_points']<.5 for v in per.values())
    clone_max=max(v['until_130_months']['mean_abs_percentage_points'] for v in per.values())
    negative_min=min(np.mean([q['mean_abs_percentage_points'] for q in vals]) for vals in negative.values())
    assert negative_min > 3*clone_max,(negative_min,clone_max)
    fbitmap=o['F'].astype('int16')
    r,g,b=np.moveaxis(fbitmap,-1,0)
    assert ((g-r>35)&(g-b>36))[20:210].sum()>1000
    assert ((b-r>22)&(b-g>12))[349:368,755:825].sum()>60
    return {'calibration_pdf_page':4,'curve_evaluation_time_grid_months':[2,237,.25], 'transition_window_max_months':130,
        'figure_C_xref':12,'figure_F_xref':9,'figure_C_native_rgb_sha256':digest(o['C'].tobytes()),'figure_F_native_rgb_sha256':digest(o['F'].tobytes()),
        'native_axis_tick_centers_C':[x0,y0],'native_axis_tick_centers_F':[x1,y1],
        'same_group_rank_metrics_C_vs_F':per,'same_layout_different_partition_C_vs_controls':negative,
        'curve_labels':{'C':['no chemotherapy','chemotherapy'],'F':['high risk','low risk legend blue/upper line green']},'caption_p_values':[.010,.010]}

def seer(d):
    d0=pdf(d,'seer.pdf')
    title=pdftxt(d0,1); p2=pdftxt(d0,2);p3=pdftxt(d0,3);p4=pdftxt(d0,4)
    ck(title,'颅内单纯生殖细胞瘤','低风险评分','140.67')
    compact=re.sub(r'\s+','',p2)
    ck(compact,'已行颅内单纯生殖细胞瘤切除术','338例','355例','17例','183(54.1)','155(45.9)','44(13.0)','228(67.5)')
    ck(re.sub(r'\s+','',p3),'中位数140.67','低风险评分(≥140.67分)','高风险评分(<140.67分)')
    ck(p4,'高风险','低风险','C P=0.010','F P=0.010')
    nom=figure(d0,4,8,(1535,1817))
    right={}
    for k,y in [('axis',29),('age',225),('sex',421),('race',616),('nonRT',812),('nonChemo',1007),('nonSurgery',1202),('total',1398),('OS3',1594),('OS5',1789)]:
        px=np.flatnonzero(nom[y,:,0]<100)
        right[k]=[int(px.min()),int(px.max())]
    low,high=right['axis']
    scale={k:round((v[1]-low)/(high-low)*100,3) for k,v in right.items() if k not in ['axis','total','OS3','OS5']}
    cap={'age':75,'sex':9,'race':22,'nonRT':58,'nonSurgery':11}
    for k,v in cap.items():assert scale[k]<v
    assert right['total']==right['axis']
    assert '0.9' in p4 and '0.8' in p4
    s={'points_axis_maxima_from_raster':scale,'conservative_round_up_limits':cap,
       'non_chemotherapy_no_operation_sample_counts':[110,183],'total_n_correct':338,
       'printed_median_score':140.67,'nomogram_median_upper_bound':max(cap['age'],cap['nonRT'])+sum(cap[k] for k in ('sex','race','nonSurgery')),
       'chemo_yes_min_count_below_cutoff':228-44,'total_n':338,
       'nomogram_image_sha256':digest(nom.tobytes()),
       'total_score_mapping_OS_3y_for_90_and_80_percent':[round((u-low)/(high-low)*300,2) for u in right['OS3']],
       'total_score_mapping_OS_5y_for_90_and_80_percent':[round((u-low)/(high-low)*300,2) for u in right['OS5']]}
    assert s['nomogram_median_upper_bound']==117 and s['chemo_yes_min_count_below_cutoff']>338/2
    return dict(eligibility_pdf_page=2,initial_n=355,excluded_n=17,modeled_n=338,table1_no_yes_surgery=[183,155],
      table1_no_yes_radiotherapy=[44,294],table1_no_yes_chemotherapy=[110,228],
      printed_median_based_high_risk_min_n_under_nomogram=228-44,nomogram=s,figure_clone=curves(d0))

def geo_counts(d):
    def fields(name):
        s=d[name].decode()
        return s,[l.split(' = ',1)[1] for l in s.splitlines() if l.startswith('!Series_platform_id = ')],len(set(l.split(' = ',1)[1] for l in s.splitlines() if l.startswith('!Series_sample_id = ')))
    r1,m1,num1=fields('gse19348.soft'); r2,m2,num2=fields('gse70783.soft'); r3,m3,num3=fields('gse70787.soft')
    assert m1==['GPL570'] and num1==13 and m2==['GPL13534'] and num2==77 and num3==158
    ck(r1,'13 central nervous system GCT cases')
    ck(r2,'77 samples','SubSeries of: GSE70787')
    ck(r3,'GSE70782','GSE70783')
    return {'GSE19348':{'series_records':num1,'platform':m1},'GSE70783':{'assay_records':num2,'platform':m2},
            'GSE70787':{'super_series_assay_records':num3,'platforms':m3}}

def double_pearson_p(r,n):
    return float(2*tdist.sf(abs(r)*sqrt((n-2)/(1-r*r)),n-2))
def rounded_n(r,dec_r,p,dec_p):
    al=max(0,abs(r)-0.5*10**-dec_r);ah=min(.999999,abs(r)+0.5*10**-dec_r)
    lo=p-0.5*10**-dec_p;hi=p+0.5*10**-dec_p
    return {n for n in range(3,20) if double_pearson_p(ah,n)<hi and double_pearson_p(al,n)>=lo}
def volcano(a):
    # Compute x tick centers independently of dashed-line pixels.
    scan=(a[3278,:,0:3].max(axis=1)<80)
    x=centers(np.flatnonzero(scan[330:1390])+330)
    assert len(x)==5,x
    m,b=np.polyfit([-6,-3,0,3,6],x,1)
    cc=a[2050:3240,790:950,:].max(axis=2)<45
    ts=centers(np.flatnonzero(cc.sum(axis=0)>380)+790)
    assert len(ts)==2,ts
    lim=[float((t-b)/m) for t in ts]
    assert -0.62<lim[0]<-.55 and .55<lim[1]<.62
    return dict(native_tick_centers_x=x,cutline_centers_x=ts,cutlines_log2FC=lim,printed_math_threshold=1.5)
def omics(d):
    z=E.fromstring(d['omic.xml']);w=E.fromstring(d['wang.xml']);h=E.fromstring(d['hev.xml'])
    p=pdf(d,'omic.pdf')
    ck(text(z,'//sec[title="Public clinical and molecular data collection"]/p'),'Gene expression microarray data')
    ck(text(z,'//sec[starts-with(title,"Calculating mRNAsi")]/p'),'RNA-seq data from 13','methylation array profiles of 69')
    ck(text(z,'//ref[@id="B33"]|//ref[@id="ref33"]|//ref[@id="ref-33"]|//ref[@id="b33"]'),'10.1186/1471-2164-11-132')
    ck(text(w,'//body//p'),'germinoma (6)','Affymetrix Human Genome U133 Plus 2.0','GSE19350')
    ck(text(h,'//body//p'),'GSE19348','six were pure germinoma')
    ck(text(z,'//body//p'),'identified 365 genes with CNVs','65 showed increased copy numbers in GE patients','3,174 showed increased copy numbers in NGGCT patients',
       '|log2(FC)|>','501 genes','399 genes')
    ck(pdftxt(p,3),'RNA-seq data from 13 iGCT patients')
    ck(pdftxt(p,5),'365 genes with CNVs','3,174 showed increased copy numbers')
    a=figure(p,6,287,(3610,4814))
    # Venn counts transcribed from the identified Fig. 2E subregions of the native image.
    venn={'GE_high_CNV_only':452,'GE_high_expression_and_GE_high_CNV':18,'NGGCT_high_expression_and_GE_high_CNV':6,
          'NGGCT_high_CNV_only':3041,'GE_high_expression_and_NGGCT_high_CNV':65,'NGGCT_high_expression_and_NGGCT_high_CNV':68,
          'high_CNV_overlap':0}
    tGE=sum(venn[k] for k in ('GE_high_CNV_only','GE_high_expression_and_GE_high_CNV','NGGCT_high_expression_and_GE_high_CNV'))
    tNG=sum(venn[k] for k in ('NGGCT_high_CNV_only','GE_high_expression_and_NGGCT_high_CNV','NGGCT_high_expression_and_NGGCT_high_CNV'))
    assert (tGE,tNG,tGE+tNG)==(476,3174,3650)
    # Color-class positive control for independently disclosed n=6 and n=7; return only totals.
    vi=a[422,[356,425,494,563,632,701,770,839,908,977,1046,1115,1184],:]
    co=Counter(map(tuple,vi.tolist()))
    assert co[(255,146,137)]==6 and co[(255,128,222)]==7
    p4=figure(p,8,314,(3888,3560))
    rge=[(.706,3,.117,3),(.627,3,.183,3),(.407,3,.424,3),(-.65,2,.163,3),(.599,3,.209,3),(.114,3,.83,2)]
    rng=[(-.95,2,.004,3),(-.869,3,.025,3),(-.898,3,.015,3),(.573,3,.234,3),(-.483,3,.332,3),(-.898,3,.015,3)]
    ge_n=set.intersection(*(rounded_n(*z0) for z0 in rge))
    ng_n=set.intersection(*(rounded_n(*z0) for z0 in rng))
    assert ge_n==ng_n=={6},(ge_n,ng_n)
    fy=E.fromstring(d['fuku-pubmed.xml'])
    fx=fy.xpath('//PubmedArticle[MedlineCitation/PMID="28078450"]')[0]
    ck(text(fx,'.//AbstractText'),'61 GCTs')
    return dict(archive=geo_counts(d),methylation_source_pubmed_original_tumors=61,
      ref33_profile_source_doi='10.1186/1471-2164-11-132',
      expression_type_pub_methods=['microarray','RNA-seq'],figure2A_n_GE_NGGCT=[6,7],
      published_CNV_total_and_GE_NGGCT_counts=[365,65,3174],
      venn_fig2e_total_and_GE_NGGCT_counts=[tGE+tNG,tGE,tNG],venn_disjoint_regions=venn,
      figure2_pdf_page_for_venn=6,figure2_pdf_xref=287,figure2_source_rgb_sha256=digest(a.tobytes()),
      figure2E_region_xyxy=[150,3440,1710,4730],figure2C=volcano(a),
      figure4_Pearson=dict(pdf_page=8,xref=314,raw_rgb_sha256=digest(p4.tobytes()),
         figure4A_GE_NGGCT_labels_aggregated=[6,7],n_compatible_with_all_six_rows_GE_NGGCT=[sorted(ge_n),sorted(ng_n)],
         NGGCT_neutrophil_p_if_n6_n7=[double_pearson_p(-.95,6),double_pearson_p(-.95,7)]))

def main():
    ap=ArgumentParser()
    ap.add_argument('--cache',type=Path,required=True);ap.add_argument('--download',action='store_true')
    ap.add_argument('--output',type=Path)
    ar=ap.parse_args()
    if ar.download:ar.cache.mkdir(parents=True,exist_ok=True)
    data={}
    for f in json.loads(Path(__file__).with_name('sources.json').read_text(encoding='utf-8'))['inputs']:
        name=f['file'];path=ar.cache/name
        if ar.download and not path.exists() and f.get('url'):
            with urlopen(Request(f['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=40) as r:path.write_bytes(r.read())
        b=path.read_bytes()
        assert len(b)==f['bytes'] and digest(b)==f['sha256'],name
        data[name]=b
    s=json.dumps({'seer_338':seer(data),'tiantan_omics':omics(data)},indent=2,sort_keys=True,ensure_ascii=False)+'\n'
    if ar.output:ar.output.write_text(s,encoding='utf-8')
    else:print(s,end='')
if __name__=='__main__':main()
