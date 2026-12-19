#!/usr/bin/env python3
"""Recover public aggregate evidence for the HB article lineage and clinical table."""
import argparse, hashlib, io, json, math, re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen
import cv2
import fitz
import numpy as np
from lxml import etree
from PIL import Image
from scipy.stats import norm

HERE=Path(__file__).resolve().parent
B='https://pmc-oa-opendata.s3.amazonaws.com/'
G='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='
S={}
for n, f, purpose in (
    ('11239770','cccg.xml','Tang, World Journal of Pediatrics Methods, Outcome, Tables 1–3 and Fig 1–3 captions'),
    ('11239770','cccg.pdf','Formal version Table 1 p3–4, Table 2 p7–8, Table 3 p9; Fig 1 p5 xref 27; Fig 2 p6 xref 37'),
    ('11915626','ma.xml','Ma 2025 Methods, Results and Fig 1/3 captions; adjacent and three tumor regions from one donor'),
    ('11915626','ma.pdf','Fig 1A p3 xref45 and Fig 3A/C p6 xref75, original publication PDF and RGB objects'),
    ('12452110','carrillo.xml','Carrillo-Reixach discovery cohort, shared GEO superseries and two expression platforms'),
    ('13662425','chen.xml','Chen 2026 Methods and Table 1, literal sample counts across four discovery rows'),
):
    p='PMC'+n+'.1'
    S[f]=(B+p+'/'+p+'.'+f.rsplit('.',1)[1],purpose)
S['array-publications.xml']=('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=40618698,32240714,29152775,37770810&retmode=xml',
                            'PMID 40618698 training and validation composition; 29152775 original paired sampling; others as source controls')
for a in ('GSE132037','GSE133039','GSE132219','GSE104766','GSE81928'):
    var=[('series','self','full')]
    if a!='GSE132219':var.append(('quick','gsm','quick'))
    for f,t,v in var:S[a+'-'+f+'.txt']=(G+a+'&targ='+t+'&view='+v+'&form=text','Official GEO design or per-specimen metadata')
SOURCE_LLPS='https://www.sciencedirect.com/science/article/abs/pii/S0010482525010364'
CI_Z=float(norm.ppf(.975))
CROP={
    45:([646,910],[(12,194,176,350),(12,20,176,178),(472,193,635,354),(472,22,635,177)]),
    75:([910,903],[(38,24,205,183),(38,196,205,352),(38,367,205,524),(38,538,205,694)])}
LABELS=['N','T1','T2','T3']

def tt(z):
    return ' '.join(''.join(z.itertext()).split())
def xml(c,f):
    return etree.parse(str(c/f))
def rows(x,k):
    t=one(x.xpath('//table-wrap[label]'),lambda z:tt(z.find('label'))=='Table '+str(k))
    return [[tt(c) for c in rr.xpath('./th|./td')] for rr in t.xpath('.//tr')]
def one(x,p):
    return next(r for r in x if p(r))
def series(c,g):
    return (c/(g+'-series.txt')).read_text()
def geo(c,g):
    b=(c/(g+'-quick.txt')).read_text().split('^SAMPLE = ')[1:]
    out={}
    for j in b:
        title=re.search(r'^!Sample_title = (.+)$',j,re.M)[1].strip()
        typ=re.search(r'^!Sample_source_name_ch1 = (.+)$',j,re.M)[1].strip()
        char=dict(s.split(': ',1) for s in re.findall(r'^!Sample_characteristics_ch1 = (.+)$',j,re.M) if ': ' in s)
        assert title not in out
        out[title]=(typ,char)
    return out
def take_after(rs,start,lab):
    return one(rs[next(i for i,k in enumerate(rs) if k[0]==start)+1:],
               lambda r:r[0]==lab)
def first_int(s):
    return int(re.match(r'\d+',s)[0])
def arr_sources(c):
    arr=geo(c,'GSE132037'); seq=geo(c,'GSE133039')
    assert '52 samples profiled from 32 patients' in series(c,'GSE132037')
    assert '66 RNA samples sequenced from 32 patients' in series(c,'GSE133039')
    assert all('SubSeries of: GSE132219' in series(c,x) for x in ('GSE132037','GSE133039'))
    assert all(g in series(c,'GSE132219') for g in ('GSE132037','GSE133039'))
    x=xml(c,'carrillo.xml')
    assert any('GSE132219' in tt(p) for p in x.xpath('//p'))
    assert set(arr)<=set(seq)
    n32=Counter(t.replace(' ','') for t,_ in arr.values())
    n33=Counter(d['sample type'] for _,d in seq.values())
    assert n32=={'Tumor':31,'Nontumor':18,'Recurrence':3} and n33=={'Tumor':31,'Nontumor':32,'Recurrence':3}
    assert all(arr[t][0].replace(' ','')==seq[t][1]['sample type'] for t in arr)
    # Published M/F vs Male/Female representations; same series project and same material title.
    assert all(arr[t][1]['gender'].upper()[0]==seq[t][1]['gender'].upper()[0] for t in arr)
    shared_nonrelapse_donors=len({seq[t][1]['patient'] for t in arr if arr[t][0]!='Recurrence'})
    assert shared_nonrelapse_donors==31
    pub=xml(c,'array-publications.xml')
    a=one(pub.xpath('//PubmedArticle'),lambda n:n.findtext('./MedlineCitation/PMID')=='40618698')
    ab=' '.join(tt(y) for y in a.xpath('./MedlineCitation/Article/Abstract/AbstractText'))
    assert 'GSE133039 and GSE75271 as the training cohort and GSE81928 and GSE132037 as the validation cohort' in ab
    hb=geo(c,'GSE81928')
    ct=Counter(q['tissue type'] for _,q in hb.values())
    assert ct=={'Normal':3,'Background':6,'Hepatoblastoma':23},ct
    assert len(hb)==32
    # Cohort counts are in the publisher article preview Data acquisition, linked in the report.
    # Given the stated 31/32 and 31/18, one can allow all possible pairs of
    # omitted neoplasm records rather than assuming the three recurrence rows excluded.
    n_min_neoplastic=31+31-(31+3)
    min_overlap=n_min_neoplastic+18
    ans={'same_project':'GSE132219','same_project_total_in_original_discovery':32,
         'sample_type_counts_microarray_GSE132037':dict(n32),'sample_type_counts_RNAseq_GSE133039':dict(n33),
         'shared_material_title_and_type_and_sex_records':len(arr),
         'shared_primary_or_adjacent_records':49,'distinct_donors_among_49_shared_nonrecurrence_records':shared_nonrelapse_donors,
         'Cai2025':{'doi':'10.1016/j.compbiomed.2025.110685','publisher_preview_counts_url':SOURCE_LLPS,
                    'validation_reported_total':81,'training_in_GSE133039_control_and_case':[32,31],
                    'validation_in_GSE132037_control_and_case':[18,31],
                    'min_reused_controls':18,'min_reused_neoplasm_records':n_min_neoplastic,
                    'validation_min_reused_material_records':min_overlap,
                    'validation_min_reused_material_pct':round(100*min_overlap/81,4),
                    'validation_reused_if_primary_only':49,
                    'GSE81928_material_counts':dict(ct)}}
    chen=xml(c,'chen.xml')
    t=rows(chen,1)
    select={r[0]:list(map(first_int,r[3:5])) for r in t if r and r[0].startswith('GSE')}
    assert select['GSE132037']==[18,32] and select['GSE133039']==[32,31]
    tr=sum(sum(select[k]) for k in ('GSE131329','GSE132037','GSE104766','GSE133039'))
    assert tr==240
    ov=sum(select['GSE132037'])-(len(seq)-sum(select['GSE133039']))
    assert ov==47
    hook=geo(c,'GSE104766')
    don=[re.match(r'^P\d+',key)[0] for key in hook if re.match(r'^P\d+',key)]
    hc=Counter(q['cell type'] for _,q in hook.values())
    assert len(don)==60 and len(set(don))==24 and hc=={'normal':30,'tumour':30,'cell line':2}
    ans['Chen2026']={'doi':'10.3389/fonc.2026.1895612','training_reported_by_accession_controls_cases':select,
                     'training_reported_rows':tr,'min_same_source_records_entered_twice':ov,
                     'max_unique_material_records_from_reported_rows_before_other_overlaps':tr-ov,
                     'GSE104766':{'material_record_counts':dict(hc),'primary_codes_in_patient_tissue_record_titles':len(set(don)),
                                  'rep_named_titles':sum('_rep' in v for v in hook)}}
    return ans

def img(d,i):
    return Image.open(io.BytesIO(d.extract_image(i)['image'])).convert('RGB')

def cccg(c):
    x=xml(c,'cccg.xml')
    t1,t2,t3=rows(x,1),rows(x,2),rows(x,3)
    univ=one(map(tt,x.xpath('//body//p')),lambda v:'Univariable Cox proportional hazard regression analysis' in v)
    assert 'two-sided' in univ
    m=one(map(tt,x.xpath('//body//p')),lambda v:'patients died' in v and 'primary disease' in v)
    deaths=int(re.search(r'(\d+) \(6.0%\) patients died',m)[1])
    assert deaths==24
    case_age=one(map(tt,x.xpath('//body//p')),lambda v:'median age at diagnosis of 18.1 months' in v)
    assert '311 patients' in case_age and any('Age (y)' in row[0] and '18.1' in row[1] for row in t1)
    pc=take_after(t2,'CHIC risk group','Low-risk group')
    est,lo,hi=map(float,re.findall(r'[\d.]+',pc[5]))
    assert (est,lo,hi)==(92.2,97.3,100.)
    b1=take_after(t1,'Annotation factors, n (%)','P +')
    b2=take_after(t1,'Annotation factors, n (%)','V +')
    e1=one(t2,lambda r:r[0]=='P +')
    e2=one(t2,lambda r:r[0]=='V +')
    assert [first_int(b1[1]),first_int(b2[1]),int(e1[1]),int(e2[1])]==[68,76,76,68]
    co=take_after(t2,'Complications after chemotherapy','Yes')
    sz=take_after(t2,'Tumor size','≥ 10 cm')
    age=take_after(t2,'Age, y','3–7')
    def infer(row,k):
        v=[float(n) for n in re.findall(r'[\d.]+',row[k])]
        hr,l,u=v
        se=(math.log(u)-math.log(l))/(2*CI_Z)
        sed=(math.log(u+.0005)-math.log(l-.0005))/(2*CI_Z)
        return {'reported_HR_CI':v,'reported_p':row[k+1],'implied_SE':se,
                'two_sided_p_implied_by_same_log_Wald_model':float(norm.sf(abs(math.log(hr))/se))*2,
                'minimum_binary_Cox_events_allowing_CI_rounding':math.ceil(4/sed**2)}
    assert infer(co,6)['minimum_binary_Cox_events_allowing_CI_rounding']==81
    assert infer(sz,6)['minimum_binary_Cox_events_allowing_CI_rounding']==65
    assert infer(age,6)['minimum_binary_Cox_events_allowing_CI_rounding']==24
    assert any('AFP level at different timepoint-baseline AFP level/baseline AFP level' in tt(p) for p in x.xpath('//p'))
    assert any('> 75%' in r for r in t3)
    assert '27' in one(map(tt,x.xpath('//body//p')),lambda z:'47 patients (47/78' in z)
    # Figure 2h high-resolution original embedded raster; controls from bottom zero and top one ticks.
    with fitz.open(c/'cccg.pdf') as d:
        assert any(z[0]==37 for z in d[5].get_images())
        assert any(z[0]==27 for z in d[4].get_images())
        im=np.asarray(img(d,37),dtype=np.int16)
    assert im.shape==(1534,2032,3)
    r,g,b=im.transpose(2,0,1)
    blue=(b-r>45)&(g-r>25)&(r<165)
    red=(r-g>45)&(r-b>35)&(g<145)
    fig_h=range(1137,1218); x0,x1=(1061,1082)
    by={colour:[y for y in fig_h if int(a[y,x0:x1].sum())>4] for colour,a in [('blue',blue),('red',red)]}
    y1,y0=(1146,1437)
    assert min(by['blue'])>=1142 and max(by['blue'])<=1150
    pos_922=y0-(est/100)*(y0-y1)
    pos_788=y0-.788*(y0-y1)
    assert abs(np.median(by['red'])-pos_788)<5
    return {'doi':'10.1007/s12519-023-00750-6','cohort':399,'documented_deaths_text_and_figure1':deaths,
            'model_based_lower_bound_SE_on_binary_log_HR':math.sqrt(4/deaths),
            'Wald_ci_max_to_min_ratio_lower_bound_for_24_deaths':math.exp(2*CI_Z*math.sqrt(4/deaths)),
            'complications_univariable_OS':infer(co,6),'tumor_size_univariable_OS':infer(sz,6),
            'complications_univariable_EFS':infer(co,3),'positive_control_age_3_to_7_univariable_OS':infer(age,6),
            'Table1_Pplus_Vplus':[68,76],'Table2_Pplus_Vplus':[76,68],
            'Fig2h':{'pdf_page_1_based':6,'xref':37,'axes_y_px_one_zero':[y1,y0],'observed_x_range_half_open':[x0,x1],
                      'approx_time_months':48,'low_risk_blue_rows':by['blue'],
                      'table_low_risk_OS_point_CI_pct':[est,lo,hi],'corresponding_92_point_2_percent_y_px':pos_922,
                      'positive_control_high_risk_red_rows':by['red'],'table_high_risk_OS_pct':78.8,
                      'corresponding_78_point_8_percent_y_px':pos_788},
            'age_table_y_text_months_same_values':18.1,
            'posttext_count_total_printed_and_sum_of_two_named_subgroups':[47,27+21],
            'AFP_table_3_decrease_threshold_pct':75,
            'if_baseline_100_and_followup_20':{'literal_followup_minus_baseline_as_numerator':-80,
                                            'literal_baseline_minus_followup_as_numerator':80}}

def pathology(c):
    cv2.setRNGSeed(6819)
    cc=cv2.SIFT_create(nfeatures=1800)
    x=xml(c,'ma.xml')
    assert any('The adjacent normal liver tissue and three tumour nodules' in tt(p) for p in x.xpath('//p'))
    assert any('In 40 samples' in tt(p) for p in x.xpath('//fig/caption'))
    with fitz.open(c/'ma.pdf') as d:
        assert any(z[0]==45 for z in d[2].get_images()) and any(z[0]==75 for z in d[5].get_images())
        sets={}
        crop_out={}
        for z,(den,boxes) in CROP.items():
            a=np.asarray(img(d,z).convert('L'))
            h,w=a.shape
            rr=[];crop_out[str(z)]=[]
            for q in boxes:
                x0,y0,x1,y1=k=[round(s*f/e) for s,f,e in zip(q,[w,h,w,h],den*2)]
                crop_out[str(z)].append(k)
                p=a[y0:y1,x0:x1]
                scale=360/p.shape[1]
                p=cv2.resize(p,(360,round(p.shape[0]*scale)),interpolation=cv2.INTER_AREA)
                rr.append(cc.detectAndCompute(p,None))
            sets[z]=rr
    ret={}
    for i,(ka,da) in enumerate(sets[45]):
        cur={}
        for j,(kb,db) in enumerate(sets[75]):
            good=[m for m,n in cv2.BFMatcher(cv2.NORM_L2).knnMatch(da,db,k=2) if m.distance<.72*n.distance]
            ni=0
            if len(good)>2:
                a=np.float32([ka[m.queryIdx].pt for m in good])
                b=np.float32([kb[m.trainIdx].pt for m in good])
                aff,m=cv2.estimateAffinePartial2D(a,b,method=cv2.RANSAC,ransacReprojThreshold=3)
                if m is not None:ni=int(m.sum())
            cur[LABELS[j]]=[len(good),ni]
        ret[LABELS[i]]=cur
    assert min(ret[k][k][1] for k in LABELS)>700
    assert max(ret[i][j][1] for i in LABELS for j in LABELS if i!=j)<=6
    return {'doi':'10.1111/jcmm.70482','source_source_image_labels_order':LABELS,
            'case_regions_original_sample_distinct_donor':1,
            'case_regions_original_tumor_adjacent':[3,1],
            'original_half_open_x0_y0_x1_y1':crop_out,
            'Fig1A_vs_Fig3A_RANSAC_ratio_matches_and_inliers':ret,
            'Fig3C_right_original_pdf_page_1_based':6,'Fig3C_right_source_xref':75,
            'Fig3C_right_axis_label_visual_read':'probability of recurrence(%)',
            'Fig3C_right_both_curves_visually_begin_at_pct':100}

def main():
    q=argparse.ArgumentParser()
    q.add_argument('--cache',type=Path,default=HERE/'_cache')
    q.add_argument('--out',type=Path,default=HERE/'results.json')
    q.add_argument('--offline',action='store_true')
    q.add_argument('--record-manifest',action='store_true')
    a=q.parse_args(); a.cache.mkdir(parents=True,exist_ok=True)
    def get(k):
        f=a.cache/k;u,l=S[k]
        if not f.exists():
            if a.offline:raise FileNotFoundError(f)
            with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0','Accept-Encoding':'identity'}),timeout=70) as r:
                f.write_bytes(r.read())
        b=f.read_bytes()
        return k,dict(url=u,locator=l,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
    with ThreadPoolExecutor(12) as ex:s=dict(ex.map(get,S))
    p=HERE/'sources.json'
    if a.record_manifest:
        p.write_text(json.dumps(s,ensure_ascii=False,indent=2,sort_keys=True)+'\n')
    else:
        for k,v in json.loads(p.read_text()).items():
            if s[k]['sha256']!=v['sha256']:raise ValueError(f'Archived source changed: {k}')
    out={'cohort_array_lineage':arr_sources(a.cache),'cccg_clinical_constraints':cccg(a.cache),'pathology_image_controls':pathology(a.cache)}
    a.out.write_text(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
