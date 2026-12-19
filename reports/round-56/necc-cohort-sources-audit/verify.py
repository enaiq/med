#!/usr/bin/env python3
"""Aggregate source audit of Dong et al. (STTT, DOI 10.1038/s41392-026-02822-1)."""
import argparse
import concurrent.futures
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import hashlib
import io
import json
from pathlib import Path
import re
import urllib.request
from zipfile import ZipFile
import xml.etree.ElementTree as ET

import fitz
import numpy as np
from openpyxl import load_workbook
from PIL import Image
from scipy.stats import chi2_contingency, mannwhitneyu, norm

HERE=Path(__file__).resolve().parent
W='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'


def clean(t):
    return ' '.join(t.replace('–','-').replace('‑','-').split())


def source_inputs(cache,offline):
    cfg=json.loads((HERE/'sources.json').read_text())['replay']
    cache.mkdir(parents=True,exist_ok=True)
    def get(pair):
        k,a=pair
        p=cache/a['file']
        if not p.exists():
            if offline:
                raise FileNotFoundError(p)
            tmp=p.with_suffix(p.suffix+'.part')
            req=urllib.request.Request(a['url'],headers={'User-Agent':'MedicalAggregateSourceCheck/1.0'})
            with urllib.request.urlopen(req,timeout=65) as remote,tmp.open('wb') as local:
                while data:=remote.read(1024*1024):
                    local.write(data)
            tmp.replace(p)
        with p.open('rb') as f:
            digest=hashlib.file_digest(f,'sha256').hexdigest()
        if digest!=a['sha256']:
            raise ValueError(f'Source snapshot changed {p.name} {digest}')
        return k,p
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        return dict(pool.map(get,cfg.items()))


def xlsx_rows(path):
    wb=load_workbook(path,data_only=True,read_only=True)
    try:
        return [list(s.values) for s in wb.worksheets[:4]]
    finally:
        wb.close()


def caption(path):
    with ZipFile(path) as z:
        tree=ET.fromstring(z.read('word/document.xml'))
    p=[clean(''.join(i.text or '' for i in node.iter(W+'t'))) for node in tree.iter(W+'p')]
    supp,=[v for v in p if v.startswith('Supplementary Fig. 2. Prognostic analysis')]
    assert 'univariable survival analysis' in supp.lower()
    univ,multi=supp.split('e Multivariable Cox results')
    pat=r'HR\s*=\s*(\d+\.\d+),\s*95\s*%\s*CI\s*(\d+\.\d+)-(\d+\.\d+),\s*P\s*<\s*(0\.001)'
    h1=re.findall(pat,univ)
    h2=re.findall(pat,multi)
    assert h1==h2==[('5.17','3.15','8.49','0.001')]
    q=[float(k) for k in h1[0]]
    assert '145 NECC and 1 039 non-NECC patients eligible' in supp
    assert '112 NECC vs 207 non-NECC' in supp
    return {'Supplement_Fig2d_caption_univariate':q,'Supplement_Fig2e_caption_multivariable':q}


def cox(x):
    def row(s):
        a=s[14]
        assert a[0].strip()=='NECC'
        hr,lo,hi=map(float,re.findall(r'\d+\.\d+',a[3]))
        estimate,se=a[1:3]
        return {'reported_HR_CI':[hr,lo,hi],'beta':estimate,'SE':se,'printed_Z':a[4],
                'reported_P':a[5],'Wald_P_from_printed_Z':float(2*norm.sf(abs(a[4]))),
                'Wald_HR_CI_from_rounded_beta_SE':[float(np.exp(estimate+k*se)) for k in (0,-1.96,1.96)]}
    u,m=row(x[2]),row(x[3])
    a=u['reported_HR_CI']; b=m['reported_HR_CI']
    rev=[1/a[0],1/a[2],1/a[1]]
    pr=[round(r,2) for r in rev]
    assert pr==[.21,.13,.33]
    rounded_multi_decimal_half_up=[float(Decimal(str(r)).quantize(Decimal(".01"), rounding=ROUND_HALF_UP)) for r in b]
    assert rounded_multi_decimal_half_up==[5.17,3.15,8.49]
    assert [round(r,2) for r in a]==[4.86,2.99,7.89]
    return {'Table_S3_row15':u,'Table_S4_row15':m,'Figure_S2c_reverse_univ_CI':rev,
            'Figure_S2c_reverse_rounded_HR_CI':pr,'multi_display_rounded_by_decimal_half_up':rounded_multi_decimal_half_up}


def n_cell(a):
    return int(a.split(' ')[0])


def balance(x):
    b,d=x[:2]
    count=lambda rows,ij:[n_cell(rows[i-1][j-1]) for i,j in ij]
    pre_N,pre_C=(145,1039)
    mN,mC=(112,207)
    assert '(n=1039)' in d[3][1] and '(n=145)' in d[3][2]
    assert '(n=207)' in d[3][5] and '(n=112)' in d[3][6]
    assert '(n=1049)' in b[3][2] and '(n=147)' in b[3][3]
    old=[count(b,[(i,4) for i in (10,11,12,13)]),count(b,[(i,3) for i in (10,11,12,13)])]
    prev=[count(d,[(i,3) for i in (10,11,12,13)]),count(d,[(i,2) for i in (10,11,12,13)])]
    matched=[count(d,[(i,7) for i in (10,11,12,13)]),count(d,[(i,6) for i in (10,11,12,13)])]
    assert [list(map(sum,z)) for z in [old,prev,matched]]==[[147,1049],[145,1039],[112,207]]
    proportion=np.array(matched)/np.array([mN,mC])[:,None]
    p,q=proportion
    covariance=(np.diag(p)-np.outer(p,p)+np.diag(q)-np.outer(q,q))/2
    diff=(p-q)[:-1]
    smd=float(np.sqrt(diff@np.linalg.solve(covariance[:-1,:-1],diff)))
    x0=np.repeat(np.arange(4),matched[0]);x1=np.repeat(np.arange(4),matched[1])
    chemo=[count(d,[(i,7) for i in (24,25)]),count(d,[(i,6) for i in (24,25)])]
    def binary(u,v):
        return float(abs(u-v)/np.sqrt((u*(1-u)+v*(1-v))/2))
    smds={str(d[i-1][0]).strip():d[i-1][8] for i in (5,6,9,14,17,20,23,26)}
    assert smds['FIGO, n (%)']==.229 and smds['post_chemo, n (%)']==.108
    c1,c2=chemo
    return {'Table_S1_NECC_nonNECC':[147,1049],'Table_S2_before_NECC_nonNECC':[pre_N,pre_C],
            'Table_S2_after_NECC_nonNECC':[mN,mC],
            'stage_NECC_nonNECC_before_after_balance_data':{'S1':old,'S2_before':prev,'S2_after':matched},
            'stage_difference_S1_minus_S2_before':(np.array(old)-np.array(prev)).tolist(),
            'SMD_reported':smds,'SMD_over_point_1_descriptive':int(sum(z>.1 for z in smds.values())),
            'FIGO_generalized_SMD':smd,
            'FIGO_ordinal_rank_sum_P':float(mannwhitneyu(x0,x1).pvalue),
            'FIGO_unordered_Pearson_P':float(chi2_contingency(matched,correction=False).pvalue),
            'FIGO_printed_P':d[8][7],
            'stage_III_IV_proportion_NECC_nonNECC':[float(sum(p[2:])),float(sum(q[2:]))],
            'stage_III_IV_binary_SMD':binary(sum(p[2:]),sum(q[2:])),
            'post_chemo_no_yes_NECC_nonNECC':chemo,'post_chemo_SMD':binary(c1[1]/mN,c2[1]/mC)}


def published_xml(path):
    x=ET.parse(path)
    assert any(z.get('pub-id-type')=='doi' and z.text=='10.1038/s41392-026-02822-1' for z in x.iter('article-id'))
    ff,=[q for q in x.iter('fig') if q.get('id')=='Fig1']
    fftext=clean(' '.join(''.join(z.itertext()) for z in ff.iter('p')))
    assert all(k in fftext for k in ['GSE138080','GSE63514','HRA002655','censored cases'])
    sec,=[q for q in x.iter('sec') if q.findtext('title')=='Clinical validation cohort for chemotherapeutic response']
    clinical=clean(' '.join(''.join(p.itertext()) for p in sec.findall('p')))
    assert 'between January 2008 and May 2024' in clinical
    assert '(2008-2020)' in clinical and '1,059 patients' in clinical
    text=clean(' '.join(''.join(p.itertext()) for p in x.iter('p')))
    assert 'numbers censored during each interval indicated in parentheses' in text
    assert '18 NECC patient samples deposited' in text
    assert 'RNA sequencing' in text or 'RNA-seq' in text
    return {'full_NECC_original_N':715,'full_NECC_article_window':'2008-01 through 2024-05',
            'full_non_NECC_original_N':1059,'full_non_NECC_article_window':'2008 through 2020',
            'full_non_NECC_FigS2a_same_title_n_window':'2012-01 through 2020-10',
            'full_NECC_FigS2a_inclusion_eligible':145,'full_non_NECC_FigS2a_inclusion_eligible':1039,
            'matched_histology_comparison':[112,207],
            'original_R_for_clinical_survival':'4.2.1',
            'original_survival_start':'diagnosis'}


def read_pdf_pages(path, terms):
    with fitz.open(path) as doc:
        pages=[clean(p.get_text()) for p in doc]
        creation=doc.metadata.get('creationDate','')
    gregorian=creation[2:10]
    assert len(gregorian)==8
    out={'pdf_creation_metadata_YYYYMMDD':gregorian}
    for t in terms:
        out[t]=[i for i,p in enumerate(pages,1) if t in p]
        assert out[t], (path.name,t)
    return out


def design_ranks():
    # Rows in each comparison encode groups, not patients; multiplicity does not change rank.
    two=np.array([[1,0,0],[1,1,1]])
    all_four=np.column_stack([np.eye(4,dtype=int),[0,1,0,1]])
    crossed=np.array([[1,h,s] for s in (0,1) for h in (0,1)])
    assert np.linalg.matrix_rank(two)==2
    assert np.all(all_four[:,-1]==all_four[:,1]+all_four[:,3])
    assert np.linalg.matrix_rank(all_four)==4 and np.linalg.matrix_rank(crossed)==3
    control_y=np.array([0,0,1,1])
    estimate=np.linalg.lstsq(crossed,control_y,rcond=None)[0]
    assert np.allclose(estimate,[0,0,1])
    return {'left_groups':['CESC GSE138080 Agilent microarray','NECC author discovery RNA-seq'],
            'right_groups':['CESC GSE63514 Affymetrix microarray','NECC HRA002655 RNA-seq'],
            'each_rank_columns':[2,3],'combined_source_one_hot_and_histology_rank_columns':[4,5],
            'crossed_synthetic_control_rank_columns':[3,3],
            'crossed_source_only_control_coefficients':[0,0,1]}


def raster(path):
    # Figure 1a image in source PDF page 3. Axis lines located on the rendered native image.
    with fitz.open(path) as p:
        candidates=[z for z in p[2].get_images(full=True) if tuple(z[2:4])==(1975,1871)]
        assert len(candidates)==1
        item=candidates[0]
        png=p.extract_image(item[0])['image']
    im=np.asarray(Image.open(io.BytesIO(png)).convert('RGB')).astype(int)
    result={}
    y0,y1=426.5,31.5
    x0,x60=109.5,549.5
    # Restrict to colored curve cores near the title-free region; axes/end ticks are excluded.
    for arm,testmonths in [('green_TP_TC_NECC',[25.,28.,30.,33.,35.,46.,47.]),
                           ('blue_EP_NECC_positive_control',[3.,6.,9.])]:
        out=[]
        for m in testmonths:
            X=round(x0+(x60-x0)*m/60)
            yy=im[20:224,X-1:X+2]
            r,g,b=yy.transpose(2,0,1)
            if arm.startswith('green'):
                mask=(r<130)&(g-r>60)&(g-b>30)&(g>145)&(b>65)&(b<175)
            else:
                mask=(r<105)&(b-r>100)&(b-g>35)&(b>130)
            y=np.nonzero(mask)[0]+20
            assert len(y)>=2,(arm,m)
            c=float(np.median(y))
            # Pad 3 pixels on curve selection and each y-axis endpoint; pad both x and y separately in prose.
            s=(y0-c)/(y0-y1)
            bound=(y0+3-(float(y.min())-3))/(y0-y1)
            out.append({'month':m,'x_center':X,'y_median':c,'curve_survival':s,'conservative_upper':bound})
        result[arm]=out
    q=result['green_TP_TC_NECC']; blue=result['blue_EP_NECC_positive_control']
    assert max(x['conservative_upper'] for x in q if 24<x['month']<36)<float(Fraction(9,14))
    assert max(x['conservative_upper'] for x in q if 36<x['month']<48)<float(Fraction(8,14))
    assert max(abs(x['curve_survival']-1.) for x in blue)<.015
    return {'PDF_page':3,'embedded_image_xref':item[0],
            'image_dimensions':[im.shape[1],im.shape[0]],'axes_pixel_x_0_60':[x0,x60],'axes_pixel_y_0_1':[y0,y1],
            'risk_table_transcribed_months':[0,12,24,36,48,60],
            'green_risk':[14,10,9,9,8,5],
            'green_interval_censored_through_48':[0,0,0,0],
            'blue_risk_at_zero_12':[17,17],
            'blue_interval_censored_through_12':0,
            'ordinary_unweighted_flat_open_month_24_36':float(Fraction(9,14)),
            'ordinary_unweighted_floor_open_month_36_48':float(Fraction(8,14)),
            'axis_and_trace_upper_padding_pixels':3,'traces':result}


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--cache',type=Path,default=HERE/'source_cache')
    a.add_argument('--offline',action='store_true')
    flags=a.parse_args()
    sources=source_inputs(flags.cache,flags.offline)
    t=xlsx_rows(sources['tables_S1_S4'])
    out={'caption':caption(sources['supp_docx']),'Cox':cox(t),
         'publication_cohort':published_xml(sources['article_xml']),'balance':balance(t),
         'protocol_PDF_pages':read_pdf_pages(sources['protocol'],['October 12, 2023','R (version 4.4.2)']),
         'SAP_PDF_pages':read_pdf_pages(sources['SAP'],['October 12, 2023','R (version 4.4.4)','and March 31, 2026 were retrospectively enrolled','Date of pathological diagnosis']),
         'figure_1g_source_identifiability':design_ranks(),'Figure_1a_KM_risk_crosscheck':raster(sources['article_pdf'])}
    print(json.dumps(out,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
