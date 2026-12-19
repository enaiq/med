#!/usr/bin/env python3
"""Read-only reconstruction of histology-score summaries and public denominator controls."""
from argparse import ArgumentParser
from itertools import product
from math import comb
from fractions import Fraction
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen
from zipfile import ZipFile
from io import BytesIO
import json, re
from collections import Counter
from lxml import etree as ET
from openpyxl import load_workbook
from scipy.stats import t as student_t
import numpy as np
from PIL import Image

META={
  "article": {
    "filename": "PMC12187571.1.xml",
    "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12187571.1/PMC12187571.1.xml",
    "sha256": "692479b1441d93747fab8967cc4a53834612ff325339db8cc721e6936e38a061",
    "locator": "Figure 1E/K/M/N, final biomarker-results paragraph, data availability"
  },
  "methods": {
    "filename": "CAC2-45-702-s001.docx",
    "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12187571.1/CAC2-45-702-s001.docx",
    "sha256": "6e1df4c8f7717227027de518e6b9539ec34255149d1472399de9ff6d7b1a1b28",
    "locator": "IHC immunoreactivity scoring (two integer grades), statistics, Figure S4C"
  },
  "tables": {
    "filename": "CAC2-45-702-s002.xlsx",
    "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12187571.1/CAC2-45-702-s002.xlsx",
    "sha256": "9cae1d7abefbd6095ad0271e3fffb8e52a5cabfad96448608fc1514d72ee5186",
    "locator": "Supplementary Tables S3 / S4 / S5 / S9 / S10"
  },
  "figure": {
    "filename": "CAC2-45-702-g001.jpg",
    "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12187571.1/CAC2-45-702-g001.jpg",
    "sha256": "d4850b094d0a7e576d2844b15d7ba7418ed0e07829c2084a8b580dbff8460e22",
    "locator": "Raw 561×733 Figure 1, sections E / K / M"
  },
  "geo_sc": {
    "filename": "GSE273438_series.soft",
    "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE273438&targ=self&form=text&view=full",
    "sha256": "6a746404ba06228979095940f3a7bbd649ab25e0ccf32927f8ccc0a4b4bf16dd",
    "locator": "Series title/type; eight Series sample records"
  },
  "geo_array": {
    "filename": "GSE273441_series.soft",
    "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE273441&targ=self&form=text&view=full",
    "sha256": "769b3f899156726e095db87c4f3e15c4c92186356b14df4fbf6651c236d92d3b",
    "locator": "Series title/type; 16 Series sample records"
  },
  "geo_human": {
    "filename": "GSE263521_series.soft",
    "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263521&targ=self&form=text&view=full",
    "sha256": "0e51f06d64b97c487e7099a19c5dc5252f3c11189ccd1c0affdfe7a07d73eeb6",
    "locator": "Disclosed human scRNA subseries; individual IDs matched internally to S9, aggregate counts only"
  }
}
CONTROL_SCORE=np.array([15,30,5,22,11,14,10,19,14,7,9,23,13])
# Volumetric molecular and patient diagnostic boundaries are checked separately.
def fetch(key, local):
    s=META[key]
    if local:
        b=(local/s['filename']).read_bytes()
    else:
        req=Request(s['url'],headers={'User-Agent':'Public literature reproducibility audit'})
        with urlopen(req,timeout=40) as r:
            b=r.read()
    assert sha256(b).hexdigest()==s['sha256'],key
    return key,b

def txt(x):
    return ' '.join(''.join(x.itertext()).split())

def round_interval(raw):
    v=Fraction(raw)
    inc=Fraction(1,10**(len(raw.split('.')[1]) if '.' in raw else 0))
    return v-inc/2,v+inc/2

def hits(v,n,base_values):
    lo,hi=round_interval(v)
    smin=max(min(base_values)*n, (lo*n).__ceil__())
    smax=min(max(base_values)*n, (hi*n).__ceil__()-1)
    if smax<smin:return []
    bits=1
    for _ in range(n):
        bits=__import__('functools').reduce(int.__or__,(bits<<k for k in base_values))
    return [v for v in range(smin,smax+1) if (bits>>v)&1]

def endpoints(delta, baseline, top):
    vals=[(b-y)/(b-h) for b,h,y in product(baseline,top,delta)]
    return [round(min(vals),9),round(max(vals),9)]

def pixels(bs):
    i=Image.open(BytesIO(bs)).convert('RGB')
    assert i.size==(561,733)
    v=np.asarray(i).astype(int)
    # Native inclusive row/column indices; these boxes bracket the lone gray dot
    # above GIST, not the adjacent DSRCT bar, dots, text, or zero line.
    g_box=(216,222,473,480)
    gx0,gx1,gy0,gy1=g_box
    sample=v[gy0:gy1+1,gx0:gx1+1]
    gy,gx=np.where(sample.mean(axis=2)<225)
    assert len(gx)>0
    gd=(int(gx.min()+gx0),int(gx.max()+gx0),int(gy.min()+gy0),int(gy.max()+gy0))
    g_lo,g_hi=endpoints([gd[2]-1,gd[3]+1],[543,545],[462,464])
    g=[round(g_lo*12,6),round(g_hi*12,6)]
    assert 9<g[0]<=g[1]<12
    # Curve location at the labeled t=10 division and right endpoint t=12.
    # Axes for the right y-scale: 0% horizontal baseline and top 100%.
    c={}
    for t,(xl,xh) in {10:(493,497),12:(506,509)}.items():
        colors=v[480:512,xl:xh+1]
        r,j,b=colors[:,:,0],colors[:,:,1],colors[:,:,2]
        cond=((b-r)>12)&((j-r)>4)&((b-r)>np.maximum(5,(j-r)*1.15))&(r<220)
        yy,xx=np.where(cond)
        assert len(yy)>3
        yr=[int(yy.min()+480),int(yy.max()+480)]
        br=[round(q*100,6) for q in endpoints([yr[0]-1,yr[1]+1],[543,547],[474,477])]
        c[str(t)]={'native_x_range':[xl,xh], 'curve_detected_y':yr,'generous_sensitivity_percent_range':br}
    assert c['12']['generous_sensitivity_percent_range'][1]<c['10']['generous_sensitivity_percent_range'][0]
    return {'native_size':list(i.size),'k_dot_roi_xmin_xmax_ymin_ymax':g_box,'k_detected_dot_bbox':gd,
        'k_score_interval_with_padding':g,'k_y0_y12_calibration':[[543,545],[462,464]],
        'm_y0_y100_calibration':[[543,547],[474,477]],'m_sensitivity':c}

def geo(b):
    z=b.decode('utf-8')
    find=lambda k:[v.strip() for v in re.findall(fr'^!Series_{k}\s*=\s*(.+)$',z,re.M)]
    summary=find('summary')[0].lower()
    return {'title_suffix':('scRNA' if find('title')[0].endswith('[scRNA]') else 'Affymetrix'),
            'series_type':find('type'),
            'geo_count':len(find('sample_id')),
            'annotated_xenograft_summary':('xenograft' in summary),
            'linked_article_pmid':find('pubmed_id')}

def audit(raw):
    d=ET.fromstring(raw['article'])
    ps=[txt(p) for p in d.xpath('//body//p')]
    measurements=next(p for p in ps if p.startswith('Finally, we assembled the largest collection'))
    assert 'IRSmean = 10.5' in measurements
    assert '1' in measurements and '98%' in measurements and '100% sensitivity' in measurements
    getmean=lambda a:re.search(a+r'\s*=\s*(\d+(?:\.\d+)?)',measurements)[1]
    doczip=ZipFile(BytesIO(raw['methods']))
    doc=ET.fromstring(doczip.read('word/document.xml'))
    word={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    para=[' '.join(''.join(v.xpath('.//w:t/text()',namespaces=word)).split())
          for v in doc.xpath('//w:body/w:p',namespaces=word)]
    score_method=next(v for v in para if 'The final IRS was calculated as the product' in v)
    assert 'five grades' in score_method
    assert all(z in score_method for z in ('intensity','grade 0','3 ≡ strong','4 ≡ 80'))
    permitted=sorted(set(x*y for x in range(5) for y in range(4)))
    assert permitted==[0,1,2,3,4,6,8,9,12]
    workbook=load_workbook(BytesIO(raw['tables']),read_only=True,data_only=True)
    s5=list(workbook['Supplementary Table S5'].values)
    assert s5[2]==('Entity','Number of samples')
    cnt={k:v for k,v in s5[3:] if isinstance(v,int)}
    total=cnt.pop('Total number of samples')
    assert sum(cnt.values())==total==310 and len(cnt)==19
    gr={
      'DSRCT':('Desmoplastic Small Round Cell Tumor',getmean('IRSmean')),
      'CIC':('CIC-rearranged sarcoma',getmean('IRSCIC')),
      'BCOR':('BCOR-rearranged sarcoma',getmean('IRSBCOR')),
      'fpARMS':('Alveolar rhabdomyosarcoma (fusion-positive)',getmean('IRSfp‐ARMS'))}
    result={}
    for k,(name,v) in gr.items():
        n=cnt[name]
        lo,hi=round_interval(v)
        allowed=hits(v,n,permitted)
        first=next(j for j in range(1,80) if hits(v,j,permitted))
        result[k]={'table_S5_specimens':n,'n_source_row_1_indexed': next(i+1 for i,row in enumerate(s5) if row[0]==name),
                   'printed_mean':v,'total_score_compatible_range': [float(lo*n),float(hi*n)],
                   'attainable_integer_totals':allowed,
                   'compatible_n_not_exceeding_published_group':[j for j in range(1,n+1) if hits(v,j,permitted)],
                   'minimum_compatible_n':first}
    assert not result['CIC']['compatible_n_not_exceeding_published_group']
    assert not result['fpARMS']['compatible_n_not_exceeding_published_group']
    assert result['DSRCT']['attainable_integer_totals'] and result['BCOR']['attainable_integer_totals']==list(range(3))
    # IRS_BCOR is reported as 0 (no decimals); valid score totals under integer rounding
    # are 0, 1, or 2 for n=6 with an upper endpoint of 0.5 excluded.
    joint=[k for k in range(1,13) if hits(gr['CIC'][1],cnt[gr['CIC'][0]]*k,permitted)
                 and hits(gr['fpARMS'][1],cnt[gr['fpARMS'][0]]*k,permitted)]
    s3=list(workbook['Supplementary Table S3'].values)
    selected=[(r[0],float(r[1]),float(r[2])) for r in s3 if isinstance(r[1],(int,float)) and isinstance(r[2],(int,float))]
    p=np.asarray([r[1] for r in selected]); rr=np.asarray([r[2] for r in selected])
    valid=(abs(rr)<1)
    r32=rr[valid]; p32=p[valid]
    pv=2*student_t.sf(abs(r32)*np.sqrt(30/(1-r32*r32)),30)
    same=int(np.isclose(p32,pv,rtol=1e-8,atol=0).sum())
    assert selected and len(selected)==5500 and np.all(p < .05) and np.all(abs(rr)>.30)
    s4=list(workbook['Supplementary Table S4'].values)
    s4t={(r[0],float(r[1]),float(r[2])) for r in s4 if isinstance(r[1],(int,float)) and isinstance(r[2],(int,float))}
    names_s4=[str(r[0]).strip() for r in s4[4:] if r[0]]
    top100=sorted(selected,key=lambda row:-row[2])[:100]
    top100_no_self=[q for q in top100 if abs(q[2])<1]
    s10=list(workbook['Supplementary Table S10'].values)
    drows=[(i+1,r[k],r[k+1],r[k+2]) for i,r in enumerate(s10) for k in (0,4) if r[k] and
                 any(t in str(r[k]).lower() for t in ('desmoplas','dsrct'))]
    s9=list(workbook['Supplementary Table S9'].values)
    sc=[r for r in s9[3:] if r[0] and str(r[3]).lower().startswith('scrna')]
    donor=[str(r[2]).split(' patient')[0].strip() for r in sc]
    normalized=[re.sub(r'(?i)[ _-]*pc$','',n).strip().lower() for n in donor]
    srna_ids=set(re.findall(r'^!Series_sample_id\s*=\s*(GSM\d+)',raw['geo_human'].decode(),re.M))
    sc_keys=set(str(r[1]).strip() for r in sc)
    assert len(sc)==len(sc_keys)==len(srna_ids)==len(sc_keys&srna_ids)==11
    assert len(set(normalized))==4
    pub_avail=next(txt(x) for x in d.xpath('//back//sec') if 'The microarray data are deposited' in txt(x))
    assert all(v in pub_avail for v in ('GSE273438','GSE273441'))
    methyl_im=Image.open(BytesIO(doczip.read('word/media/image4.png')))
    assert methyl_im.size==(1428,1814)
    return {'source_sha256':{k:sha256(b).hexdigest() for k,b in raw.items()},
        'single_score_support':permitted,'means_lattice':result,
        'fictional_constant_assessments_per_sample_that_make_both_means_feasible_1_through_12':joint,
        'score_10_possible_if_two_scores_averaged': any(x+y==20 for x,y in product(permitted,repeat=2)),
        'figure_pixel_control':pixels(raw['figure']),
        'above_threshold_grid_inclusively':{str(v):[i for i in permitted if i>=v] for v in (10,12)},
        'above_threshold_grid_strictly':{str(v):[i for i in permitted if i>v] for v in (10,12)},
        'clinical_counts_control':{'case_specimens':cnt['Desmoplastic Small Round Cell Tumor'],
          'comparison_specimens':total-cnt['Desmoplastic Small Round Cell Tumor'],'comparison_groups':len(cnt)-1,
          'control_false_positives_compatible_with_printed_98_percent_specificity':[
            f for f in range(250) if Fraction(975,1000)<=Fraction(249-f,249)<Fraction(985,1000)],
          'GIST_specimens':cnt['Gastrointestinal stromal tumor'],'U_two_sided_exact_min_n4_each':round(2/comb(8,4),9)},
        'S4C_negative_control':{'digitized_comparison_group_row_n':CONTROL_SCORE.tolist(),'sum':int(CONTROL_SCORE.sum()),
          'embedded_image_sha256':sha256(doczip.read('word/media/image4.png')).hexdigest()},
        'S3_S4_positive_controls':{'positive_r':int((rr>0).sum()),'negative_r':int((rr<0).sum()),
          'pearson_n32_rows_checked':int(valid.sum()),'pearson_n32_p_values_match_with_rtol_1e-8':same,
          's4_bulk_nonempty_gene_rows':len(names_s4),'s4_bulk_complete_signature_rows':len(s4t),
          'top_100_positive_rows_with_absolute_r_1':100-len(top100_no_self),
          'match_all_top_100_except_perfect_abs_r':s4t==set(top100_no_self),
          'identical_triples_in_s3':len(s4t&set(selected))},
        'accession_provenance':{'geo_scRNA_named_under_microarray':geo(raw['geo_sc']),
          'geo_expression_array':geo(raw['geo_array']),
          'S10_explicit_human_DSRCT_row_count':len(drows),
          'S9_human_specimen_count':len(sc),
          'S9_same_ids_in_human_scRNA_subseries':len(sc_keys&srna_ids),
          'S9_distinct_case_labels':len(set(donor)),
          'S9_after_treatment_label_normalization_distinct_donors':len(set(normalized))}
    }

def main():
    p=ArgumentParser()
    p.add_argument('--source-dir',type=Path,help='use seven frozen official source files')
    a=p.parse_args()
    with ThreadPoolExecutor(max_workers=7) as p:
        raw=dict(p.map(lambda v:fetch(v,a.source_dir),META))
    print(json.dumps(audit(raw),ensure_ascii=False,indent=2,sort_keys=True))

if __name__=='__main__':
    main()
