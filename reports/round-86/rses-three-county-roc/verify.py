#!/usr/bin/env python3
"""RSES public-file audit. Python 3.10+, NumPy, SciPy, OpenPyXL, PyMuPDF, Pillow.

python verify.py [--source-dir DIR] > rerun.json
Inputs contain published aggregates and printed figures only. The script emits
aggregate results; registry HTML is checked by its stable displayed labels.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from hashlib import sha256
from html import unescape
from io import BytesIO
from itertools import product
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import fitz
import numpy as np
from openpyxl import load_workbook
from PIL import Image
from scipy.stats import binomtest, chi2

B='https://pmc-oa-opendata.s3.amazonaws.com/'
DATA={
 'li_xml': ('PMC8360639.1.xml', B+'PMC8360639.1/PMC8360639.1.xml',
            'e32eb44adb732912573a722418fea1a4da6292104d87b74bcd875781318dba5e'),
 'li_pdf': ('PMC8360639.1.pdf', B+'PMC8360639.1/PMC8360639.1.pdf',
            '728cd40497273acf2c44c0eb518221ca9ae7d41fa58d1ad8d4e752c1d97abfcb'),
 'li_tables': ('CAC2-41-715-s002.xlsx', B+'PMC8360639.1/CAC2-41-715-s002.xlsx',
              '8b0a1919db46fedd2d9bc76953a512c2c5e41540fd9f7c5b2a463fa6c768f4a1'),
 'li_sroc': ('CAC2-41-715-s001.docx', B+'PMC8360639.1/CAC2-41-715-s001.docx',
             '1943b42935388cd8b8cdbf8adacf872af11db12c8d737f5ec04bc98da662240e'),
 'zeng': ('PMC7686770.1.xml', B+'PMC7686770.1/PMC7686770.1.xml',
          'bc940264fb767e4eb9b83ac9fde5634e53de9e9f1a1653c5a8b2f3ccb3a772b2'),
 'jiang': ('PMC11062607.1.pdf', B+'PMC11062607.1/PMC11062607.1.pdf',
           'a4dbcc18e468a1a187d724acf92810fee16252420c4f1cf912661923cb75bb96'),
 'registry': ('who-16008577.html','https://trialsearch.who.int/Trial2.aspx?TrialID=ChiCTR-EOR-16008577',None)
}


def get(keyval, directory):
    k,(name,url,h)=keyval
    if directory:
        data=(directory/name).read_bytes()
    else:
        for i in range(3):
            try:
                with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=16) as f:
                    data=f.read()
                break
            except OSError:
                if i==2:
                    raise
    if h:
        assert sha256(data).hexdigest()==h, name
    return k,data


def text(x):
    return ' '.join(''.join(x.itertext()).split())


def xml_table(x, ident):
    return [[text(k) for k in r] for r in x.findall('.//table-wrap[@id="'+ident+'"]//tr')]


def leading(x):
    return int(re.match(r'\s*[\d,]+', str(x)).group().replace(',',''))


def rnd(a,n):
    return Decimal(str(a)).quantize(Decimal(1).scaleb(-n),rounding=ROUND_HALF_UP)


def infer_count(sens, p):
    vals=[i for i in range(p+1) if abs(100*Fraction(i,p)-Fraction(str(sens))) <= Fraction(5,100)]
    # One-decimal display cell may exhibit two-stage rounding. At worst the
    # immediately nearest integer is selected; enforce a sub-.1pp residual and
    # verify reconstructed counts with county sums and other printed cells.
    if not vals:
        candidates=[i for i in range(p+1) if abs(100*Fraction(i,p)-Fraction(str(sens))) < Fraction(1,10)]
        assert len(candidates)==1,(sens,p,candidates)
        return candidates[0]
    assert len(vals)==1,(sens,p,vals)
    return vals[0]


def pct(fr):
    return float(100*fr)


def reconstruct(rows,n,p, mode):
    rows=list(rows)
    assert len(rows)==18
    out={}
    all_errors=[]
    for k,row in enumerate(rows):
        label=row[1] or row[0]
        threshold=re.search(r'Score (\d+)',label)
        idx=int(threshold.group(1)) if threshold else -1
        assert idx==k-1
        h=leading(row[2])
        frac=Fraction
        p_show=tuple(float(v) if str(v)!='NA' else None for v in row[3:])
        showSe,showSp,showPPV,showNPV,showNNS,showTotal,showCase=p_show
        tp=infer_count(showSe,p)
        fp=h-tp
        tn=n-p-fp
        fn=p-tp
        assert min(fp,tn,fn)>=0
        cost=(Decimal('1.05')+(0 if idx==-1 else 2))*n+Decimal('47.87')*h
        obs={
            'cohort_n':n,'cohort_events':p,'high_n':h,'tp':tp,'fp':fp,'tn':tn,'fn':fn,
            'percent_endoscopies':pct(frac(h,n)),
            'sensitivity_pct':pct(frac(tp,p)),'specificity_pct':pct(frac(tn,n-p)),
            'PPV_pct':pct(frac(tp,h)),'NPV_pct':pct(frac(tn,n-h)) if n-h else None,
            'NNS_exact':h/tp,'cost_model_USD':float(cost),
            'cost_per_case_dividing_printed_total_USD':showTotal*1000/tp,
            'cohort_event_yield_pct':pct(frac(tp,n)),
        }
        targets=[obs[f] for f in ('sensitivity_pct','specificity_pct','PPV_pct','NPV_pct','NNS_exact')]
        targets.extend([obs['cost_model_USD']/1000,showTotal/tp])
        names=['sensitivity_pct','specificity_pct','PPV_pct','NPV_pct','NNS',
               'total_cost_thousand_USD','cost_per_case_thousand_USD']
        for nm,a,b,tol in zip(names,p_show,targets,[.05,.05,.05,.05,.5,.005,.005]):
            if a is None and b is None:
                continue
            assert a is not None and b is not None
            # Published rounded unit costs and a rounded total are different
            # checks. A small per-cell deviation is expected in modeled totals.
            if abs(a-b)>tol+1e-7:
                all_errors.append({'threshold':idx,'column':nm,'printed':a,'computed':b})
        out[idx]=obs
    assert out[-1]['tp']==p and out[-1]['high_n']==n
    return out,all_errors


def data_stats(cohorts):
    d={}
    for key,table in cohorts.items():
        a=[]
        for t in range(17):
            s=table[t];r=table.get(t+1,{'tp':0,'high_n':0})
            h=s['high_n']-r['high_n'];p=s['tp']-r['tp']
            assert 0<=p<=h
            a.append([h,p])
        P=table[-1]['tp'];N=table[-1]['high_n']-P
        neg_seen=rank=ties=0
        for h,p in a:
            rank+=p*neg_seen; ties+=p*(h-p); neg_seen+=h-p
        assert sum(t[1] for t in a)==P and neg_seen==N
        d[key]={'bins_integer_floor_0_to_15_and_ge16_h_n_and_events':a,
                'binned_tie_credit_AUC':(rank+ties/2)/(P*N),
                'within_bin_unconstrained_AUC_bounds':[rank/(P*N),(rank+ties)/(P*N)]}
    return d


def conditional_bounds(d):
    order=('cixian_SDA','linzhou_SDA','wuwei_SDA')
    source=[d[k]['bins_integer_floor_0_to_15_and_ge16_h_n_and_events'] for k in order]
    e=[b[1] for b in d['pooled_ESCC']['bins_integer_floor_0_to_15_and_ge16_h_n_and_events']]
    feasible=[]
    for cuts in product(range(17),repeat=3):
        high=SDA=elo=ehi=0
        for i,ncase in enumerate(e):
            selected=unselected=0
            for s,t in zip(source,cuts):
                n,p=s[i]
                if i>=t:
                    high+=n; selected+=p
                else:
                    unselected+=p
            assert ncase<=selected+unselected
            SDA+=selected
            elo+=max(0,ncase-unselected)
            ehi+=min(ncase,selected)
        feasible.append({'cutoffs_Cixian_Linzhou_Wuwei':cuts,'endoscopies':high,
                         'SDA':SDA,'ESCC_range':[elo,ehi]})
    def best(fn):
        v=[r for r in feasible if fn(r)]
        m=min(r['endoscopies'] for r in v)
        return [r for r in v if r['endoscopies']==m]
    return {'integer_cutoff_triples':len(feasible),
            'all_8':next(r for r in feasible if r['cutoffs_Cixian_Linzhou_Wuwei']==(8,8,8)),
            'same_study_minimum_both_strict_gt_90pct':
                best(lambda r:r['SDA']>=216 and r['ESCC_range'][0]>=47),
            'same_study_minimum_keep_published_detections':
                best(lambda r:r['SDA']>=221 and r['ESCC_range'][0]>=49),
            'same_study_minimum_SDA_alone_strict_gt_90pct':
                best(lambda r:r['SDA']>=216),
            'cost_difference_per_602_exams_under_reference_cost_USD':float(602*Decimal('47.87'))}


def imgstats(raw, axis, table):
    r,g,b=np.array(Image.open(BytesIO(raw)).convert('RGB')).astype(np.int16).transpose(2,0,1)
    blue=(b-r>18)&(b-g>12)&(r<215)
    x0,x1,y0,y1=axis
    pix=[]
    for x in range(x0+3,x1-3):
        yy=np.flatnonzero(blue[y0:y1+1,x])+y0
        if yy.size:
            pix.append((x,float(np.median(yy)),int(yy.min()),int(yy.max())))
    q=np.array(pix)
    assert q.shape[0]==x1-x0-6
    xx=(q[:,0]-x0)/(x1-x0); yy=(y1-q[:,1])/(y1-y0)
    x=np.r_[0,xx,1];y=np.r_[0,yy,1]
    area=float(np.sum(np.diff(x)*(y[:-1]+y[1:])/2))
    r={'axes_native_px_x0_x1_y0_y1':list(axis),'blue_columns':len(q),
       'axis_center_expanded_uncertainty_each_axis_pixels':3,
       'image_area_approx':round(area,7),'tests':[]}
    for f,t,direction in [(0.55,8,'figure_has_larger_FPR_but_smaller_TPR'),
                          (0.03,14,'figure_has_smaller_FPR_but_larger_TPR')]:
        u=x0+f*(x1-x0)
        w=q[abs(q[:,0]-u)<=2]
        assert len(w)>=3
        xf=((w[:,0].min()-x0-3)/(x1-x0),(w[:,0].max()-x0+3)/(x1-x0))
        yf=((y1-3-w[:,3].max())/(y1-y0),(y1+3-w[:,2].min())/(y1-y0))
        src=table[t]
        TPR=src['tp']/src['cohort_events']
        FPR=src['fp']/(src['cohort_n']-src['cohort_events'])
        if t==8:
            assert xf[0]>FPR and yf[1]<TPR
        else:
            assert xf[1]<FPR and yf[0]>TPR
        r['tests'].append({'direction':direction,'target_plot_FPR':f,'table_threshold':t,
                           'table_TPR':TPR,'table_FPR':FPR,
                           'plot_median_TPR':float((y1-np.median(w[:,1]))/(y1-y0)),
                           'plot_band_FPR_with_axis_uncertainty':list(map(float,xf)),
                           'plot_band_TPR_with_axis_uncertainty':list(map(float,yf))})
    return r


def registry(source):
    html=source.decode(errors='replace')
    def val(k):
        a=re.search(r'<span[^>]+id="'+k+r'"[^>]*>(.*?)</span>',html,re.I|re.S)
        return ' '.join(unescape(re.sub('<[^>]+>',' ',a.group(1))).split())
    base='DataList3_ctl01_'
    checked={f:val(base+l) for f,l in {
        'identifier':'TrialIDLabel','registered':'Date_registrationLabel',
        'first_enrolled':'Date_enrollementLabel','title':'Scientific_titleLabel'}.items()}
    checked['primary_outcome']=val('DataList12_ctl01_Outcome_NameLabel')
    checked['secondary_text']=val('DataList14_ctl01_Outcome_NameLabel')
    assert checked['identifier']=='ChiCTR-EOR-16008577' and checked['primary_outcome']=='mortality rate;'
    return checked


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--source-dir',type=Path)
    args=a.parse_args()
    with ThreadPoolExecutor(max_workers=7) as pool:
        p=dict(pool.map(lambda x:get(x,args.source_dir), DATA.items()))
    li=ET.fromstring(p['li_xml'])
    zeng=ET.fromstring(p['zeng'])
    table3=xml_table(li,'cac212186-tbl-0003')
    wb=load_workbook(BytesIO(p['li_tables']),read_only=True,data_only=True)
    stages={}
    err={}
    options={
        'pooled_ESCC':(table3[2:],26618,52),
        'pooled_SDA':(list(wb['Sheet3'].values),26618,239),
        'cixian_SDA':(list(wb['Sheet4'].values),6910,70),
        'linzhou_SDA':(list(wb['Sheet5'].values),9766,105),
        'wuwei_SDA':(list(wb['Sheet6'].values),9942,64),
    }
    for k,(raw,n,events) in options.items():
        if k=='pooled_ESCC':
            raw=[raw[0][:1]+[None]+raw[0][1:],*raw[1:]]
        else:
            raw=[raw[3],*raw[5:22]]
        stages[k],err[k]=reconstruct(raw,n,events,k)
    county_cross=0
    for idx in range(-1,17):
        for x in ['high_n','tp','fp','tn','fn']:
            assert sum(stages[k][idx][x] for k in ('cixian_SDA','linzhou_SDA','wuwei_SDA'))==stages['pooled_SDA'][idx][x]
            county_cross+=1
    stats=data_stats(stages)

    pdf=fitz.open(stream=p['li_pdf'],filetype='pdf')
    fig2=pdf.extract_image(pdf[5].get_images()[0][0])['image']
    assert sha256(fig2).hexdigest()=='b66024753a341327cb9f20960c3e6cd4599bf335b3667745afd23489e19bb6e9'
    fig3=pdf.extract_image(pdf[6].get_images()[0][0])['image']
    assert sha256(fig3).hexdigest()=='d6398e0d1911c2ba30c81c50328b4f072de637f83787c5637ca190a32b9b9c13'
    docx=ZipFile(BytesIO(p['li_sroc']))
    sfig=docx.read('word/media/image1.tiff')
    assert sha256(sfig).hexdigest()=='91a2b1304f595a6539b3375a6932adb6d73d949ae0616d7cb8f1669aa509dbb2'
    pictures={
      'ESCC_Figure_2A':imgstats(fig2,(185,691,56,563),stages['pooled_ESCC']),
      'SDA_Supp_Figure_S1':imgstats(sfig,(229,953,47,772),stages['pooled_SDA'])
    }
    assert round(pictures['ESCC_Figure_2A']['image_area_approx'],2)==.80
    assert round(pictures['SDA_Supp_Figure_S1']['image_area_approx'],2)==.78
    zz=xml_table(zeng,'Tab2')
    z={'endoscopies':leading(next(r[2] for r in zz if r[0]=='All subjects under endoscopy')),
       'EC':leading(next(r[2] for r in zz if r[0]=='EC')),
       'SDA':leading(next(r[2] for r in zz if r[0]=='Positive esophageal lesions'))}
    assert z=={'endoscopies':26633,'EC':52,'SDA':239}
    j=fitz.open(stream=p['jiang'],filetype='pdf')
    row=next(v for v in j[5].get_text('blocks') if 'Chen et al (2021) (19)' in v[4])[4]
    assert '89,649/910' in row and '0.71 (0.69–0.72)' in row and ('0.001' in row)
    summary={
        'li_PMC':'PMC8360639','li_DOI':'10.1002/cac2.12186',
        'county_additive_positive_control_num_checks':county_cross,
        'bins':stats,
        'count_data_and_cutoff_operating_points':{
          k:{str(t):v[t] for t in [-1,8,9,10,14,16]} for k,v in stages.items()},
        'table_display_numeric_checks':err,
        'figures_monotonicity_certificates':pictures,
        'center_integer_threshold_frontier':conditional_bounds(stats),
        'same_parent_trial_zeng_results':z,
        'test_fixed_threshold_8_independent_binomial_intervals_95_only':{
          k:list(binomtest(x[8]['tp'],x[8]['cohort_events']).proportion_ci()) for k,x in stages.items()},
        'jiang_2024_printed_3y_validation_row':{
            'cohort_n':89649,'ESCC_baseline_through_3y':910,'C_stat':.71,'CI':[.69,.72],
            'HL_recalibrated_P_less_than':.001},
        'public_ictRP_protocol':registry(p['registry']),
        'conditional_standard_HL_8df_pvalues':
            {k:float(chi2.sf(x,8)) for k,x in [('all',9.43),('Cixian',15.15),('Linzhou',3.08),('Wuwei',2.92)]},
    }
    print(json.dumps(summary,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
