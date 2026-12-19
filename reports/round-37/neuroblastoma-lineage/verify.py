#!/usr/bin/env python3
"""Neuroblastoma public source audit. No individual records or modeled patient traces."""
import argparse
import hashlib
import io
import itertools
import json
import math
import re
import statistics
import subprocess
import unicodedata
from collections import Counter
from fractions import Fraction
from pathlib import Path

import fitz
from lxml import etree
from PIL import Image

base=Path(__file__).resolve().parent
v=json.loads((base/'source-values.json').read_text())

def flatten(s):
    return re.sub(r'\s+','',unicodedata.normalize('NFKC',s))

def expect(s,*args):
    t=flatten(s)
    for a in args:
        assert flatten(a) in t,a

def pdf_text(filename,p0,p1=None):
    return subprocess.check_output(['pdftotext','-f',str(p0),'-l',str(p1 or p0),'-layout',str(filename),'-'],text=True)

def raw_source_check(d):
    for rec in json.loads((base/'sources.json').read_text()):
        if rec.get('strict_bytes'):
            source=d/rec['file']
            blob=source.read_bytes()
            if hashlib.sha256(blob).hexdigest()!=rec['sha256']:
                alternative=rec.get('identical_decoded_RGB')
                assert alternative,source
                img=Image.open(io.BytesIO(blob)).convert('RGB')
                assert list(img.size)==alternative['dimensions'],source
                assert hashlib.sha256(img.tobytes()).hexdigest()==alternative['sha256'],source
    c=pdf_text(d/'cn2019.pdf',22,23)
    p=pdf_text(d/'cn2022.pdf',2,3)
    q=pdf_text(d/'nhc2025-original.pdf',309,310)
    expect(c,'原发肿瘤 INSS 分期为 1、2、或 3','<18   除 GN 或 GNB 混杂','扩增      -      -    高危')
    expect(p,'2. INRG 治疗前分期和危险度分层','原发肿瘤可以是 1、2 或','扩增         任何          任何          中危','12≤年龄<18')
    expect(q,'10%以下','MIBG 扫描骨和骨髓显像阴性','原发肿瘤可以是 L1 或 L2','53-2 国际神经母细胞瘤危险度分组','扩增 高危')
    med=d/'mediastinum.pdf'
    r=pdf_text(med,2,5)
    expect(r,'例行自体造血干细胞移植，9 例放疗','50 例患儿中有 3',
        '93.3%。5 年 EFS 为 81.05%','危分别为 100%、92.3%、87.5%、64.3%',
        '14 例高危患儿','节细胞NB混合型     16（32）   93.75     —        92.59',
        '0            27（54）   92.59','14）   85.71','7 例（18%）')
    # Twice independently recover exact publisher image bytes from the PDF stream.
    with fitz.open(med) as doc:
        page=doc[2]
        needed=[row[0] for row in page.get_images(full=True) if tuple(row[2:4])==(1320,459)]
        assert len(needed)==1
        b=doc.extract_image(needed[0])['image']
        assert b==(d/'mediastinum-fig1.png').read_bytes()
    doc=etree.parse(str(d/'cog2012-pm.xml'))
    tt=' '.join(doc.xpath('//body//text()'))
    expect(tt,'≤16 ml in volume','≦65 ml','at least 25% cystic','did not cross the midline')
    expect(' '.join(doc.xpath('//abstract//text()')),
           '87 eligible patients were enrolled','83 elected observation','4 chose immediate surgery','97.7±2.2%')
    src=etree.parse(str(d/'supporting-pubmed-r37.xml'))
    abstracts={x.xpath('string(.//PMID)'):' '.join(x.xpath('.//AbstractText//text()')) for x in src.xpath('//PubmedArticle')}
    expect(abstracts['32639845'],'1,172 patients','359','0.45 ± 0.02','0.37 ± 0.03','P = .004')
    expect(abstracts['34319759'],'4,832','94.9% ± 0.8%','95.8% ± 0.8%')
    expect(abstracts['25810376'],'P = 0.49','P = 0.008')
    return b

def label(row,age):
    stage,ages=row[1:3]
    return {'any': True,'<18':age<18,'>=18':age>=18,'<12':age<12,'12–<18':12<=age<18,'12–18_inclusive':12<=age<=18}[ages]

def evaluate_scheme(rows,key):
    stage,age,*rest=key
    return tuple(sorted({r[-1] for r in rows
          if stage in r[1].split('/') and label(r,age) and all(a==b or b=='any' for a,b in zip(rest,r[3:-1]))}))

def classifiers():
    cfg=v['classifier']
    orig=cfg['cohn_2009_permitted_figure2_17_physical_lines']
    clone=lambda:[r.copy() for r in orig]
    yy19,yy22,yy25=clone(),clone(),clone()
    for r in yy22:
        if r[0]=='K':r[-1]='intermediate'
    yy25=[r for r in yy25 if r[0]!='J']
    for r in yy25:
        if r[0]=='I':r[2]='<18'
    cases=[c for c in itertools.product(('L1','L2','M','MS'),cfg['age_representatives_months'],
           ('ordinary','special'),('diff','poor'),('NA','Amp'),('no','yes'),('dip','hyper'))
           if not (c[0]=='MS' and c[1]>=18)]
    versions=[orig,yy19,yy22,yy25]
    comp=Counter()
    for row in cases:
        f=[evaluate_scheme(x,row) for x in versions]
        comp[('original_unassigned' if not f[0] else ('same' if len(set(f))==1 else 'differs'))]+=1
    k=('L1',12,'ordinary','diff','Amp','no','dip')
    gap=('L2',12,'ordinary','diff','Amp','no','dip')
    norm=[{r[0]:r[-1] for r in a} for a in versions]
    match=[sum(k in d and d[k]==val for k,val in norm[0].items()) for d in norm]
    incl=[r.copy() for r in yy19]
    for r in incl:
        if r[0]=='J':r[2]='12–18_inclusive'
    stage=v['classifier']['stage_counterexample']
    stage_china = stage['age_months'] < 18 and set(stage['sites']).issubset({'skin','liver','bone_marrow'})
    stage_original=stage_china and stage['marrow_tumor_pct']<10 and stage['osseous_and_marrow_MIBG_negative']
    return {'order':['INRG_2009','NHC_2019','CCCG_2022','NHC_2025'],
      'physical_rows':[len(o) for o in versions],
      'line_label_matches_to_INRG_with_unmerged_labels':match,
      'grid_is_equivalence_classes_not_frequency':dict(comp),
      'L1_amplification_witness':[evaluate_scheme(s,k) for s in versions],
      'L2_under18_amplification_printed_table_coverage':[evaluate_scheme(s,gap) for s in versions],
      'if_2019_12_through_18_inclusive_M_at_18_diploid_noamp':
      evaluate_scheme(incl,('M',18,'ordinary','diff','NA','no','dip')),
      'MS_literal_stage_witness_printed_china_rule_or_full_original':[stage_china,stage_original]}

def closes(native_n,printed_pct,shown_dp):
    target=Fraction(str(printed_pct))/100
    delta=Fraction(1,200*10**shown_dp)
    lo,hi=(target-delta,target+delta)
    solutions=set()
    # For the checked >90% targets, ≥2 total events imply S ≤ (n−2)/n < lower end.
    assert Fraction(native_n-2,native_n) < lo
    if lo<=1<hi:solutions.add((0,0))
    for size in range(1,native_n+1):
        if lo <= Fraction(size-1,size) < hi:
            solutions.add((size,1))
    return {'maximum_after_any_event_pct':float(100*Fraction(native_n-1,native_n)),
       'maximum_after_two_events_pct':float(100*Fraction(native_n-2,native_n)),
       'rounding_bounds_pct':[float(100*lo),float(100*hi)],
       'one_event_risk_set_witnesses':sorted(solutions)}

def plot_measure(b):
    img=Image.open(io.BytesIO(b)).convert('RGB')
    assert img.size==(1320,459)
    z=v['zhao_2026']
    result={}
    for key in ('os','efs'):
        x0,y_top,y_bottom,x_last=z['figure_axes_xyz'][key]
        x_a,x_b=z['figure_terminal_x_windows'][key]
        y_a,y_b=z['figure_y_windows'][key]
        def is_pink(x,y):
            r,g,b=img.getpixel((x,y))
            return r>140 and g<120 and 45<b<180
        h=Counter(y for x in range(x_a,x_b+1) for y in range(y_a,y_b+1) if is_pink(x,y))
        center=statistics.median(y for y,n in h.items() if n>=0.9*(x_b-x_a+1))
        y2p=lambda y:100*(y_bottom-y)/(y_bottom-y_top)
        result[key]={'y_pixel':center,'x_interval':[x_a,x_b],'approx_pct':round(y2p(center),5),
             'reading_sensitivity_minus_plus_2px_pct':[round(y2p(center+2),5),round(y2p(center-2),5)]}
    return result

def main(b=None):
    z=v['zhao_2026']; x=v['nuchtern']; comp=v['comparison']; w=v['resection']
    out={'classifier':classifiers(),
     'mediastinum':{
       'high_risk_printed_OS':closes(z['high_risk_n'],z['high_risk_os_pct'],1),
       'mixed_histology_printed_OS':closes(z['pathology_mixed_n'],z['pathology_mixed_os_pct'],2),
       'three_single_drop_adjacent_risk_sets':{'12':100*11/12,'13':100*12/13,'14':100*13/14},
       'age_under_18_months_positive_control':closes(z['age_u18_n'],z['age_u18_os_pct'],2),
       'conspicuous_92_59_match_in_other_row':100*25/z['idrf_0_n'],
       'nodular_fraction_percent':100*z['nodular_n']/z['study_total'],
       'minimum_difference_HSCT_count':z['subset_hsct']-z['whole_hsct'],
       'high_risk_EFS_count_like_fingerprint_pct':100*9/z['high_risk_n'],
       'figure_read':plot_measure(b) if b is not None else v['frozen_native_image_result'],
       'mid_risk_OS_difference_vs_COG_PP':[round(comp['zhao_mid_risk_five_year_os']-d[1],3) for d in comp['irwin_five_year_OS']]},
     'other_source_controls':{
      'holmes_groups_close':sum(w['holmes_2020_groups'])==w['holmes_2020_n_all'],
      'holmes_5year_OS_difference_in_points':round((w['holmes_2020_5year_OS'][0]-w['holmes_2020_5year_OS'][1])*100,4),
      'nuchtern_groups_close':x['immediate_resection']+x['observation_started']==x['highest_level_aggregate_before_selection'],
      'percent_observed_avoiding_resection':100*(x['observation_started']-x['eventual_observation_resection'])/x['observation_started'],
      'volumes_at_printed_round_sphere_equivalents_ml':[math.pi/6*d**3 for d in x['reported_sphere_equivalents_cm']],
      'ellipsoid_diameters_cm':x['ellipsoid_witness_cm'],
      'ellipsoid_volume_ml':math.pi/6*math.prod(x['ellipsoid_witness_cm'])}}
    return out

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--raw-dir',type=Path)
    args=a.parse_args()
    b=raw_source_check(args.raw_dir) if args.raw_dir else None
    print(json.dumps(main(b),indent=2,ensure_ascii=False))
