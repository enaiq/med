#!/usr/bin/env python3
"""Audit the published ALARM count/denominator constraints; standard-library only."""
import argparse
from itertools import product
import json, hashlib
from math import erfc, sqrt
from pathlib import Path
from xml.etree import ElementTree as ET

HERE=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--xml',type=Path,help='Provide PMC11279308.1.xml to check the transcribed original tables')
p.add_argument('--fig5',type=Path,help='Optional original gr5.jpg pixel cross-check (Pillow)')
p.add_argument('--raw-dir',type=Path,help='Optional check of frozen original artifact hashes')
args=p.parse_args()
data=json.loads((HERE/'alarm-source.json').read_text())
cohorts=data['cohorts']
sources=data['source_tags']
z=1.96

def yates(a,b,c,d):
    t=((a,b),(c,d))
    rs=[sum(r) for r in t]
    cs=[a+c,b+d]
    n=sum(rs)
    val=sum(max(0,abs(t[i][j]-rs[i]*cs[j]/n)-.5)**2/(rs[i]*cs[j]/n) for i,j in product(range(2),repeat=2))
    return val,erfc(sqrt(val/2))

def rounded(v,k=3):
    return f'{v:.{k}f}'

def interval(p,n):
    e=z*sqrt(p*(1-p)/n)
    return [max(0,p-e),min(1,p+e)]

def wilson(p,n):
    f=1+z*z/n
    m=(p+z*z/(2*n))/f
    e=z*sqrt((p*(1-p)+z*z/(4*n))/n)/f
    return [m-e,m+e]

def int_hits(x,n):
    return [k for k in range(n+1) if rounded(k/n)==x]

sex=data['sex']
inf=sex['all']['men_cases']-sex['discovery']['men_cases']-sex['external']['men_cases']
assert inf==13==cohorts['internal']['cases']
cases_all=sum(c['cases'] for c in cohorts.values())
controls_all=sum(c['noncases'] for c in cohorts.values())
sr={}
for g,d in sex.items():
    nc=cases_all if g=='all' else cohorts[g]['cases']
    nn=controls_all if g=='all' else cohorts[g]['noncases']
    a=d['men_cases']
    a_alt=inf if g=='internal' else a
    b=d['men_noncases']
    pv0=yates(a,nc-a,b,nn-b)[1]
    pv1=yates(a_alt,nc-a_alt,b,nn-b)[1]
    assert rounded(pv1)==d['p'], (g,pv1)
    sr[g]={'cases_male_published':a,'cases_male_partition_recovered':a_alt,
           'noncases_male':b,'P_reported':d['p'],
           'P_yates_with_published':pv0,'P_yates_with_complete_partition':pv1}
assert sum(sex[g]['men_noncases'] for g in cohorts)==sex['all']['men_noncases']

# One-score-per-person constraints; Table 2 says the discovery cohort is before SMOTE.
low_cases=sum(int_hits(cohorts[s]['metrics']['0.21'][0][0],cohorts[s]['cases'])[0]
              for s in ('discovery','internal'))
assert cases_all==data['risk']['all_hcc']
pool=data['risk']['high_plus_medium_cases']
gains={}
for g,d in cohorts.items():
    nc,nn=d['cases'],d['noncases']
    for q,metrics in d['metrics'].items():
        point,lo,hi=metrics[0]
        compat=int_hits(point,nc)
        assert len(compat)<=1
        observed=pool-low_cases if (g,q)==('external','0.21') else compat[0]
        f=observed/nc
        published=[lo,hi]
        from_total=[rounded(x) for x in interval(f,nc+nn)]
        from_cases=[rounded(x) for x in interval(f,nc)]
        assert from_total==published, (g,q,published,from_total)
        assert from_cases!=published
        # Integer n values that could give the printed endpoints under the same Wald calculation.
        ns=[n for n in range(1,5001) if [rounded(x) for x in interval(f,n)]==published]
        expected=[m[0] for m in metrics]
        matrices=[]
        for tp,tn in product(range(nc+1),range(nn+1)):
            called_p=tp+nn-tn
            called_n=tn+nc-tp
            if not called_p or not called_n:
                continue
            values=[tp/nc,tn/nn,tp/called_p,tn/called_n]
            if [rounded(x) for x in values]==expected:
                matrices.append([tp,tn,nn-tn,nc-tp])
        gains[f'{g}@{q}']={'case_n':nc,'total_n':nc+nn,
                           'point_printed':point,'integers_matching_printed_sensitivity_at_case_n':compat,
                           'cases_predicted_positive':observed,'derived_sensitivity':f,
                           'published_ci':published,'wald_using_total_n':from_total,'wald_using_case_n':from_cases,
                           'wilson_using_case_n':[rounded(x,6) for x in wilson(f,nc)],
                           'integer_n_compatible_with_wald_display_1_to_5000':[min(ns),max(ns)],
                           'confusion_matrices_matching_all_four_reported_points':matrices}

r=data['risk']
high_n,med_n,low_n=r['counts']
rates=r['reported_pct']
# Feasible denominators for literal empirical proportions, no time-to-event adjustment.
def count_for_percent(n,v,k=1):
    return [x for x in range(n+1) if rounded(100*x/n,k)==v]
compatible=[count_for_percent(high_n,rates[0]),count_for_percent(med_n,rates[1]),count_for_percent(low_n,rates[2],2)]
alternatives=[]
for a in range(1,high_n+med_n):
    b=high_n+med_n-a
    for x in count_for_percent(a,rates[0]):
        if 0<=pool-x<=b and rounded(100*(pool-x)/b,1)==rates[1]:
            alternatives.append([a,b,x,pool-x])

if args.xml:
    t=ET.parse(args.xml)
    body=' '.join(''.join(t.find('body').itertext()).split())
    assert t.find('.//table-wrap[@id="tbl1"]') is not None
    for term in ['84/89','0.944 (95% CI: 0.955–0.981)','221, 11.9%','433, 23.3%','1204, 64.8%']:
        assert term in body,term
    def table(id):
        return [[' '.join(''.join(x.itertext()).split()) for x in tr]
                for tr in t.findall(f'.//table-wrap[@id="{id}"]//tr')]
    srow=next(r for r in table('tbl1') if r and r[0]=='Sex (Male), n (%)')
    assert srow==data['literal_table1_sex']
    rows=[r for r in table('tbl2') if r and r[0] in data['metric_order']]
    assert len(rows)==4*len(cohorts)
    for k,d in enumerate(cohorts.values()):
        for j in range(4):
            row=rows[4*k+j]
            merged=[]
            for qq in ('0.21','0.65'):
                v,lo,hi=d['metrics'][qq][j]
                merged +=[v,f'({lo}–{hi})']
            assert row==[data['metric_order'][j],*merged],row

m=data['original_figure5b_measurement']
ys=m['observed_tick_y']
xs=m['tick_percent_top_to_bottom']
redo=m['observed_red_y_mean']
if args.fig5:
    from PIL import Image
    im=Image.open(args.fig5).convert('RGB')
    assert list(im.size)==m['raw_picture_size']
    dark=lambda pix: max(pix)<200 and max(pix)-min(pix)<20
    red=lambda pix:pix[0]>160 and pix[1]<146 and pix[2]<146 and pix[0]>pix[1]+60
    xa,xb=m['axis_cols']
    tested=[max(range(a,b+1),key=lambda yy:sum(dark(im.getpixel((xx,yy))) for xx in range(xa,xb+1)))
            for a,b in m['axis_y_threshold_windows']]
    assert tested==ys,tested
    xa,ya,xb,yb=m['red_dot_roi_xyxy']
    pp=[yy for yy in range(ya,yb+1) for xx in range(xa,xb+1) if red(im.getpixel((xx,yy)))]
    redo=sum(pp)/len(pp)
    assert abs(redo-m['observed_red_y_mean'])<1e-9, redo
if args.raw_dir:
    files=json.loads((HERE/'sources.json').read_text())['frozen_downloads']
    for n,s in files.items():
        b=(args.raw_dir/n).read_bytes()
        assert len(b)==s['bytes'] and hashlib.sha256(b).hexdigest()==s['sha256'],n
ax,ay=sum(xs)/len(xs),sum(ys)/len(ys)
slope=sum((x-ax)*(y-ay) for x,y in zip(xs,ys))/sum((x-ax)**2 for x in xs)
intercept=ay-slope*ax
red_pct=(redo-intercept)/slope
pred=(intercept+slope*24.3)-redo
assert abs((intercept+slope*100*56/221)-redo)<1.5
assert pred>3.5

out={'sex_table_partition_and_yates':sr,
     'six_sensitivity_rows':gains,
     'sensitivity_CIs_rounding_matches_total_n':6,
     'sensitivity_CIs_rounding_matches_outcome_n_Wald':0,
     'categorical_fractions':{
        'n_cases_over_pooled_total': [cases_all,cases_all+controls_all],
        'pooled_low_threshold_sensitivity':pool/cases_all,
        'literal_rounding_integer_cases_compatible_with_reported_pct_at_printed_n':compatible,
        'other_high_med_splits_compatible_at_same_combined_n_and_cases_descriptive_only':alternatives
     },
    'figure5b_red_point':{'pixel_y':redo,'percent_from_axis':red_pct,'pixels_below_point_if_chosen_as_24_3_pct':pred,'axis_pixel_y_per_percentage_point':slope},
    'sources':sources}
print(json.dumps(out,indent=2,ensure_ascii=False))
