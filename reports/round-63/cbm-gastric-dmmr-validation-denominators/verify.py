#!/usr/bin/env python3
"""Aggregate public report audit; doi 10.20892/j.issn.2095-3941.2025.0254."""
import argparse
from collections import defaultdict
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re
import subprocess
from urllib.request import urlopen

import fitz
import numpy as np

BASE = Path(__file__).with_name("sources.json")
MODELS = ['whole', 's1', 's2', 's3', 's1+s2', 's1+s3', 's2+s3', 's1+s2+s3']
COHORTS = ['Training', 'Internal validation', 'External validation']
RATE_NAMES = ('sensitivity', 'specificity', 'accuracy', 'ppv', 'f1')
ROW = re.compile(r'(Training|Internal validation|External validation)\s+'
                 r'(0\.\d+)\s+(0\.\d+)\s+(0\.\d+)\s+(0\.\d+)\s+'
                 r'(0\.\d+)[–-](0\.\d+)\s+(0\.\d+)\s+(0\.\d+)\s+(0\.\d+)')


def fetch(spec, local):
    if local:
        payload = Path(local).read_bytes()
    else:
        with urlopen(spec['url'], timeout=40) as h:
            payload = h.read()
    assert hashlib.sha256(payload).hexdigest() == spec['sha256'], spec['url']
    return payload


def page(data, lo, hi=None):
    cmd = ['pdftotext', '-layout', '-f', str(lo), '-l', str(hi if hi else lo), '-', '-']
    return subprocess.run(cmd, input=data, capture_output=True, check=True).stdout.decode()


def F(x):
    return Fraction(x)


def padded(x, digits=3):
    q = Decimal(1).scaleb(-digits)
    return (Decimal(x.numerator)/Decimal(x.denominator)).quantize(q,rounding=ROUND_HALF_UP)


def printed(x, stages):
    v=padded(x,stages[0])
    if len(stages)==2:
        v=v.quantize(Decimal(1).scaleb(-stages[1]),rounding=ROUND_HALF_UP)
    return v


def s1_count(supp):
    raw=page(supp, 3)
    a=re.search(r'^ +dMMR/MSI-H\s+(.+)$',raw,re.M).group(1)
    b=re.search(r'^ +pMMR/MSI-L/MSS\s+(.+)$',raw,re.M).group(1)
    p=[int(x) for x in re.findall(r'(\d+)\s+\(',a)]
    n=[int(x) for x in re.findall(r'(\d+)\s+\(',b)]
    assert len(p)==len(n)==5, (p,n)
    return zip(p,n)


def s3_values(supp):
    lines=page(supp,5)
    out=defaultdict(dict)
    for i,r in enumerate(ROW.findall(lines)):
        name=MODELS[i//3]
        c,se,sp,acc,auc,lo,hi,ppv,f1,brier=r
        assert c==COHORTS[i%3]
        out[c][name]=dict(rates=list(map(F,[se,sp,acc,ppv,f1])),
                          auc=F(auc), lo=F(lo), hi=F(hi), brier=F(brier))
    assert all(len(out[key])==8 for key in COHORTS)
    return out


def confusion(ppos,pneg,se,sp):
    return round(se*ppos), round(sp*pneg)


def metrics(se,sp,prevalence):
    tp,tn=se*prevalence,sp*(1-prevalence)
    fp,fn=1-prevalence-tn,prevalence-tp
    return tp+tn,tp/(tp+fp),2*tp/(2*tp+fp+fn)


def fit(scan, a, b):
    pairs=[]
    for cell in scan.values():
        o=cell['rates'][:2]
        k=confusion(a,b,*o)
        pairs += list(zip(o,(F(k[0])/a,F(k[1])/b)))
    errors=[abs(obs-rec) for obs,rec in pairs]
    return {
        'positive_n':a,'negative_n':b,
        'strict_one_round_passes':sum(padded(o)==padded(r) for o,r in pairs),
        'two_round (4dp then 3dp)_passes':sum(padded(o)==printed(r,(4,3)) for o,r in pairs),
        'within_0_0006_passes':sum(e<=F('.0006') for e in errors),
        'max_abs_rate_error':round(float(max(errors)),9),
        'squared_error':round(float(sum(e*e for e in errors)),12),
    }


def scans(s3, denom):
    full={}
    for cohort,(ppos,pneg) in denom.items():
        total=ppos+pneg
        candidates=[fit(s3[cohort],i,total-i) for i in range(1,total)]
        ordered=sorted(candidates,key=lambda s:(-s['within_0_0006_passes'],s['squared_error']))
        highest=ordered[0]['within_0_0006_passes']
        full[cohort]={'published_s1':fit(s3[cohort],ppos,pneg),
                      'candidate_splits_including_nominal':total-1,
                      'best_fit_top3':ordered[:3], 'best_fit_count': sum(
                          o['within_0_0006_passes']==highest for o in ordered),
                      'all_rates_within_0_0006':[[o['positive_n'],o['negative_n']] for o in ordered
                                                 if o['within_0_0006_passes']==16],
                      'all_rates_two_stage_rounding':[[o['positive_n'],o['negative_n']] for o in ordered
                            if o['two_round (4dp then 3dp)_passes']==16]}
    return full


def reweighted(s3, primary_denom, rate_denom):
    n1,n0=rate_denom
    primary_p=F(primary_denom[0])/sum(primary_denom)
    used_p=F(n1)/(n1+n0)
    d={}
    counts=defaultdict(int)
    for name,cell in s3.items():
        o=cell['rates']
        tp,tn=confusion(n1,n0,*o[:2])
        a,b=F(tp)/n1,F(tn)/n0
        d[name]={'s3_published':dict(zip(RATE_NAMES,map(float,o))),
                 's3_auc':float(cell['auc']),'conditional_tp_fn_fp_tn':[tp,n1-tp,n0-tn,tn],
                 'nearest_empirical_rates_3dp':list(map(float,(padded(a),padded(b))))}
        for label,pr in zip(('published_cohort_prevalence','rate_grid_prevalence'),(primary_p,used_p)):
            vals=metrics(a,b,pr)
            d[name][label]=[float(padded(x)) for x in vals]
            counts[label+'_matches_to_3dp']+=sum(padded(x)==padded(y) for x,y in zip(vals,o[2:]))
            counts[label+'_matches_within_display_unit_0_001']+=sum(
                 abs(padded(x)-padded(y))<=Decimal('.001') for x,y in zip(vals,o[2:]))
        d[name]['all_five_match_raw_confusion_to_3dp']=sum(
            padded(x)==padded(y) for x,y in zip((a,b,*metrics(a,b,used_p)),o))
    total=sum(primary_denom)
    scan=[]
    for k in range(1,total):
        diffs=[]
        for cell in s3.values():
            o=cell['rates']
            tp,tn=confusion(n1,n0,*o[:2])
            vals=metrics(F(tp)/n1,F(tn)/n0,F(k)/total)
            diffs.extend(abs(padded(x)-padded(y)) for x,y in zip(vals,o[2:]))
        hits=sum(x<=Decimal('.001') for x in diffs)
        scan.append((hits,sum(x==0 for x in diffs),k))
    best=max(s[0] for s in scan)
    return {'rows':d,'rate_grid':list(rate_denom),'published_label_counts':list(primary_denom),
            'aggregate_counts':dict(counts),
            'order_acc_ppv_f1':list(RATE_NAMES[2:]),
            'candidate_prevalence_sweep':{
                'numerator_range_inclusive':[1,total-1],
                'full_match_numerators_within_one_display_unit':[k for h,e,k in scan if h==24],
                'best_match_count':best,
                'published_numerator_matches':[{'within_one_unit':h,'exact_3dp':e} for h,e,k in scan if k==primary_denom[0]]}}


def fig_auc(text):
    key=['whole','s1','s2','s3']
    starts = [m.start() for m in re.finditer(r'\(0\.\d{3}[–-]0\.\d{3}\)',text)]
    assert len(starts)==36
    pts=[re.findall(r'(?<![.\d])0\.\d{3}(?!\d)',l)
         for l in text.splitlines() if not re.search(r'\(0\.\d{3}[–-]',l)]
    pts=[a for a in pts if len(a)==9]
    assert len(pts)==4
    cis=[list(map(F,m)) for m in re.findall(r'\((0\.\d{3})[–-](0\.\d{3})\)',text)]
    occ=defaultdict(list)
    cells=[]
    for r,cs in enumerate(pts):
        for col,z in enumerate(cs):
            a=F(z); lo,hi=cis[r*9+col]
            delta=abs(a-(lo+hi)/2)
            loc=[key[r], COHORTS[col//3], ('LR','SVM','XGBoost')[col%3]]
            rec={'cell':loc,'auc':float(a),'ci':[float(lo),float(hi)],
                 'midpoint':float((lo+hi)/2),'abs_offset':float(delta)}
            cells.append(rec)
            occ[(lo,hi)].append(rec)
    weird=[c for c in cells if c['abs_offset']>.001]
    return {'cells':len(cells),'midpoint_over_0_001':weird,
            'same_ci_pairs':[x for x in occ.values() if len(x)>1],
            'other_max_midpoint_offset':max(c['abs_offset'] for c in cells if c not in weird)}


def risk(text, external):
    c=text.split('C External validation cohort',1)[1].split('Figure 1 Continued')[0]
    groups=[list(map(int,m)) for m in re.findall(
        r'Low risk\s+(\d+)\s+patients\s+Moderate risk\s+(\d+)\s+patients\s+High risk\s+(\d+)\s+patients',c)]
    posgs=[list(map(int,re.findall(r'\((\d+) dMMR\)',l))) for l in c.splitlines()]
    posgs=[v for v in posgs if len(v)==3]
    thresholds=[list(map(float,m)) for m in re.findall(r'Cut-off values: (0\.\d+), (0\.\d+)',c)]
    assert len(groups)==len(posgs)==len(thresholds)==2
    out={}
    for m, ng, pos, cuts in zip(('s3','s1+s2+s3'),groups,posgs,thresholds):
        neg=[n-p for n,p in zip(ng,pos)]
        assert sum(pos)==39 and sum(neg)==378
        lowcut,highcut=cuts
        row=external['rows'][m]['conditional_tp_fn_fp_tn']
        before=[sum(pos[1:]),sum(neg[1:])]
        high=[pos[-1],neg[-1]]
        cross=sum(pos[i]*neg[j] for i in range(3) for j in range(i))
        max_cross=cross+sum(p*n for p,n in zip(pos,neg))
        n_pairs=sum(pos)*sum(neg)
        out[m]={'class_counts_by_low_mid_high':[[p,n] for p,n in zip(pos,neg)],
                'cutoffs':cuts,'lower_cut_confusion_tp_fp':before,'higher_cut_confusion_tp_fp':high,
                'S3_operating_confusion_tp_fp':[row[0],row[2]],
                'feasible_for_same_score_at_point_5':row[0]<=high[0] and row[2]<=high[1],
                'conditional_AUC_rank_bound':[round(cross/n_pairs,9),round(max_cross/n_pairs,9)]}
    return out


def quantitative_baseline(s3, den):
    out={}
    for c,(k,n) in den.items():
        total=k+n
        const=k*n/(total**2)
        out[c]={'const_probability':round(k/total,9),'const_brier':round(const,9),
                'const_majority_accuracy':round(n/total,9),
                's3_brier_range':[float(g(cell['brier'] for cell in s3[c].values())) for g in (min,max)],
                's3_brier_above_constant_count':sum(float(cell['brier'])>const for cell in s3[c].values()),
                's3_acc_below_constant_count':sum(float(cell['rates'][2])<n/total for cell in s3[c].values())}
    return out


def dca_control(data):
    pdf=fitz.open(stream=data,filetype='pdf')
    clip=fitz.Rect(275,85,516,453)
    q=pdf[5].get_pixmap(matrix=fitz.Matrix(3,3),clip=clip,alpha=False)
    a=np.frombuffer(q.samples,np.uint8).reshape(q.h,q.w,3).astype(np.int16)
    r,g,b=a.transpose(2,0,1)
    x0,x1=[304.629*3-q.x,502.085*3-q.x]
    yguess=404*3-q.y
    s=738.37*3
    grey=(a.mean(2)>150)&(a.mean(2)<222)&(np.ptp(a,axis=2)<13)
    ys=np.arange(round(yguess)-8,round(yguess)+8)
    y0=int(ys[np.argmax(grey[ys,round(x0+100):round(x1-100)].sum(1))])
    center=round(x0+.02*(x1-x0))
    cut=[]; results=[]
    for chroma in (29,34,39):
        bl=(b-r>chroma)&(b-g>17)&(g-r>9)
        for x in range(center-2,center+3):
            ys=np.flatnonzero(bl[:,x])
            ys=ys[(ys>y0-.16*s)&(ys<y0+.18*s)]
            if not len(ys):
                continue
            for a0 in (-3,3):
                for ds in (-30,30):
                    results.append((y0+a0-np.median(ys))/(s+ds))
            if x==center and chroma==34:
                cut=(x,round(float(np.median(ys)),6),len(ys))
    assert cut
    return {'panel':'Figure S3D, blue internal validation',
            'fixed_pdf_point_axes_x0_x1_y0_guess_dp_per_unit':[304.629,502.085,404,738.37],
            'render_xyz':[q.x,q.y,3], 'render_zero_line_y_px':y0,
            'blue_center_at_t_0_02_local_x_y_pixel_count':cut,
            'approximate_nb_at_t_0_02':round(float((y0-cut[1])/s),8),
            'raster_sensitivity_range':list(map(lambda y:round(float(y),8),(min(results),max(results)))),
            'bound_if_22_events_of_197':round(22/197,9),
            'bound_if_26_events_of_197':round(26/197,9)}


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--main')
    p.add_argument('--supp')
    opt=p.parse_args()
    s=json.loads(BASE.read_text())['frozen_data']
    supp=fetch(s['supp'],opt.supp)
    main=fetch(s['main'],opt.main)
    a,b,c,d,e=list(s1_count(supp))
    denom=dict(zip(COHORTS,[a,b,tuple(x+y for x,y in zip(c,d))]))
    assert [sum(denom[x]) for x in COHORTS]==[460,197,417]
    s3=s3_values(supp)
    f3=page(main,3)
    group=scans(s3,denom)
    assert group['Internal validation']['all_rates_two_stage_rounding']==[[22,175]]
    inner=reweighted(s3['Internal validation'],b,(22,175))
    ext=reweighted(s3['External validation'],denom['External validation'],denom['External validation'])
    out={'doi':'10.20892/j.issn.2095-3941.2025.0254','S1_cohorts_positive_negative':denom,
         'S1_external_centers_positive_negative':[c,d],
         'S1_nested_transcriptome_positive_negative':e,
         'S3_rate_grid_scans':group,'S3_internal_metrics_two_prevalences':inner,
         'S3_external_rate_control':ext,'main_figure_1A_auc_intervals':fig_auc(f3),
         'main_figure_1C_thresholds':risk(f3,ext),'simple_constant_score_baselines':quantitative_baseline(s3,denom),
         'figure_S3D_approximate_nb_axis_control':dca_control(supp)}
    print(json.dumps(out,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()

