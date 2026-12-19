#!/usr/bin/env python3
"""Aggregate audit of CMJ CIBL BPSD nomogram, DOI 10.1097/CM9.0000000000002914."""
import argparse
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import re
import subprocess
from urllib.request import urlopen

import fitz
from lxml import etree
import numpy as np
from PIL import Image
from scipy.special import expit, logit
from scipy.stats import chi2_contingency, t

SPECS=Path(__file__).with_name('sources.json')


def raw(z,p):
    if p:
        b=Path(p).read_bytes()
    else:
        with urlopen(z['url'],timeout=45) as f:
            b=f.read()
    assert hashlib.sha256(b).hexdigest()==z['sha256'],z['url']
    return b


def text(el):
    return ' '.join(''.join(el.itertext()).split())


def supp_text(bytes_):
    cmd=['pdftotext','-layout','-','-']
    return subprocess.run(cmd,input=bytes_,capture_output=True,check=True).stdout.decode()


def published_counts(root,s2):
    a=[]
    for p in root.xpath('//body//p'):
        z=text(p)
        if 'finally included for external validation' in z:
            a.append((re.search(r'Overall, (\d+) patients.*including (\d+) and (\d+) with',z),
                      re.search(r'with sensitivity and specificity of ([\d.]+)% and ([\d.]+)%, respectively',z)))
    assert len(a)==1 and all(a[0])
    n,p,q=map(int,a[0][0].groups())
    sr=list(a[0][1].groups())
    assert n==p+q
    z=re.search(r'^\s*BPSD \[yes \(%\)\]\s+(\d+) \(([\d.]+)\)\s+(\d+) \(([\d.]+)\)\s+([\d.]+)(?:†)?\s+([\d.]+)',
                s2,re.M)
    assert z, 'Table S2 BPSD formatted row'
    assert 'Validation cohort' in s2 and '165' in s2 and '103' in s2
    p1,p2=int(z[1]),int(z[3])
    return {'training':[p1,165-p1],'external_main':[p,q],
            'external_supp':[p2,n-p2],
            'external_printed_se_sp_pct':sr,
            's2_printed_bpsd_percent':[z[2],z[4]],
            's2_printed_chi2_p':[float(z[5]),float(z[6])]}


def rounds(a,places=1):
    return (Decimal(a.numerator)/Decimal(a.denominator)).quantize(
        Decimal(1).scaleb(-places),rounding=ROUND_HALF_UP)


def one_rate(n,v):
    k=round(Fraction(v)*n/100)
    s=Fraction(100*k,n)
    return {'denom':n,'closest_integer':k,'closest_rate_pct':round(float(s),7),
            'matches_exact_rounded':rounds(s)==Decimal(v)}


def pair_pass(P,N,v):
    return [one_rate(P,v[0]),one_rate(N,v[1])]


def bounds_report(counts):
    P,N=counts['training']; q=counts['external_printed_se_sp_pct']
    d={}
    for key in ('external_main','external_supp'):
        a,b=counts[key]
        cv,p,*_=chi2_contingency([[P,N],[a,b]],correction=False)
        fs=pair_pass(a,b,q)
        flipped=pair_pass(b,a,q)
        v=[(i,j) for i in range(1,a+1) for j in range(1,b+1)
           if all(z['matches_exact_rounded'] for z in pair_pass(i,j,q))]
        largest=max(i+j for i,j in v)
        d[key]={'chi2_versus_training':round(float(cv),9),'p_versus_training':round(float(p),9),
                'unweighted_rate_control':fs, 'same_n_if_labels_swapped':flipped,
                'max_compatible_subsample_n':largest,'minimum_total_excluded_to_fit':a+b-largest,
                'largest_compatible_subset_splits':[s for s in v if sum(s)==largest]}
    n=sum(counts['external_supp'])
    test=[(i,n-i) for i in range(1,n) if all(z['matches_exact_rounded'] for z in pair_pass(i,n-i,q))]
    d['full_external_n_search']={'scanned_positive_n_range_inclusive':[1,n-1],
                                'matching_splits':test,
                                'confusion_solutions':[pair_pass(i,j,q) for i,j in test]}
    d['internal_one_round_positive_control']=pair_pass(P,N,['89.1','83.6'])
    return d


def stats(mu_a,sd_a,mu_b,sd_b,n_a,n_b,pooled):
    a,b=sd_a**2,sd_b**2
    if pooled:
        df=n_a+n_b-2
        se=math.sqrt(((n_a-1)*a+(n_b-1)*b)/df * (1/n_a+1/n_b))
    else:
        f,g=a/n_a,b/n_b
        df=(f+g)**2/(f*f/(n_a-1)+g*g/(n_b-1))
        se=math.sqrt(f+g)
    v=(mu_a-mu_b)/se
    return v,float(2*t.sf(abs(v),df))


def table2_stats(root):
    out={}
    pp=[]
    groups={}
    for row in root.xpath("//table-wrap[@id='T2']//tr[td]"):
        v=[text(w) for w in row.xpath("./td")]
        if len(v)!=5 or '±' not in v[1] or '±' not in v[2]:
            continue
        n=v[0]
        a,b,c,d=map(float,v[1].split(' ± ')+v[2].split(' ± '))
        t0=float(v[3].rstrip('*†'))
        vals=list(itertools.product((-0.05,0.05),repeat=4))
        out[n]={'summary_control_mean_sd_bpsd_mean_sd':[a,b,c,d],'printed_t_p':[t0,v[4]]}
        groups[n]=(a,b,c,d)
        for y,k in ([True,'pooled'],[False,'welch']):
            v,p=stats(a,b,c,d,55,110,y)
            s=[stats(a+da,b+db,c+dc,d+dd,55,110,y)[0] for da,db,dc,dd in vals]
            m0,m1=min(s),max(s)
            yes=m0 <=t0+.005 and m1 >=t0-.005
            out[n][k]={'midpoint_t':round(v,9),'midpoint_p':round(p,9),
                       't_possible_after_input_rounding':[round(m0,8),round(m1,8)],'printed_t_can_match':yes}
        pp.append([out[n][k]['printed_t_can_match'] for k in ('pooled','welch')])
    a,b,c,d=groups['Right amygdala']
    sc={}
    for factor in (.01,.1,1,10):
        x,y=stats(a,b,c,d*factor,55,110,True)
        sc[str(factor)]={'bpsd_SD':round(d*factor,8),'pooled_t':round(x,9),'pooled_p':round(y,9)}
    a,b,c,d=groups['Brain stem']
    n,m=55,110
    br=(a*n+c*m)/(n+m)
    s=math.sqrt(((n-1)*b*b+(m-1)*d*d+n*(a-br)**2+m*(c-br)**2)/(n+m-1))
    return {'rows':out,'integer_denoms':[55,110],'number_of_t_rows':len(out),
            'matching_pooled_n':sum(a for a,b in pp),'matching_welch_n':sum(b for a,b in pp),
            'right_amygdala_SD_decimal_shift_grid':sc,
            'combined_training_brain_stem_mm3_mean_sd':[round(br,7),round(s,7)],
            'same_as_cm3_mean_sd':[round(br/1000,8),round(s/1000,8)]}


def prior_t(s2):
    o={}
    for n,z in (('age','Age (years)'),('brain_stem','Brain stem volumes (cm3)')):
        a=re.search(r'^\s*'+re.escape(z)+r'\s+(.+)$',s2,re.M).group(1)
        d=re.findall(r'-?\d+\.\d+',a)
        assert len(d)==6
        A,B,C,D,t0,p0=map(float,d)
        vals={}
        for v,m in ((True,'pooled'),(False,'welch')):
            x,p=stats(A,B,C,D,165,103,v)
            vals[m]={'t_from_reported_means_sds':round(x,9),'p_from_reported_means_sds':round(p,9)}
        vals['printed_t_and_p']=[t0,p0]
        u,v= t0-.005,t0+.005
        ps=(float(2*t.sf(v,266)),float(2*t.sf(u,102)))
        vals['two_sided_p_range_df_102_to_266_and_2dp_t']=[round(p,9) for p in ps]
        o[n]=vals
    return o


def dca_pixels(data):
    pdf=fitz.open(stream=data,filetype='pdf')
    img=pdf.extract_image(2980)['image']
    A=np.asarray(Image.open(io.BytesIO(img)).convert('RGB')).astype(np.int16)
    assert A.shape==(506,886,3)
    v=A.mean(2); chrom=np.ptp(A,axis=2)
    out={}
    for panel,(x0,x1,y0,K),N,asked in [('C',(626.,870.,166.,178.),165,[109,110,111]),
                                       ('F',(626.,870.,378.,126.),103,[33,70,73,74,75,79])]:
        fit_runs=[]
        perturb=[]
        for l,h,d in ((165,244,7),(178,247,9),(188,250,12)):
            grey=(v>l)&(v<h)&(chrom<=d)
            for dx0,dx1,dy0,ds in [(0,0,0,0)]+list(itertools.product((-1.,1.),repeat=4)):
                a0,a1,b0,k0=x0+dx0,x1+dx1,y0+dy0,K+ds*2
                xs=np.arange(round(a0+.29*(a1-a0)),round(a0+.63*(a1-a0)))
                z=(xs-a0)/(a1-a0)
                y=[np.flatnonzero(grey[:,i]) for i in xs]
                crop=[v[(v>b0-k0*.72)&(v<b0-6.)] for v in y]
                qq=np.arange(1,N)
                yc=b0-k0*(qq.reshape(-1,1)/N-z)/(1-z)
                s=np.median(np.asarray([
                    np.min(abs(yc[:,i,None]-z),axis=-1) if len(z) else np.zeros(len(qq))+100000
                    for i,z in enumerate(crop)]).T,axis=1)
                ranked=sorted((round(float(e),7),int(k)) for e,k in zip(s,qq))
                if (dx0,dx1,dy0,ds)==(0,0,0,0):
                    fit_runs.append({'gray_min_max_max_chroma':[l,h,d],'nearby_gray_columns':sum(len(c)>0 for c in crop),
                                     'best3_median_resid_pixel_and_event_counts':ranked[:3],
                                     'selected_n_median_pixels':{str(k):round(float(s[k-1]),7) for k in asked}})
                else:
                    perturb.append(ranked[0][1])
        out[panel]={'published_all_n':N,'axis_x0_x1_yzero_pix_per_unit':[x0,x1,y0,K],
                    'fixed_threshold_window':[.29,.63],'nominal_geometry':fit_runs,
                    'perturbations_n':len(perturb),'perturbed_best_integer_events':sorted(set(perturb))}
    return {'original_jpeg_sha256':hashlib.sha256(img).hexdigest(),'panels':out}


def run_groups(w):
    return [z for z in np.split(w,np.flatnonzero(np.diff(w)>1)+1) if len(z)]


def points_audit(fig):
    b=np.asarray(Image.open(io.BytesIO(fig)).convert('RGB')).max(2)<185
    ticks={}
    for label,row,digits in (('points',29,11),('MNA',97,12),('CETP',162,2),('brain',231,6),
                             ('CBI',295,10),('total',359,12),('prob',445,6)):
        near=np.arange(row-5,row+5)
        y=int(near[np.argmax(b[near,140:655].sum(1))])
        centers=[float(np.median(a)) for a in run_groups(np.flatnonzero(b[y-1,160:650])+160) if 1<=len(a)<=4]
        assert len(centers)==digits,(label,centers)
        ticks[label]=(y,centers)
    x0,x1=ticks['points'][1][0],ticks['points'][1][-1]
    basis=ticks['total'][1][0]
    total_len=ticks['total'][1][-1]-basis
    prob=[.10,.25,.50,.75,.90,.99]
    point_ticks=(np.asarray(ticks['prob'][1])-basis)*220/total_len
    beta,intercept=np.polyfit(point_ticks,logit(prob),1)
    v=18771.6
    p1=109.379-.004*v
    p2=109.379-.004*v/1000
    delta=p2-p1
    return {'axis_ticks_y_then_x_in_original_fig2_jpeg':ticks,
            'probability_labels':prob,'probability_ticks_on_total_points':list(np.round(point_ticks,7)),
            'risk_axis_logit_slope_intercept':[round(float(beta),9),round(float(intercept),9)],
            'fit_to_logit_axis_max_abs_error':round(float(np.max(abs(np.polyval([beta,intercept],point_ticks)-logit(prob)))),8),
            'P_0623_graph_read_total_points':round(float((logit(.623)-intercept)/beta),7),
            'CETP_axis_delta_points':round((ticks['CETP'][1][1]-ticks['CETP'][1][0])*100/(x1-x0),8),
            'OR_at_printed_CETP_gain_by_probability_axis':round(float(np.exp(beta*14.580)),8),
            'brain_13000_28000_axis_delta_points':round((ticks['brain'][1][-1]-ticks['brain'][1][0])*100/(x1-x0),8),
            'brain_13000_28000_formula_delta_points':60.,
            'brain_term_at_printed_28000':round(109.379-.004*28000,8),
            'target_18771_6_mm3_term':round(p1,9),'same_volume_entered_as_18_7716_term':round(p2,9),
            'point_change_if_substitute_same_volume_in_cm3_numeric':round(delta,9),
            'conditional_ODDS_multiplier_by_figure_risk_axis':round(float(np.exp(beta*delta)),7)}


def main():
    P=argparse.ArgumentParser()
    s=json.loads(SPECS.read_text())['frozen_data']
    for k in s:P.add_argument('--'+k)
    opt=vars(P.parse_args())
    d={k:raw(s[k],opt[k]) for k in s}
    art=etree.fromstring(d['xml'])
    x=supp_text(d['supp'])
    pop=published_counts(art,x)
    m=table2_stats(art)
    out={'doi':'10.1097/CM9.0000000000002914','counts_and_printed_values':pop,
         'binary_mixture_and_integer_rates':bounds_report(pop),'table2_ROI_t_statistics':m,
         'table_s2_selected_t_consistency':prior_t(x),
         'decision_curve_all_reference':dca_pixels(d['paper']),
         'nomogram_Fig2_points_and_units':points_audit(d['fig2'])}
    print(json.dumps(out,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()

