#!/usr/bin/env python3
"""Aggregate replay of Wang et al. 2024, DOI 10.12114/j.issn.1008-5971.2024.00.020."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import chi2, chi2_contingency

PDF_SHA = '5017957dff0b05396f855f406d106d6584bba81baa69d8dd0a0d01b737c48e67'
# N, FBG median/IQR, TG median/IQR (both mmol/L), TyG median/IQR.
T1 = {'normal': (209,4.73,.76,1.02,.52,6.66,.56),
      'impaired': (206,5.14,1.51,1.31,.79,7.10,.64)}
# AUC, SEN, SPE (to three decimals); manuscript's absolute Mann–Whitney Z, if tabulated.
T3 = {'ApoA':(.641,675,545,4.955),'CysC':(.649,636,612,5.259),'Hcy':(.676,626,699,6.206),
      'TyG':(.734,471,876,8.260),'high_CSVD_burden':(.795,704,885,None)}
# Table 2 point coefficients and standard errors (three decimal places).
T2 = {'ApoA':(-1.565,.607,6.653,.010),'CysC':(1.307,.600,4.751,.029),
      'Hcy':(.036,.013,7.452,.006),'TyG':(2.029,.350,33.546,.001),
      'high_CSVD_burden':(2.664,.296,81.187,.001)}
QUANTILES=['inverted_cdf','averaged_inverted_cdf','closest_observation','interpolated_inverted_cdf',
           'hazen','weibull','linear','median_unbiased','normal_unbiased',
           'lower','higher','midpoint','nearest']
GLU=18.00
TG=88.57
CUT=7.14

def official_pdf(path):
    import fitz
    d=Path(path).read_bytes()
    assert hashlib.sha256(d).hexdigest()==PDF_SHA
    pdf=fitz.open(stream=d,filetype='pdf')
    assert pdf.page_count==6
    compact=[''.join(page.get_text().split()).replace('－','-') for page in pdf]
    for i,anchors in {
        0:['10.12114/j.issn.1008-5971.2024.00.020','54.853','P=0.860'],
        1:['54.853','P=0.860','TyG指数=ln〔TG（mg/dl）×FBG（mg/dl）/2〕','MoCA评分＜26分'],
        2:['4.73（0.76）','5.14（1.51）','1.02（0.52）','1.31（0.79）','6.66（0.56）','7.10（0.64）','7.452'],
        3:['7.140.4710.876','54.853','P=0.860','认知障碍发生概率'],
        4:['Calibrationcurve','未进行外部验证'],
    }.items():
        assert all(s in compact[i] for s in anchors), (i,[s for s in anchors if s not in compact[i]])

def allowed(n, milli):
    # Exact half-up width at third decimal, avoiding floating point rounding.
    return [k for k in range(n+1) if (2*milli-1)*n <= 2000*k < (2*milli+1)*n]

def quantile_and_cutoff():
    out={}
    for name,(n,fm,fq,tm,tq,ym,yq) in T1.items():
        rank=np.arange(1,n+1)
        guaranteed_ge_q1={m:n-math.ceil(float(np.quantile(rank,.25,method=m)))+1 for m in QUANTILES}
        per_variable=min(guaranteed_ge_q1.values())
        both=max(0,2*per_variable-n)
        # Smallest median minus largest IQR: ±0.005 for each printed input.
        fbg=round(fm-fq-.010,6); tri=round(tm-tq-.010,6)
        tyg=math.log(fbg*tri*GLU*TG/2)
        assert tyg>CUT+.005 and n-both==104
        key=('SEN' if name=='impaired' else 'SPE')
        milli=T3['TyG'][1 if key=='SEN' else 2]
        frac=allowed(n,milli)
        assert len(frac)==1
        fp=frac[0] if name=='impaired' else n-frac[0]
        pool=[(q,k) for q in range(1,n+1) for k in allowed(q,milli)
              if (q-k if name=='impaired' else k)<=n-both]
        q,k=max(pool)
        assert fp<both
        out[name]={'N':n,'FBG_Q1_lower':fbg,'TG_Q1_lower':tri,
                   'per_variable_minimum_at_or_above_Q1':per_variable,
                   'quantile_method_lower_counts':guaranteed_ge_q1,
                   'two_margins_overlap_minimum':both,'TyG_lower_for_overlap':tyg,
                   'TyG_printed_median':ym,'TyG_Q3_upper_from_print':round(ym+yq+.010,6),
                   'median_lower_bound_if_majority':tyg if 2*both>n else None,
                   'test_positive_from_printed_rate':fp,
                   'minimum_gap_in_test_positives':both-fp,
                   'subset_only_maximum_N':q, 'subset_rate_numerator_at_maximum':k,
                   'subset_minimum_number_outside':n-q,
                   'subset_fraction_pairs':sorted(pool,reverse=True),
                   'medians_product_double_glucose_factor_example':math.log(fm*tm*GLU**2/2),
                   'medians_product_with_standard_units_example':math.log(fm*tm*GLU*TG/2)}
    assert out['normal']['subset_only_maximum_N']==113 and out['impaired']['subset_only_maximum_N']==191
    return out

def roc_positive_controls():
    out={}
    n0,n1=209,206
    z_den=math.sqrt(12*n0*n1/(n0+n1+1))
    for name,(a,s,c,zz) in T3.items():
        pp,nn=allowed(n1,s),allowed(n0,c)
        assert len(pp)==len(nn)==1
        if zz is not None:
            candidate_auc=.5+zz/z_den
            assert f'{candidate_auc:.3f}'==f'{a:.3f}'
        else:
            candidate_auc=None
        out[name]={'TP':pp[0], 'TN':nn[0], 'FN':n1-pp[0], 'FP':n0-nn[0],
                   'AUC_reported':a, 'AUC_inferred_from_asymptotic_Z_ignoring_ties':candidate_auc}
    test=chi2_contingency([[145,61],[24,185]],correction=False)
    binauc=(145/206+185/209)/2
    assert f'{binauc:.3f}'=='0.795' and f'{float(test.statistic):.3f}'=='149.123'
    return {'same_pool_rate_pairs':out,'binary_high_burden_AUC_from_counts':binauc,
            'binary_high_burden_Pearson_X2':float(test.statistic),
            'binary_high_burden_Pearson_P':float(test.pvalue),
            'U_to_Z_scale_no_ties':z_den}

def calibration():
    x=54.853
    p=.860
    pair=[float(chi2.sf(x+.0005,68)),float(chi2.sf(x-.0005,67))]
    assert pair[1]<p-.0005 and pair[0]>p+.0005
    return {'published_statistic':x,'published_p':p,
            'integer_df_brackets': {str(d):float(chi2.sf(x,d)) for d in (8,10,66,67,68,69)},
            'max_P_for_integer_df_at_most_67':pair[1], 'min_P_for_integer_df_at_least_68':pair[0],
            'standard_df8_statistic_if_P_point_860': float(chi2.isf(p,8))}

def downstream_control():
    # The published synthesis plots the row on a transformed scale. This is a
    # numerical compatibility check, not identification of the original meta-analysis code.
    p=.890
    z=1.959963984540054
    se=(.921-.859)/(2*z)/(p*(1-p))
    logit=math.log(p/(1-p))
    inv=lambda x:1/(1+math.exp(-x))
    ci=[inv(logit-z*se),inv(logit+z*se)]
    assert [f'{c:.2f}' for c in ci]==['0.85','0.92']
    return {'review_Figure_5_Wang_Y_AUC':p,'review_Figure_5_printed_CI':[.85,.92],
            'se_delta_on_logit_scale':se,'backtransformed_CI_compatibility_control':ci}

def logistic_positive_controls():
    # Separate roundings of beta and SE are given; use their outer bounds.
    out={}
    for name,(b,s,w,p) in T2.items():
        lo=((abs(b)-.0005)/(s+.0005))**2; hi=((abs(b)+.0005)/(s-.0005))**2
        assert lo<w+.0005 and hi>w-.0005
        out[name]={'beta':b,'se':s,'Wald_reported':w,'Wald_rounding_outer_bounds':[lo,hi],
                   'Wald_P_from_printed_stat':float(chi2.sf(w,1))}
    # A figure-space check for displayed spans. Coordinates are from original PDF,
    # page index 3, clip (94,577,515,746) points, zoom 1.8.
    s1={'TyG':[146,717,4,2.029], 'high_CSVD_burden':[146,333,1,2.664],
        'Hcy':[145,350,80,.036], 'ApoA':[145,366,2,1.565], 'CysC':[146,366,2.4,1.307]}
    spans={k:{'pixel_endpoints':[a,b],'drawn_span':b-a,
              'span_from_reported_coefficients':(717-146)*dz*beta/(4*2.029)}
           for k,(a,b,dz,beta) in s1.items()}
    assert max(abs(z['drawn_span']-z['span_from_reported_coefficients']) for z in spans.values())<3
    shift=math.log(TG/GLU)
    return {'Wald_rows':out,'nomogram_span_controls':spans,
            'illustrative_constant_unit_shift':shift,
            'illustrative_shifted_cutoff':CUT+shift,
            'illustrative_nomogram_points_shift':shift*25}

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--paper-pdf',help='Optional local version from the publisher landing page')
    a=ap.parse_args()
    if a.paper_pdf:official_pdf(a.paper_pdf)
    print(json.dumps({'unit_and_threshold':quantile_and_cutoff(),'ROC_controls':roc_positive_controls(),
                      'calibration':calibration(),'downstream_control':downstream_control(),'logistic_controls':logistic_positive_controls()},
                     indent=2,ensure_ascii=False,sort_keys=True))
