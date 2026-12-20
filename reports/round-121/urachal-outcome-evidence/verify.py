#!/usr/bin/env python3
"""Offline arithmetic from published aggregate text and frozen chart read-offs."""
import json
from fractions import Fraction as F
from math import erfc, exp, log, sqrt
from statistics import NormalDist

Z95 = NormalDist().inv_cdf(0.975)


def pct(k, n):
    return round(float(F(100*k,n)), 8)


def one_decimal_matches(n, percent):
    lo, hi = F(str(percent))-F(1,20), F(str(percent))+F(1,20)
    return [k for k in range(n+1) if lo <= F(100*k,n) <= hi]


def coef_interval_p_bounds(hr, low, high, decimals=1):
    """Conservative independent boxes; not all corners need form symmetric CI."""
    h = 0.5*10**(-decimals)
    b_lo, b_hi = log(hr-h), log(hr+h)
    sl = log((high-h)/(low+h))/(2*Z95)
    su = log((high+h)/(low-h))/(2*Z95)
    assert b_lo > 0 and sl > 0
    wmax = (b_hi/sl)**2
    wmin = (b_lo/su)**2
    imax = 1/sl**2
    # For one unpenalized binary Cox predictor (Breslow or Efron):
    # I(beta) is a positive sum of p(1-p), so |d log I/d beta| <= 1.
    # LR = 2 int_0^b v I(v) dv, Score=U(0)^2/I(0).
    # Each below is an upper bound on the test statistic of the same fit.
    lr_max = 2*imax*(exp(b_hi)-1-b_hi)
    score_max = imax*exp(b_hi)*(exp(b_hi)-1)**2
    return {
        'central_wald_p': round(erfc(log(hr)/((log(high/low)/(2*Z95))*sqrt(2))), 8),
        'wald_p_outer_envelope': [round(erfc(sqrt(w)/sqrt(2)),8) for w in (wmax,wmin)],
        'lr_stat_outer_ceiling': round(lr_max,8),
        'lr_p_outer_lower_bound': round(erfc(sqrt(lr_max)/sqrt(2)),8),
        'score_stat_outer_ceiling': round(score_max,8),
        'score_p_outer_lower_bound': round(erfc(sqrt(score_max)/sqrt(2)),8),
    }


def ols(a,b):
    a,b=list(map(F,a)),list(map(F,b))
    ua,ub=sum(a)/len(a),sum(b)/len(b)
    m=sum((x-ua)*(y-ub) for x,y in zip(a,b))/sum((x-ua)**2 for x in a)
    return m,ub-m*ua


def cox_hr_upper(n0,n1):
    """If finite identified root, one low-group event occurs in common risk."""
    return {'Breslow': n0*n1, 'Efron': n0*n1*(n0+n1)}


def wald_envelope_using_rounded_one_decimal(hr, lo, hi):
    m=coef_interval_p_bounds(hr,lo,hi)
    return [round(NormalDist().inv_cdf(1-p/2)**2,5) for p in reversed(m['wald_p_outer_envelope'])]


# A genuine identifiable synthetic score root and a monotone score example.
r=sqrt(2)
assert abs(1-r/(r+1)-r/(r+2)) < 1e-12
assert r <= cox_hr_upper(2,2)['Breslow']
assert 1-731903131.54/(731903131.54+1) > 0

x=ols(range(0,141,20),map(F,('115','185.5','257.5','328.5','400','472.5','543.5','615.5')))
y=ols(range(100,-1,-20),map(F,('34.5','145.5','256.5','366.5','477.5','588.5')))
chart_bands={36:{'radius_2':(116,142),'radius_4':(116,142)},
             60:{'radius_2':(264,265),'radius_4':(237,265)}}
curve={}
for t,windows in chart_bands.items():
    row={k:{'gray_y_band_including_markers':v,
            'OS_percent_support_outer':sorted(round(float((F(c)-y[1])/y[0]),8) for c in v)}
         for k,v in windows.items()}
    row['anchored_x_center']=round(float(t*x[0]+x[1]),8)
    row['text_OS_percent']={36:77,60:50}[t]
    curve[str(t)]=row
    assert row['radius_4']['OS_percent_support_outer'][0] > row['text_OS_percent']+1

duan_markers={
    'CEA': ((13,26,26),37.1),
    'CA19_9': ((5,32,27),40.3),
    'CA125': ((1,14,46),75.8),
    'CA72_4_control': ((12,20,30),48.4)
}
duan={}
for name,(counts,p) in duan_markers.items():
    duan[name]={'printed_counts':counts,'sum':sum(counts),
                'counts_implied_by_printed_missing_percent':one_decimal_matches(62,p),
                'missing_needed_for_row_total_62':62-counts[0]-counts[1],
                'percentage_from_printed_missing_count':pct(counts[-1],62)}

# The risk data may be smaller than recruitment. Use even the recruitment N as a conservative cap.
lit124_n=124
li_full_bound=cox_hr_upper(lit124_n//2,lit124_n//2)
li_met_hr=731903131.54
assert li_met_hr>li_full_bound['Efron']
ashley=coef_interval_p_bounds(1.5,0.7,2.8)
ashley_age=coef_interval_p_bounds(1.2,0.6,2.4)
assert ashley['wald_p_outer_envelope'][0] > 0.05
assert ashley['lr_p_outer_lower_bound'] > 0.0274 and ashley['score_p_outer_lower_bound'] > 0.0274
assert ashley_age['wald_p_outer_envelope'][0] > 0.0551

out={
    'Luo_2022':{
        'total':55,'no_preop_distant_metastasis':48,
        'stage_III_IVa_IVb':[42,6,7],
        'printed_outcome_deaths_tumor_total_and_subgroup':[18,13],
        'curve_raster_size':[700,690],
        'aggregate_chart_sha256':'6bec79d5a9ac8197548379f7e8ea6cedc44b171ad0e8578e238e8c7ba8850289',
        'axis_x_coef_in_pixels_per_month_then_offset':[round(float(v),8) for v in x],
        'axis_y_coef_in_pixels_per_survival_percent_then_offset':[round(float(v),8) for v in y],
        'curve_readoffs':curve,
        'figure_2_abscissa':['OS','DFS','DFS'],
        'recurrence_percent_of_48':pct(17,48),
        'wald_test_positive_control_Stage_Wald_recon_envelope':
            wald_envelope_using_rounded_one_decimal(25.1,6.7,94.3),
    },
    'Duan_2020':{
        'total':62,
        'table_1_and_abstract_Sheldon_IIIa_IIIb_IIIc_IVa_IVb':[43,4,3,6,6],
        'table_1_stage_IV':12, 'table_1_stage_IV_percent':pct(12,62),
        'results_3_1_stage_IV':21, 'results_3_1_stage_IV_percent':pct(21,62),
        'sum_if_prose_IV_plus_table_III':43+4+3+21,
        'marker_fields':duan,
        'preoperative_staging_vs_pathological_staging_control':{'lymphadenectomy_n':27,'pool_n':62},
        'Duan_to_Suartz_correct_reference_nodal_recurrence':
            [[7,35,pct(7,35)],[3,27,pct(3,27)]],
    },
    'Li_Wu_2026':{
        'text_and_figure_1C_Chinese_cohort_n':124,
        'figure_1A_counts':{'n':123,'sex':[29,94],'primary_vs_recurrent':[90,33],
                           'Mayo':[51,27,15,30],'Sheldon':[3,7,70,43]},
        'figure_1B_metastatic_at_zero':[52,62],
        'metastatic_hr_printed':li_met_hr,
        'metastatic_reported_CI_text':['0.0e+0','NaN'],
        'finite_unpenalized_binary_cox_HR_bounds_with_plot_groups':cox_hr_upper(52,62),
        'finite_unpenalized_binary_cox_HR_bounds_using_max_N124':li_full_bound,
        'prose_ADVANCED_mayo_Sheldon_HR_printed':[0.21,0.21],
        'if_reciprocal_contrasts':[round(1/0.21,8)]*2,
        'aggregate_percentage_example_94_of_123_and_124':[pct(94,123),pct(94,124)],
        'synthetic_control_score_root_sqrt_2':round(r,8),
    },
    'Ashley_2006_Suartz_2025':{
        'mayo_table_5_groups':[20,40],
        'printed_HR_CI':[1.5,0.7,2.8],
        'mayo_lnd_primary_P':0.0274, 'review_lnd_P':0.02,
        'mayo_lnd_conventional_P_to_two_dp':round(0.0274,2),
        'conditional_primary_lnd_recalculation':ashley,
        'conditional_same_table_age_recalculation':ashley_age,
        'mayo_age_printed_HR_CI_P':[1.2,0.6,2.4,0.0551],
        'mayo_tumor_size_wald_format_control':{
            'printed_HR_CI_P':[1.5,0.7,3.0,0.263],
            'wald_outer_envelope':coef_interval_p_bounds(1.5,0.7,3.0)['wald_p_outer_envelope']},
    },
}
if __name__ == '__main__':
    print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))
