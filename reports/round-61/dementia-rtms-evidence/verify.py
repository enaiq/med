#!/usr/bin/env python3
"""Analytical audit of published aggregate dispersion, rates and test tails."""
import json
from math import exp, lgamma, log, log1p, sqrt
from pathlib import Path

here = Path(__file__).resolve().parent
data = json.loads((here/'inputs.json').read_text(encoding='utf-8'))


def beta_cf(a, b, x):
    """Continued fraction for the regularized incomplete beta."""
    tiny = 1e-300
    d = 1/max(tiny, 1-(a+b)*x/(a+1))
    c, ans = 1.0, d
    for m in range(1,601):
        for coef in (m*(b-m)*x/((a+2*m-1)*(a+2*m)),
                     -(a+m)*(a+b+m)*x/((a+2*m)*(a+2*m+1))):
            d0 = 1+coef*d
            d = 1/(d0 if abs(d0) > tiny else tiny)
            c0 = 1+coef/c
            c = c0 if abs(c0) > tiny else tiny
            delta = c*d
            ans *= delta
        if abs(delta-1) < 1e-14:
            return ans
    raise ArithmeticError("beta did not converge")


def ibeta(a, b, x):
    if not 0 < x < 1:
        return min(1,max(0,x))
    logfront = lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x)
    front = exp(logfront)
    if x < (a+1)/(a+b+2):
        return front*beta_cf(a,b,x)/a
    return 1-front*beta_cf(b,a,1-x)/b


def f_sf(val, dfn, dfd):
    return ibeta(dfd/2,dfn/2,dfd/(dfd+dfn*val))


def rt(x):
    return round(x, 8)


out = {}
checks = []
for arm, rows in data['tao_2022_table2']['rows_each_mean_and_SD_of_Aβ40_Aβ42_total'].items():
    for week, (m1,s1), (m2,s2), (mt,st) in rows:
        assert abs(m1+m2-mt) < 1e-10
        rho = (st**2-s1**2-s2**2)/(2*s1*s2)
        excess = st - (s1+s2)
        checks.append({
            'arm':arm,'week':week,'sum_of_means':rt(m1+m2),'reported_total_mean':mt,
            'lower_SD_bound':rt(abs(s1-s2)),'upper_SD_bound':rt(s1+s2),'reported_total_SD':st,
            'required_correlation_if_same_paired_sample_and_sum':rt(rho),
            'excess_over_upper_bound':rt(excess),
            'minimum_excess_allowing_two_decimal_rounding':rt(excess-.015),
            'feasible_if_same_paired_sample_and_sum': abs(rho) <= 1,
        })
assert {(item['arm'],item['week']) for item in checks if not item['feasible_if_same_paired_sample_and_sum']} == {('rTMS',3),('rTMS',4),('rTMS',6)}
assert all(k['minimum_excess_allowing_two_decimal_rounding']>0 for k in checks if not k['feasible_if_same_paired_sample_and_sum'])
out['tao_variance_test']=checks

long=data['koch_2025']
complete=[n-x-y for n,x,y in zip(long['randomized'],long['dropout_COVID'],long['dropout_no_caregiver'])]
assert complete == [18,14]
assert sum(complete)==long['completed_total_printed']
out['koch_52week_cohort']={
    'completed':complete, 'completed_pct':rt(100*sum(complete)/sum(long['randomized'])),
    'abstract_printed_pct':long['completed_pct_abstract'],
    'newly_randomized':long['newly_randomized'],
    'continued_from_24_week_trial':long['prior_trial_retained_allocation'],
    'unique_number_across_reports':sum(data['koch_2022']['table1_n_per_arm'])+long['newly_randomized'],
}
flow=long['fig1_by_prior_and_new']
assert sum(flow['retained_arm_n'])==long['prior_trial_retained_allocation']
assert sum(flow['new_arm_n'])==long['newly_randomized']
assert [sum(t) for t in zip(flow['retained_arm_n'],flow['new_arm_n'])]==long['randomized']
assert [sum(t) for t in zip(flow['retained_complete_week52'],flow['new_complete_week52'])]==complete
out['koch_52week_cohort']['flow_continued_arm_n']=flow['retained_arm_n']
out['koch_52week_cohort']['flow_new_arm_n']=flow['new_arm_n']
out['koch_52week_cohort']['flow_continued_week52_completers_active_sham']=flow['retained_complete_week52']
out['koch_52week_cohort']['flow_continued_week52_completers_total']=sum(flow['retained_complete_week52'])
out['relative_change_checks']={}
for key,(actual,sham,places,discuss) in long['table3_change_magnitude'].items():
    half=.5*10**-places
    calc=100*(1-actual/sham)
    low=100*(1-(actual+half)/(sham-half))
    high=100*(1-(actual-half)/(sham+half))
    assert high < discuss-.5
    out['relative_change_checks'][key]={
        'relative_reduction_sham_denominator_pct':rt(calc),
        'point_difference_in_change_magnitudes':rt(sham-actual),
        'pct_range_from_table_rounding':[rt(low),rt(high)],
        'discussion_pct':discuss,
    }

def t_lower(t,df):
    p=f_sf(t*t,1,df)/2
    return p if t<0 else 1-p

npi=[]
df=sum(complete)-2
factor=sqrt(sum(1/n for n in complete))
for label,t,obs,md,se,d in long['table4_NPI_subitems_t_p_mean_difference_SE_d']:
    l=t_lower(t,df)
    p2=2*min(l,1-l)
    dt=t*factor
    # Printed t and p can each round by half a final digit.
    pi=[t_lower(t+dt,df) for dt in (-.0005,.0005)]
    assert pi[0] < obs+.0005 and pi[1] >= obs-.0005,(label,pi,obs)
    assert abs(dt-d) < .0005,(label,dt,d)
    tlimits=sorted((md+v)/(se+s) for v in (-.0005,.0005) for s in (-.0005,.0005))
    assert tlimits[0] < t+.0005 and tlimits[-1] >= t-.0005,(label,tlimits,t)
    npi.append({'outcome':label,'t_printed':t,'p_printed':obs,
                'one_sided_lower_t_df30':rt(l),'p_lower_range_allowing_printed_t_rounding':list(map(rt,pi)),
                'two_sided_t_df30':rt(p2),'d_standard_equal_variance':rt(dt),'p_lt_0p05_two_sided':p2<.05})
assert [i['outcome'] for i in npi if i['p_printed'] < .05] == ['euphoria','apathy','appetite']
assert not any(i['p_lt_0p05_two_sided'] for i in npi)
out['koch_NPI_exploratory_checks']=npi

short=data['koch_2022']
n=short['table1_n_per_arm']
s=[100*c/d for c,d in zip(short['female_count'],n)]
assert s==short['female_pct']
out['koch_24week_APOE_percentage']={
    'printed':short['APOE_e4_carrier_printed_pct'],
    'conditional_on_table_arm_n':[100*c/d for c,d in zip(short['APOE_e4_carrier_count'],n)],
    'compatible_denominators_up_to_randomized_n':[
        [N for N in range(c,nmax+1) if p-.5 <= 100*c/N < p+.5]
        for c,nmax,p in zip(short['APOE_e4_carrier_count'],n,short['APOE_e4_carrier_printed_pct'])
    ],
    'female_positive_control':s,
}
nma=data['liu_2026_table1']
nma_long=nma['NCT05454540']
nma_short=nma['NCT03778151']
nma_jung=nma['NCT04260724']
assert nma_long[0] == nma_short[0]
assert nma_long[1] == list(reversed(complete))
assert [v[0] for v in nma_long[2]] == list(reversed(long['table1_age_mean']))
assert [v[0] for v in nma_long[3]] == [v[0] for v in reversed(long['table1_MMSE_mean_SD'])]
assert nma_short[1] != short['table1_n_per_arm']
assert nma_short[3] != short['table1_MMSE_mean_SD']
assert nma_short[1] == nma_jung[1] and nma_short[3] == nma_jung[3]
assert sorted(set(nma_long[4]) & set(nma_short[4])) == ['F1','F2']
out['liu_2026_koch_table1_crosswalk']={
    'same_author_year_labels_at_different_trial_ids':nma_long[0],
    'long_source_active_then_sham_week52_completers':complete,
    'long_NMA_as_printed_EG_then_CG_sample':nma_long[1],
    'long_source_reversed_age_means':list(reversed(long['table1_age_mean'])),
    'long_NMA_as_printed_age_means':[v[0] for v in nma_long[2]],
    'long_source_reversed_MMSE_means':[v[0] for v in reversed(long['table1_MMSE_mean_SD'])],
    'long_NMA_as_printed_MMSE_means':[v[0] for v in nma_long[3]],
    'short_NMA_shared_numeric_fields_with_NCT04260724':
        dict(zip(['N_EG','N_CG','MMSE_mean_EG','MMSE_SD_EG','MMSE_mean_CG','MMSE_SD_CG'],
            nma_short[1]+[v for row in nma_short[3] for v in row])),
    'fields_observed_in_both_Koch_rows':{'F1':'ADAS-Cog','F2':'MMSE'},
}
jung= data['jung_2024']
assert jung['table_column_order']==['sham','rTMS']
assert nma_short[1] == nma_jung[1] == jung['completed_table1_n']
assert nma_short[3] == nma_jung[3] == jung['baseline_table1_MMSE_mean_SD']
assert nma_short[2] == [jung['completed_all_pooled_age_mean_SD']]*2
out['liu_2026_koch_table1_crosswalk']['Jung_source_tables_sham_then_active']=jung['table_column_order']
out['liu_2026_koch_table1_crosswalk']['Jung_source_accuracy_age_pooled_not_grouped']=jung['completed_all_pooled_age_mean_SD']
out['liu_2026_koch_table1_crosswalk']['short_Koch_NMA_two_age_cells_match_Jung_pooled'] = True
print(json.dumps(out,ensure_ascii=False,indent=2))
