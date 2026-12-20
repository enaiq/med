#!/usr/bin/env python3
"""Offline audit of public aggregate counts from the three main publications."""
import calendar
import json
from fractions import Fraction as F
from math import comb, erfc, exp, lgamma, log, log1p, sqrt
from functools import lru_cache


def betacf(a,b,x):
    """Continued fraction of the incomplete beta; tests below use the t CDF."""
    tiny=1e-300
    qab=a+b
    qap=a+1.0
    qam=a-1.0
    c=1.0
    d=1.0-qab*x/qap
    if abs(d)<tiny:
        d=tiny
    d=1.0/d
    h=d
    for m in range(1,400):
        k=2*m
        v=m*(b-m)*x/((qam+k)*(a+k))
        d=1.0+v*d
        if abs(d)<tiny:
            d=tiny
        c=1.0+v/c
        if abs(c)<tiny:
            c=tiny
        d=1.0/d
        h*=d*c
        v=-(a+m)*(qab+m)*x/((a+k)*(qap+k))
        d=1.0+v*d
        if abs(d)<tiny:
            d=tiny
        c=1.0+v/c
        if abs(c)<tiny:
            c=tiny
        d=1.0/d
        delta=d*c
        h*=delta
        if abs(delta-1)<3e-15:
            return h
    raise ArithmeticError("incomplete beta did not converge")


def student_p(t, df):
    """Two-sided Student P for a fixed t and degrees of freedom."""
    x=df/(df+t*t)
    a,b=df/2.,0.5
    if x>=1.0:
        return 1.0
    w=exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    if x<(a+1.)/(a+b+2.):
        return w*betacf(a,b,x)/a
    return 1.-w*betacf(b,a,1.-x)/b


def metric(m1,s1,m2,s2,tprint,pprint):
    n=41
    d=m1-m2
    exact_t=d*sqrt(n/(s1*s1+s2*s2))
    lo=(d-.01)*sqrt(n/((s1+.005)**2+(s2+.005)**2))
    hi=(d+.01)*sqrt(n/((s1-.005)**2+(s2-.005)**2))
    # Conservative separate bound for equal variance, unequal n up to 41.
    pooled_t_upper=(d+.01)*sqrt(n/2)/(min(s1,s2)-.005)
    r_to_get_t=(s1*s1+s2*s2-n*(d/tprint)**2)/(2*s1*s2)
    return {
        'printed_earlier_mean_sd': [m1,s1],
        'printed_later_mean_sd':[m2,s2],
        'printed_t_p':[tprint,pprint],
        'two_sample_n41_t_and_p_df80':[round(exact_t,8), round(student_p(exact_t,80),16)],
        'independent_Welch_t_rounding_envelope_n41_each':[round(lo,8),round(hi,8)],
        'pooled_t_coarse_upper_if_each_n_at_most_41': round(pooled_t_upper,8),
        'paired_correlation_needed_to_reproduce_printed_t':round(r_to_get_t,8),
        'paired_two_sided_p_at_printed_t_df40':round(student_p(tprint,40),16),
        'independent_two_sided_p_at_printed_t_df80':round(student_p(tprint,80),16),
    }


def ctable(a,b,c,d):
    n=a+b+c+d
    r,s=a+b,c+d
    aa,bb=a+c,b+d
    stat=F(n*(a*d-b*c)**2,r*s*aa*bb)
    probs=[F(comb(aa,k)*comb(bb,r-k),comb(n,r))
           for k in range(max(0,r-bb),min(r,aa)+1)]
    obs=F(comb(aa,a)*comb(bb,r-a),comb(n,r))
    exact=sum(p for p in probs if p<=obs)
    return float(stat),erfc(sqrt(float(stat)/2)),float(exact)


# Table 1 manuscript lists both chi-square statistic and a p-value.
cr_data=[
('sex',[4,1,33,3],.679,.418),
('age',[23,3,12,1],.139,1.),
('T_category',[20,0,17,4],4.221,.107),
('regional_nodal_row',[8,1,29,3],.024,1.),
('induction_group',[31,4,6,0],.760,1.),
('consolidation_group',[8,2,29,2],1.576,.245),
('concurrent_regimen_group',[24,4,13,0],2.058,.288),
]
# Audit the seven eligible rows; the disease-testing row is outside this packet.
cr={}
for name,cells,tprint,pprint in cr_data:
    chi,pchi,pf=ctable(*cells)
    chi_ok=round(chi,3)==tprint
    pf_ok=round(pf,3)==pprint
    assert chi_ok and pf_ok
    cr[name]={'n':sum(cells),'printed_chi2':tprint,'printed_p':pprint,
              'Pearson_chi2':round(chi,8),'Pearson_P':round(pchi,8),'Fisher_two_sided_P':round(pf,8)}
metrics={
 'weight': metric(55.65,8.75,54.73,8.65,.476,.635),
 'BMI': metric(22.65,2.90,22.27,2.83,.594,.554),
 'Hb': metric(123.15,14.39,112.39,14.20,3.723,.000),
 'Alb': metric(42.20,2.92,40.10,2.93,3.266,.002),
 'Lym': metric(1.76,.64,.60,.34,10.245,.000)
}
assert metrics['Hb']['pooled_t_coarse_upper_if_each_n_at_most_41'] < 3.7225
assert metrics['Hb']['paired_two_sided_p_at_printed_t_df40'] > .0005
assert all(metrics[k]['independent_Welch_t_rounding_envelope_n41_each'][0] < metrics[k]['printed_t_p'][0] <
           metrics[k]['independent_Welch_t_rounding_envelope_n41_each'][1] for k in metrics if k!='Hb')


@lru_cache(None)
def km_support(n):
    """All distinct positive or zero unweighted KM values by a fixed time."""
    if n==0:
        return frozenset((F(1),))
    old=km_support(n-1)
    return old|frozenset((F(1),))|frozenset(s*F(n-1,n) for s in old)


cfs=F('90.09')/100
p11=km_support(11)
step_below=max(k for k in p11 if k<cfs)
step_above=min(k for k in p11 if k>cfs)
assert step_below==F(9,10) and step_above==F(10,11)
assert not any(abs(k-cfs)<=F(1,20000) for k in p11)
old_new=[9,39]
printed=[38,8]
permutations=[p for p in (printed,printed[::-1]) if all(a<=b for a,b in zip(p,old_new))]
assert permutations==[[8,38]]
m=[110,7,27]
ajcc=[10,22,61,8,43]
assert sum(m)==sum(ajcc)==144
out={
 'Yuan_2022':{
    'Figure_2_zero_month_All_NED_nonNED':[59,48,11],
    'Table_4_3y_5y_nonNED_CFS_percent':[90.09,90.09],
    'CFS_ordinary_unweighted_KM_n_at_most_11':{
        'all_distinct_support_size':len(p11),
        'nearest_lower_and_upper_percent':[round(float(k)*100,8) for k in (step_below,step_above)],
        'probability_bins_matching_printed_percent':sum(abs(k-cfs)<=F(1,20000) for k in p11),
        'two_or_more_event_survival_upper_percent':round(900/11,8),
    },
    'Table_5_DFS_year_groups_univariate_earlier_later':old_new,
    'Table_5_DFS_year_groups_multivariable_as_printed':printed,
    'ordering_compatible_if_nested_complete_cases':permutations,
    'Table_5_DFS_smoking_groups_multivariable_as_printed':printed,
    'abstract_all_DFS_and_text_M0_DFS_3y_5y_percent':[73.4,69.0],
    'Table_4_NED_PFS_3y_5y_percent':[73.4,69.0],
    'Table_5_M0_DFS_5y_percent':71.8,
    'Table_5_DFS_n_as_described_univariate_M0_M1':[45,3],
    'last_follow_up_april_day_print':[31,30],
    'days_calendar_april_2020':calendar.monthrange(2020,4)[1],
    'site_census_anal_canal_perianal':[51,8],
 },
 'Liu_2025_Hunan':{
    'n':41,
    'measures':metrics,
    'table_1_pearson_and_fisher_comparison':cr,
    'main_response_margins':[37,2,1,1],
 },
 'Lu_2020_multicenter':{
    'n':144,'hospital_count':11,
    'hospital_name_count_same_as_Yuan_cohort':46,
    'M0_M1_unknown':m,'AJCC_I_II_III_IV_unknown':ajcc,
    'minimal_cardinality_gap_M1_vs_AJCC_IV':abs(ajcc[3]-m[1]),
    'two_declared_source_frames_recruitment_years':[[2007,2018],[1975,2018]],
 },
 'AJCC_version_control':{
    'M1_stage':{'8':'IV','9':'IV'},
    'reassigned_early_advanced_groups': [
        ['T1_or_T2_N1_M0','IIIA','IIB'],
        ['T3_N0_M0','IIB','IIIA'],
        ['T3_N1_M0','IIIC','IIIA']],
 }
}
if __name__=='__main__':
    print(json.dumps(out,indent=2,ensure_ascii=False,sort_keys=True))
