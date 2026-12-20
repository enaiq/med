#!/usr/bin/env python3
"""Offline checks of published R193 aggregate counts and print precision."""

from fractions import Fraction
from math import atan, comb, cos, gamma, pi, sqrt
import json


def numerators(display, den):
    """display is an integer in units of 0.1 percentage points; inclusive edges."""
    return [num for num in range(den+1) if 2*abs(1000*num-display*den)<=den]


def solutions(display, max_n):
    return [[k,n] for n in range(1,max_n+1) for k in numerators(display,n)]


def common(prints, low_n, high_n):
    return {n:[numerators(p,n) for p in prints] for n in range(low_n,high_n+1)
            if all(numerators(p,n) for p in prints)}


def fisher(a,b,c,d):
    """Exact, two-sided probability-ordering test."""
    n,r,k=a+b+c+d,a+b,a+c
    def w(x):
        return comb(k,x)*comb(n-k,r-x)
    w0=w(a)
    return float(Fraction(sum(w(x) for x in range(max(0,r-(n-k)),min(k,r)+1)
                              if w(x)<=w0),comb(n,r)))


def t_two_tail(t,df):
    """Student tail via smooth finite integral; Simpson quadrature."""
    x0=atan(abs(t)/sqrt(df))
    x1=pi/2
    n=4096
    h=(x1-x0)/n
    def f(x):
        return cos(x)**(df-1)
    inner=sum((4 if i%2 else 2)*f(x0+i*h) for i in range(1,n))
    return 2*gamma((df+1)/2)/(sqrt(pi)*gamma(df/2))*h*(f(x0)+inner+f(x1))/3


# Shengjing Hospital 2017–2022, 2024 formal abstracts.
bv, aph, prior_ftld = 39,36,70
pnfa,sd = 14,22
r_bv=[487,265]
r_aph=[382,265,235]
bv_individual={p:solutions(p,bv) for p in r_bv}
aph_individual={p:solutions(p,aph) for p in r_aph}
possible_prior_bv_aph=[[n,prior_ftld-n] for n in range(prior_ftld-aph,bv+1)]
joint_bv=common(r_bv,1,250)
assert bv_individual=={487:[[19,39]],265:[[9,34]]}
assert common(r_aph,1,aph)=={34:[[13],[9],[8]]}
assert min(joint_bv)==113 and joint_bv[113]==[[55],[30]]
assert [n for n,_ in possible_prior_bv_aph if n in joint_bv]==[]
assert [a for b,a in possible_prior_bv_aph if b in (34,) or b in (39,)]==[36,31]
assert sum([pnfa,sd])==aph and bv+aph==75
assert numerators(187,75)==[14] and numerators(293,75)==[22]
assert numerators(43,70)==[3] and numerators(444,63)==[28]


# Xuanwu 2016 official issue abstract, onset ages and clinical subtype counts.
n1,n2,m1,m2,s1,s2=7,5,56,61,5,5
def totals(n,m):
    return [x for x in range((m-1)*n,(m+1)*n+1) if 2*abs(x-m*n)<=n]
tot1,tot2=totals(n1,m1),totals(n2,m2)
diff_max=Fraction(max(tot2),n2)-Fraction(min(tot1),n1)
df_pooled=n1+n2-2
se_min=4.5*sqrt(1/n1+1/n2)
t_max=float(diff_max)/se_min
t_cont=6/se_min
t_center=(m2-m1)/(5*sqrt(1/n1+1/n2))
v1,v2=s1*s1/n1,s2*s2/n2
df_welch=(v1+v2)**2/(v1*v1/(n1-1)+v2*v2/(n2-1))
p_bound=t_two_tail(t_max,df_pooled)
assert diff_max==Fraction(204,35)
assert p_bound>.05 and t_two_tail(t_cont,df_pooled)<.05


# Independent Netherlands clinical PPA follow-up, abstract and Results.
nl_size=[24,22,18]
nl_abstract_counts=[14,12,15]
nl_results_atypical,nl_results_additional_mnd=12,1
nl_reported_total=42
assert sum(nl_size)==64 and numerators(656,64)==[42]
assert sum(nl_abstract_counts)==41
assert 14+15+nl_results_atypical+nl_results_additional_mnd==nl_reported_total


# Tianjin e7948: separately published formal abstract/Results excerpt already obtained.
tj_n,tj_main=133,[90,16,15]
assert [numerators(p,tj_n) for p in [677,120,113]]==[[90],[16],[15]]
assert sum(tj_main)==121
assert numerators(877,tj_n)==[] and max(x[1] for x in solutions(877,tj_n))==130

r={
"shengjing_2024":{
    "enrolled_bv_aph":[bv,aph],"enrolled_pnfa_sd":[pnfa,sd],
    "prior_ftld_total":prior_ftld,"possible_prior_bv_aph_pairs":possible_prior_bv_aph,
    "bv_each_printed_rate_candidates":bv_individual,
    "aph_each_printed_rate_candidates":aph_individual,
    "aph_joint_candidate":common(r_aph,1,aph),
    "first_bv_joint_rounding_denominator_if_unit_unspecified":min(joint_bv),
    "first_bv_joint_candidate_numerators":joint_bv[min(joint_bv)],
    "ftld_and_ad_prior_correct_counts_and_denominators":[[3,70],[28,63]],
    "two_sided_fisher_p_for_prior_correct_vs_other_given_margins":fisher(3,67,28,35),
    "odds_ratio_ftld_vs_ad_prior_correct":(3*35)/(67*28),
},
"xuanwu_2016":{
    "subtype_n":[n1,n2],"displayed_mean_sd":[[m1,s1],[m2,s2]],
    "integer_sum_grid":[tot1,tot2],
    "mean_difference_upper_integer_ages":float(diff_max),
    "common_se_lower_bound":se_min,
    "absolute_t_upper_from_integer_ages":t_max,
    "ordinary_two_sided_p_lower_from_integer_ages":p_bound,
    "t_at_printed_centers":t_center,
    "pooled_two_sided_p_at_printed_centers":t_two_tail(t_center,df_pooled),
    "welch_df_at_printed_centers":df_welch,
    "welch_two_sided_p_at_printed_centers":t_two_tail(t_center,df_welch),
    "continuous_age_relaxed_t_upper":t_cont,
    "continuous_age_relaxed_two_sided_p_lower_df10":t_two_tail(t_cont,df_pooled),
},
"netherlands_ppa_followup":{
    "sv_nfv_lv_case_counts":nl_size,
    "reported_overall_ppa_plus":nl_reported_total,
    "abstract_focus_endpoint_counts_sv_nfv_lv":nl_abstract_counts,
    "abstract_focus_counts_sum":sum(nl_abstract_counts),
    "overall_ppa_plus_rate":nl_reported_total/64,
    "results_atypical_parkinsonism_counts":[5,6,1],
    "candidate_nfv_including_additional_mnd":nl_results_atypical+nl_results_additional_mnd,
},
"tianjin_2017":{
    "group_size":tj_n,"three_named_group_counts":tj_main,
    "unnamed_by_those_three_counts_remainder":tj_n-sum(tj_main),
    "atrophy_display_87_7_all_fraction_candidates_up_to_133":solutions(877,tj_n),
}
}
print(json.dumps(r,indent=2,sort_keys=True))
