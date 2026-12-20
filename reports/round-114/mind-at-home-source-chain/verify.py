#!/usr/bin/env python3
"""Published aggregate reconciliation for MIND at Home. No individual data."""
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction as F
from math import erfc, exp, lgamma, log, sqrt
from pathlib import Path
import json

i=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
m=i["MIND_original"]; c=i["direct_CN_team_Xu_2026"]; g=i["indirect_CN_anchor"]
z95=1.959963984540054

def rnd(x,p):
    if isinstance(x,F): x=D(x.numerator)/D(x.denominator)
    return str(D(str(x)).quantize(D(1).scaleb(-p),rounding=ROUND_HALF_UP))

def band(s):
    d=D(s); h=D(".5").scaleb(d.as_tuple().exponent)
    return d-h,d+h

def chi_df1(x):
    return erfc(sqrt(float(x)/2))

def prop_candidates(n,s):
    lo,hi=map(F,band(s))
    return [j for j in range(n+1) if lo<=F(j*100,n)<=hi]

def cells_pearson(a,b,c,d):
    return F((a+b+c+d)*(a*d-b*c)**2,(a+b)*(c+d)*(a+c)*(b+d))

trans=m["transition"]
na,nc=m["randomized"]["active"],m["randomized"]["control"]
A=prop_candidates(na,trans["active_percent"]); C=prop_candidates(nc,trans["control_percent"])
assert len(A)==len(C)==1
chi=cells_pearson(A[0],na-A[0],C[0],nc-C[0])
assert rnd(chi,2)==trans["pearson_chi2"] and rnd(chi_df1(chi),3)==trans["p"]
a,b=trans["mean_days"]; d=a-b
assert d==g["intermediary_difference_days"] and trans["hazard_ratio"]==g["intermediary_hr"]
l0,l1=band(g["intermediary_logrank_chi2"])
ilo,ihi=chi_df1(l1),chi_df1(l0)
flo,fhi=map(float,band(g["intermediary_logrank_p"]))
assert ilo>fhi or ihi<flo
assert rnd(chi_df1(trans["logrank_chi2"]),3)==trans["logrank_p"]
ext=trans["extended"]
assert ext["logrank_chi2"]==g["intermediary_logrank_chi2"]
assert ext["median_days"][0]-ext["median_days"][1]==ext["difference_days"]
assert rnd(chi_df1(ext["logrank_chi2"]),3)==ext["p"]

tabs=m["table3"]
assert tabs["18mo_visit_active_subset"] <= tabs["full_active_n"] == na
rs=tabs["participant_in_person_range_subset"]
rv=tabs["participant_in_person_range_all"]
assert rs[1]>rv[1]
months=m["followup_months"]
contact_mean=D(tabs["full_all_nonmessage_contacts_mean"])
contact_sd=D(tabs["full_all_nonmessage_contacts_sd"])
monthly_mean=contact_mean/months
monthly_sd=contact_sd/months
assert rnd(monthly_mean,1)==tabs["prose_monthly_mean"]
assert tabs["prose_monthly_sd"]==tabs["full_all_nonmessage_contacts_sd"]
assert i["MIND_relatives"]["tanner_repeat_contact_prose"]==[tabs["prose_monthly_mean"],tabs["prose_monthly_sd"]]
mean_lo,mean_hi=band(tabs["prose_monthly_mean"])
total_person_max=tabs["full_all_nonmessage_contacts_range"][1]
# For ordinary samples of n>=3 monthly counts in [0,M], n/(n-1)<=3/2.
# Also mean upper bound here is < M/2, making the right side monotone.
monthly_sd_upper_if_at_least_3_integer_contact_counts=(D("1.5")*mean_hi*(D(total_person_max)-mean_hi)).sqrt()
assert monthly_sd_upper_if_at_least_3_integer_contact_counts < band(tabs["prose_monthly_sd"])[0]

excess_width = float(band(c["fig4_MIND_qol_ci"][1])[1]-band(c["fig4_MIND_qol_ci"][0])[0])
lowest_g = float(band(c["fig4_MIND_qol_smd"])[0])

def hedges_J(df):
    x=df/2
    return exp(lgamma(x)-lgamma(x-0.5)-0.5*log(x))

def raw_width(n1,n2,g_value=0.0):
    # Conventional two-independent-group g, using the standard first-order d variance
    # transformed by J; dropping the nonnegative g^2 term supplies a permissive lower bound.
    df=n1+n2-2
    correction=hedges_J(df)
    return 2*z95*sqrt(correction**2*(1/n1+1/n2)+g_value**2/(2*df))

def minwidth_at_n(n,g_value=0.0):
    return min(raw_width(a,n-a,g_value) for a in range(2,n-1))

def minwidth_up_to(n,g_value=0.0):
    return min(minwidth_at_n(n0,g_value) for n0 in range(4,n+1))

def first_n(g_value, max_width=excess_width):
    return next(n for n in range(4,501) if minwidth_at_n(n,g_value)<=max_width)

ql=m["table4"]["18_month_observed"]
bounds={k:minwidth_up_to(n) for k,n in ql.items() if k.startswith(("QOL","ADRQL"))}
assert min(bounds.values())>excess_width
max_g=float(band(c["fig4_MIND_qol_smd"])[1])
assert max_g < bounds["QOL_AD_self"]/2 and max_g < bounds["QOL_AD_informant"]/2
width_at_randomized=raw_width(na,nc,float(c["fig4_MIND_qol_smd"]))
qol_g=float(c["fig4_MIND_qol_smd"])
# At published g, jitter by <0.005 inside its rounded bin can yield the cited bounds.
a0,b0=map(float,band(c["fig4_MIND_qol_smd"]))
compatible_full=[]
for j in range(1,1000):
    q=a0+(b0-a0)*j/1000
    h=raw_width(na,nc,q)/2
    if [rnd(q-h,2),rnd(q+h,2)]==c["fig4_MIND_qol_ci"]:
        compatible_full.append(q)
assert compatible_full

mood=c["fig3_MIND_csdd"]
mood_w=float(band(mood["ci"][1])[1]-band(mood["ci"][0])[0])
mood_glo=float(band(mood["smd"])[0])
mood_n=ql["CSDD"]
mood_w_min=minwidth_up_to(mood_n)
assert mood_w_min>mood_w

depression_rounded = [rnd(y,2) for y in c["main_depression_ci"]]
assert c["abstract_depression_ci_as_visible"][0]==depression_rounded[0]
assert D(c["abstract_depression_ci_as_visible"][1])==-D(depression_rounded[1])

out={
"same_published_composite":{
"unweighted_event_count_candidates_active_control":[A,C],
"Pearson_chi2":rnd(chi,9),"Pearson_df1_p":rnd(chi_df1(chi),9),
"main_logrank_df1_p":rnd(chi_df1(trans["logrank_chi2"]),9),
"circulated_logrank_df1_p":rnd(chi_df1(g["intermediary_logrank_chi2"]),9),
"circulated_chi2_rounding_p_range":[rnd(ilo,9),rnd(ihi,9)],
"reproduced_residence_time_difference_days":d,
"extended_window_median_difference_days":ext["difference_days"],
"extended_logrank_p_from_same_chi2_as_circulated":rnd(chi_df1(ext["logrank_chi2"]),9),
"printed_hr_difference_from_one_percent":rnd(100*(1-D(trans["hazard_ratio"])),2)},
"samus_contact_summary":{
"all_vs_18mo_active_population":[tabs["full_active_n"],tabs["18mo_visit_active_subset"]],
"all_vs_18mo_active_person_visit_max":[rv[1],rs[1]],
"full_contact_18month_mean_fixed_period_to_month":rnd(monthly_mean,9),
"full_contact_18month_sd_fixed_period_to_month":rnd(monthly_sd,9),
"prose_monthly_sd_printed":tabs["prose_monthly_sd"],
"conditional_bounded_monthly_count_sd_max_n_at_least_3":rnd(monthly_sd_upper_if_at_least_3_integer_contact_counts,9),
"ratio_phone_to_all_excluding_messages_percent":rnd(D(tabs["full_nonmessage_phone_mean"])/contact_mean*100,9)},
"xu_figure4_precision_checks":{
"observed_endpoint_total_n_by_instrument":{k:v for k,v in ql.items() if k in bounds},
"maximum_ci_width_under_figure_rounding":rnd(excess_width,9),
"lower_bounds_hedges_CI_widths_in_any_split_of_observed_n_or_less_zero_squared_effect_term":{k:rnd(v,9) for k,v in bounds.items()},
"minimum_total_ignoring_squared_effect_term":first_n(0.0),
"maximum_lower_limit_if_raw_QOL_AD_itself_used_by_observed_n":{k:rnd(max_g-bounds[k]/2,9) for k in ("QOL_AD_self","QOL_AD_informant")},
"minimum_total_using_g_lower_rounding_edge":first_n(lowest_g),
"width_near_full_randomized_counts_and_display_g":rnd(width_at_randomized,9),
"first_g_grid_example_when_full_randomized_counts_used":rnd(compatible_full[0],9)
},
"xu_figure3_csdd_precision_checks":{
"observed_n":mood_n,"maximum_width_after_rounding":rnd(mood_w,9),
"minimum_width_by_observed_n_even_dropping_squared_effect_term":rnd(mood_w_min,9),
"minimum_total_using_g_lower_rounding_edge":first_n(mood_glo,mood_w)},
"xu_abstract_upper_sign":{
"visible_abstract_ci":c["abstract_depression_ci_as_visible"],
"body_ci_rounded_like_abstract":depression_rounded
},
"trial_identity":{
"pilot_randomized_total":na+nc,"pilot_diagnosis_groups_sum":m["randomized"]["dementia"]+m["randomized"]["MCI"],
"published_caregiver_analysis_dyads":i["MIND_relatives"]["tanner_dyads"],
"published_unique_caregiver_count":i["MIND_relatives"]["tanner_unique_caregivers"],
"same_trial_utilization_n":i["MIND_relatives"]["amjad_n"],
"distinct_followon_registration":i["MIND_relatives"]["distinct_followon_registry"]
}}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
