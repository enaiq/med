#!/usr/bin/env python3
"""Recompute the audit from printed aggregate data; Python standard library only."""
import json
import math
from pathlib import Path
from statistics import NormalDist

d = json.loads(Path(__file__).with_name('inputs.json').read_text())
c, p, a, m = (d[k] for k in ('three_country', 'nyu_spouse', 'nyu_adult_child', 'economic_model'))
normal = NormalDist()
z = normal.inv_cdf(.975)

def chisq2(x, nx, y, ny):
    i,j,k,l = (x, nx-x, y, ny-y)
    value = (nx+ny)*(i*l-j*k)**2/(nx*ny*(i+k)*(j+l))
    return math.erfc(math.sqrt(value/2))

def interval(median, log_sd):
    return [median*math.exp(-z*log_sd), median*math.exp(z*log_sd)]

def hr_above1(median, log_sd):
    return 1-normal.cdf(-math.log(median)/log_sd)

def rounding(x, digits):
    h = .5*10**(-digits)
    return (x-h, x+h)

n = c['n']
assert [n[i]+n[i+3] for i in range(3)] == [52,51,52]
assert c['recruited_total']-c['excluded_uk_control'] == c['analysis_total'] == sum(n)
assert [x+y for x,y in zip(c['no_nh'],c['nh'])] == n
assert [x+y for x,y in zip(c['alive'],c['dead'])] == n
totals = {k:sum(c[k]) for k in c['printed_totals']}
diff = {k:c['printed_totals'][k]-totals[k] for k in totals}
assert diff == {'no_nh':0,'nh':0,'alive':1,'dead':2}
country_p = [chisq2(c['nh'][i], n[i], c['nh'][i+3], n[i+3]) for i in range(3)]
assert [round(v,3) for v in country_p] == c['printed_country_pearson_p']
lo, hi = m['spouse_nominal_95_interval']
median, s = m['spouse_hr_median'], m['spouse_log_sd']
reported_spread = math.log(hi/lo)/(2*z)
publo = rounding(lo,3)
pubhi = rounding(hi,3)
spread_range = [math.log(pubhi[0]/publo[1])/(2*z),math.log(pubhi[1]/publo[0])/(2*z)]
paramrange = rounding(s,4)
assert spread_range[0] > paramrange[1]
public_hr = float(p['unadjusted_hr_printed_as_string'])
public_chi = float(p['unadjusted_wald_chi_sq'])
rlo,rhi = rounding(public_hr,3)
clo,chi = rounding(public_chi,2)
wald_range = [abs(math.log(rhi))/math.sqrt(chi), abs(math.log(rlo))/math.sqrt(clo)]
assert wald_range[0] < s < wald_range[1]
zh=d['zhang']
pair_share=100*(p['later_n']+zh['joling_pair_randomized'])/zh['reported_family_total']
assert round(pair_share,1)==zh['reported_pair_sample_percent']
ratings_overlap=sorted(set(zh['quality_moderate_cited']) & set(zh['quality_low_cited']))
assert ratings_overlap==['Mittelman 1996']
assert len(zh['quality_moderate_cited'])-zh['quality_moderate_stated']==1
costs=zh['joling_cost_table3_adjusted']
assert zh['quoted_adjusted_cost_eur']==costs['total_patient'][0]
assert zh['quoted_adjusted_cost_eur']!=costs['informal_care'][0]
t,c0 = p['adjusted_model_medians_t_c_days']
tu,cu = p['unadjusted_model_medians_t_c_days']
assert t-c0==zh['quoted_model_time_days'] and zh['quoted_model_time_days'] not in (t,c0)

x,y = p['competition_40pct_t_c_days']
kn,jn = a['randomized_t_c']; k,j = a['residential_placement_t_c']
result = {
  'lanzhou_review':{
    'moderate_citations_printed':len(zh['quality_moderate_cited']),
    'same_article_cited_under_both_quality_levels':ratings_overlap,
    'two_dyadic_samples_pct_of_reported_family_total':pair_share,
    'quoted_cost_minus_informal_care_cost_eur':zh['quoted_adjusted_cost_eur']-costs['informal_care'][0],
    'reference_adjusted_costs_eur_mid_lower_upper':costs,
  },
  'three_country': {
    'analysis_n':sum(n), 'totals_from_six_columns':totals,
    'published_death_section_total':c['printed_totals']['alive']+c['printed_totals']['dead'],
    'printed_minus_six_columns':diff, 'country_nh_pearson_p':country_p,
  },
  'spouse_nyu':{
    'early_subset_share_of_parent':p['early_n']/p['later_n'],
    'model_median_difference_days':t-c0, 'unadjusted_model_median_difference_days':tu-cu, 'difference_at_40pct_competing_incidence_days':x-y,
    'adjusted_relative_hazard_decrease':1-median,
    'simple_observed_first_placements_fraction_t_c':[q/n0 for q,n0 in zip(p['placed_first_t_c'],p['randomized_t_c'])],
    'adjusted_wald_logsd':abs(math.log(p['adjusted_hr_p'][0]))/math.sqrt(p['adjusted_wald_chi_sq']),
    'unadjusted_wald_logsd':abs(math.log(public_hr))/math.sqrt(public_chi),
    'unadjusted_wald_logsd_range_allowing_rounding':wald_range,
  },
  'adult_child':{
    'km_mean_difference_days':a['km_mean_t_c_days'][0]-a['km_mean_t_c_days'][1],
    'simple_observed_residential_placement_fraction_t_c':[k/kn,j/jn],
  },
  'econ_spouse':{
    'printed_table_vs_appendix_spouse_effect_years':[m['spouse_years_table1_footnote_c'],m['spouse_years_appendix_D2']],
    'lognormal_parameter_ci':interval(median,s),
    'ci_implied_center':math.sqrt(lo*hi),'ci_implied_log_sd':reported_spread,
    'ci_implied_log_sd_range_allowing_rounding':spread_range,
    'printed_log_sd_range_allowing_rounding':paramrange,
    'probability_hr_gt_one_from_printed_parameter':hr_above1(median,s),
    'probability_hr_gt_one_from_printed_interval_spread':hr_above1(median,reported_spread),
    'economic_model_mean_community_difference_days_365_25':m['mean_additional_community_years']*365.25,
  }
}
print(json.dumps(result,ensure_ascii=False,indent=2))
