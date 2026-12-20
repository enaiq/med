"""Recompute published aggregates for adult hemifacial spasm studies."""
from fractions import Fraction
from math import sqrt
import json

def rate(a,b):
    return 100*a/b

def printed_pct_candidates(p,n):
    return [a for a in range(n+1) if 2*(100*a-p*n)>=-n and 2*(100*a-p*n)<n]

n=88
largest_lower=21.5
overall_mean_upper=2.35
overall_sd_print_upper=1.55
gap=largest_lower-overall_mean_upper
ss_extreme=n*gap**2/(n-1)
a,b=49,32
# Bound a member's deviation by sqrt(n_g-1) population SD. This
# upper bound also applies when the printed SD is sample-based.
max_immediate=18.55+5.65*sqrt(a-1)
max_delayed=36.15+7.25*sqrt(b-1)
assert max(max_immediate,max_delayed)<12*largest_lower
# The extreme sits in the residual stratum, not in either cure stratum.
# Combine the two disjoint cure strata within the rest-of-cohort scatter.
ss_immediate=(a-1)*(5.55/12)**2
ss_delayed=(b-1)*(7.15/12)**2
ss_between=a*b/(a+b)*((36.05-18.55)/12)**2
ss_combined=ss_extreme+ss_immediate+ss_delayed+ss_between
fu={
 "n":n,"maximum_print_years":22,
 "mean_print_years":2.3,"sd_print_years":1.5,
 "maximum_rounding_lower_years":largest_lower,"mean_rounding_upper_years":overall_mean_upper,
 "sd_rounding_upper_years":overall_sd_print_upper,
 "largest_alone_min_population_SD_years":sqrt(ss_extreme/n),
 "largest_alone_min_sample_SD_years":sqrt(ss_extreme/(n-1)),
 "within_cure_group_max_bound_months":[max_immediate,max_delayed],
 "combined_scatter_components_year_squared":[ss_extreme,ss_immediate,ss_delayed,ss_between],
 "combined_min_population_SD_years":sqrt(ss_combined/n),
 "combined_min_sample_SD_years":sqrt(ss_combined/(n-1)),
 "Welch_t_for_mean_duration_delayed_minus_immediate":(36.1-18.5)/sqrt(5.6**2/a+7.2**2/b),
 "outcome_counts":[49,32,4,3],
 "outcome_each_pct":[rate(i,n) for i in (49,32,4,3)],
 "effective_rate_pct":rate(49+32,n),
 "delay_time_bin_counts":[2,3,13,12,2],
 "middle_time_bins_pct_of_delays":rate(13+12,32),
 "middle_time_bins_pct_of_full_cohort":rate(13+12,n),
}
assert fu["largest_alone_min_population_SD_years"]>overall_sd_print_upper
assert sum(fu["outcome_counts"])==88 and sum(fu["delay_time_bin_counts"])==32
assert round(fu["effective_rate_pct"],2)==92.05

adult=[
 ("qilu",48,35,12,1),
]
other={key:{"full_n":alln,"outcomes":[early,delay,persist],"early_pct":rate(early,alln),
            "delayed_pct_full":rate(delay,alln),"delayed_pct_among_the_cured":rate(delay,early+delay),
            "reported_effect_pct":rate(early+delay,alln)} for key,alln,early,delay,persist in adult}
source_n,immediate,cases=500,308,140
exclusions=[2,3,39,8]
delayed=102
xuanwu={"preselection_n":source_n,"excluded_non_immediate_other_categories_as_aggregate":sum(exclusions),
        "immediate_resolution_excluded":immediate,"residual_model_n":cases,"event_and_comparator":[delayed,38],
        "delayed_cure_pct_model":rate(delayed,cases),
        "printed_95_percent_count_candidates_with_102_finally_cured":printed_pct_candidates(95,delayed),
        "printed_95_percent_candidate_fraction_of_model_cohort":str(Fraction(97,cases)),
        "printed_95_percent_candidate_pct_of_model_cohort":rate(97,cases),
        "immediate_group_pct_of_500":rate(immediate,source_n),
        "immediate_group_pct_of_two_selected_statuses":rate(immediate,immediate+cases)}
assert sum(exclusions)+immediate+cases==source_n
assert xuanwu["printed_95_percent_count_candidates_with_102_finally_cured"]==[97]
print(json.dumps({"fu":fu,"qilu":other["qilu"],"xuanwu":xuanwu},ensure_ascii=False,indent=2))
