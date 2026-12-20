"""Public aggregate survival and denominator checks for two salivary ACC articles."""
from fractions import Fraction
import json

def count_matches(n,pct,digits=1):
    """Use decimal print with nearest rounding, ties rounded up."""
    target=Fraction(pct)/100
    h=Fraction(1,200*(10**digits))
    return [k for k in range(n+1) if target-h<=Fraction(k,n)<target+h]

def rate(x,n):
    return 100*float(Fraction(x,n))

def maximum_km(n,d):
    return Fraction(n-d,n)

def events_allowed_by_print(n,pct,digits=0):
    p=Fraction(pct)/100
    h=Fraction(1,200*(10**digits))
    return max(d for d in range(n+1) if maximum_km(n,d)>=p-h)

n=48
dead=13
nobs=16
order_rank=(dead+1)//2
sub5=count_matches(nobs,"56.3")
sub3=count_matches(nobs,"60.0")
assert sub5==[9] and sub3==[]
least_deaths_known=nobs-sub5[0]
assert order_rank==least_deaths_known==7
km_bound=maximum_km(n,order_rank)
wu={
 "enrolled":n,"gland_group_counts":[16,32],
 "full_published_OS_y1_y2_y5_pct":[95,91,87],
 "all_deaths":dead,"median_death_survival_print_months":16,
 "death_range_print_months":[1,80],
 "ordinary_death_median_rank":order_rank,
 "minimum_deaths_2y_given_death_median":order_rank,
 "minimum_deaths_5y_given_complete_timing_subset":least_deaths_known,
 "maximum_OS_given_7_events_fraction":str(km_bound),
 "maximum_OS_given_7_events_pct":100*float(km_bound),
 "maximum_deaths_2y_given_91_rounded":events_allowed_by_print(n,"91"),
 "maximum_deaths_5y_given_87_rounded":events_allowed_by_print(n,"87"),
 "complete_5y_or_death_subset_n":16,"subset_5y_print_survivor_candidates":sub5,
 "subset_3y_print_survivor_candidates":sub3,
 "neighboring_subset_3y_percentages":[rate(9,16),rate(10,16)],
 "rounding_gap_2y_91_percent":90.5-100*float(km_bound),
 "rounding_gap_5y_87_percent":86.5-100*float(km_bound),
 "distant_metastasis_pct":rate(22,48),
 "recurrence_pct":rate(14,48),
}
assert wu["maximum_deaths_2y_given_91_rounded"]==4
assert wu["maximum_deaths_5y_given_87_rounded"]==6

chen_n=58
follow_up_median_print=Fraction("32.9")
km_median_print=Fraction("32.5")
print_margin=Fraction(1,20)
assert km_median_print+print_margin < follow_up_median_print-print_margin
assert km_median_print+print_margin < Fraction("41.5")  # 42 month display: conservative nearest-integer lower edge
remain_at_least=chen_n//2
survival_lower=Fraction(remain_at_least,remain_at_least+8)
survival_lower_if_e_last_after=Fraction(remain_at_least,remain_at_least+7)
assert survival_lower>Fraction(1,2)
phase_a,phase_b=44,14
r_a,d_a=count_matches(phase_a,"4.5"),count_matches(phase_a,"6.8")
r_b,d_b=count_matches(phase_b,"50.0"),count_matches(phase_b,"35.7")
assert (r_a,d_a,r_b,d_b)==([2],[3],[7],[5])
r0_a,r0_b=phase_a-r_a[0]-d_a[0],phase_b-r_b[0]-d_b[0]
assert [r0_a,r0_b]==[39,2] and r0_a+r0_b==41
chen={
 "n":chen_n,"outcomes":[41,9,8],"each_outcome_pct_of_58":[rate(i,58) for i in (41,9,8)],
 "published_each_outcome_pct":[71.7,15.5,13.8],
 "any_denominator_le_58_matching_41_and_71_7":[d for d in range(41,59) if 41 in count_matches(d,"71.7")],
 "median_followup_print_months":float(follow_up_median_print),
 "median_OS_print_months":float(km_median_print),
 "maximum_exits_at_OS_median_if_ordinary_followup_median":29,
 "minimum_still_in_risk_set_just_after_that_time":remain_at_least,
 "KM_lower_at_OS_median_allowing_all_8_deaths":str(survival_lower),
 "KM_lower_pct_at_OS_median_allowing_all_8_deaths":100*float(survival_lower),
 "KM_lower_pct_if_42_month_latest_death_is_same_endpoint":100*float(survival_lower_if_e_last_after),
 "stage_group_counts":[phase_a,phase_b],
 "stage_counts_pct_of_58":[rate(phase_a,58),rate(phase_b,58)],
 "stage_nonrecurrence_pct_printed":[75.9,24.1],
 "stage_endpoint_counts_inferred_from_two_printed_rates_and_full_partition":[[r0_a,r_a[0],d_a[0]],[r0_b,r_b[0],d_b[0]]],
 "stage_nonrecurrence_pct_in_full_partition":[rate(r0_a,phase_a),rate(r0_b,phase_b)],
}
assert chen["any_denominator_le_58_matching_41_and_71_7"]==[]
assert [round(y,1) for y in chen["stage_counts_pct_of_58"]]==chen["stage_nonrecurrence_pct_printed"]
print(json.dumps({"wu":wu,"chen":chen},ensure_ascii=False,indent=2))
