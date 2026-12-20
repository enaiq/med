#!/usr/bin/env python3
"""R189: independent arithmetic from formal published group summaries."""
import json
from fractions import Fraction as F

def p(x, places=9):
    return round(float(x), places)

def lower_mean_from_odd_median(n, a, m, b):
    k = n//2
    return (k*a+k*m+b)/n

def lower_mean_from_even_median(n, a, m, b):
    k = n//2
    if n==2:
        return (a+b)/2  # Ignore the median constraint here for a conservative bound.
    return ((k-1)*a+k*m+b)/n

low_age, med_age, top_age = map(F,(33,52,67))
half_year = F("0.5")
lower_exact = lower_mean_from_odd_median(7,low_age,med_age,top_age)
lower_broad = {n:p((lower_mean_from_odd_median if n%2 else lower_mean_from_even_median)(
    n,low_age-half_year,med_age-half_year,top_age-half_year)) for n in range(2,8)}
mean_top = F(44)+half_year
assert lower_exact == 46
assert min(lower_broad.values()) == 45.5 > mean_top

# The timepoints in the primary Yin abstract and in the citing editorial.
yrs = [1,3,5]
survival_print_percent = list(map(F,("40.7","15.6","9.8")))
durations = [12,24,24]
narrow = sum(t*v/100 for t,v in zip(durations,survival_print_percent))
rounded = sum(t*(v-F("0.05"))/100 for t,v in zip(durations,survival_print_percent))
comment_mean_top = F(7)+F("0.5")
assert rounded == F("10.95") and rounded > comment_mean_top
assert yrs[-1]*12==sum(durations)

# Published denominators have different meanings. No patient partitions are reconstructed.
intimal_asan, asin_all, newly_labeled = 13,48,7
count_disease_deaths, review_fu = 29,34
nearest = lambda n,d:p(F(100*n,d),6)
out = {
 "Mixed_China_2020_age":{
   "reported_combined_cohort":7,
   "reported_min_median_max":[33,52,67],
   "reported_mean":44,
   "minimum_mean_with_exact_summary_7":p(lower_exact),
   "minimum_mean_after_broad_rounding_by_available_n":lower_broad,
   "largest_mean_rounding_to_printed_44_upper_edge":p(mean_top),
   "minimum_gap_accounting_for_rounding":p(F(str(min(lower_broad.values())))-mean_top),
 },
 "Yin_primary_and_editorial":{
  "cohort_quoted_in_editorial":442,
  "primary_abstract_median_months":7,
  "editorial_mean_label_months":7,
  "published_followup_landmarks_years":yrs,
  "published_survival_percent":list(map(p,survival_print_percent)),
  "monotonicity_lower_bound_on_RMST_60_months_if_printed_exact":p(narrow),
  "monotonicity_lower_bound_on_RMST_60_months_even_with_rounding":p(rounded),
  "difference_to_upper_edge_of_rounded_7_months":p(rounded-comment_mean_top),
 },
 "Intimal_diagnosis_denominator_and_death":{
  "Neuville_intimal_of_100_percent":42,
  "Cho_Asan_intimal_of_48_percent":nearest(intimal_asan,asin_all),
  "Cho_Asan_new_classifications_div_final_intimal_percent":nearest(newly_labeled,intimal_asan),
  "Cho_Asan_new_classifications_div_entire_cohort_percent":nearest(newly_labeled,asin_all),
  "Cho_Asan_deaths_div_entire_cohort_percent":nearest(count_disease_deaths,asin_all),
  "Cho_deaths_div_fu_denominator_reported_by_2024_review_percent":nearest(count_disease_deaths,review_fu),
  "LMU_2025_intimal_of_33_percent":nearest(5,33)
 }
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
