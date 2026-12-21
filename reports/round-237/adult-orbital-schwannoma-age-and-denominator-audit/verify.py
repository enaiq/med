#!/usr/bin/env python3
"""Recompute group-only statistics printed in the original journal (standard library)."""
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction as F
from json import dumps
from math import sqrt

n = 29
counts = [3, 11, 7, 8]
assert sum(counts) == n
mean_lo, mean_hi = F("40.65"), F("40.75")
spread_hi = F("2.25")
children_hi, older_lo = F(18), F(60)
# Extreme two bands (the other 18 terms are nonnegative). This quadratic
# decreases across the entire printed mean interval: its vertex is 534/11.
vertex = (counts[0]*children_hi + counts[3]*older_lo)/(counts[0]+counts[3])
assert mean_hi < vertex
extreme_ss = counts[0]*(mean_hi-children_hi)**2 + counts[3]*(older_lo-mean_hi)**2

# Sharper four-band relaxation: minimize within all bands with fixed mean.
# For a given mean, clipping one common level to each interval is the
# convex minimizer with that sum. Ages are relaxed to closed continuous
# group limits 18, 40 and 60 (even children reaching exactly 18 are allowed).
fixed_sum = counts[0]*18 + counts[2]*40 + counts[3]*60
lam_lo = (n*mean_lo-fixed_sum)/counts[1]
lam_hi = (n*mean_hi-fixed_sum)/counts[1]
assert 18 <= lam_lo <= lam_hi < 40
assert lam_hi < mean_lo
# d(SSE)/d(mean) = 2*n*(lambda - mean) < 0, hence the upper endpoint.
relaxed_levels = (F(18), lam_hi, F(40), F(60))
assert sum(k*v for k,v in zip(counts,relaxed_levels)) == n*mean_hi
all_ss = sum(k*(v-mean_hi)**2 for k,v in zip(counts,relaxed_levels))

def sd(numerator, denominator):
    return sqrt(float(numerator/denominator))

def rate(k, m):
    return D(100*k)/D(m)

def print_one(val):
    return float(val.quantize(D("0.1"), rounding=ROUND_HALF_UP))

assert extreme_ss > (n-1)*spread_hi**2
# Even if the printed s were a conventional unadjusted SEM.
assert extreme_ss > n*(n-1)*spread_hi**2
assert all_ss >= extreme_ss
assert sum(counts[:2]) == 14 and (n+1)//2 == 15

top_k = [110,96,54,38,29]
pct_full = [print_one(rate(k,699)) for k in top_k]
pct_benign = [print_one(rate(k,598)) for k in top_k]
pct_eye = [print_one(rate(k,707)) for k in top_k]
assert pct_full == [15.7,13.7,7.7,5.4,4.1]
assert pct_full != pct_eye
assert pct_full != pct_benign

benign_bins = [110,143,204,141]
percent_by_benign_age_group = [print_one(rate(k,m)) for k,m in zip(counts,benign_bins)]
assert percent_by_benign_age_group == [2.7,7.7,3.4,5.7]
assert sum(benign_bins)==598
male_table_subgroups = [6,31,68,59,4,6,31,34,8,5,4,44,7,4]
female_table_subgroups = [3,48,54,124,5,9,35,49,14,8,5,29,4,1]
assert sum(male_table_subgroups)==311 and sum(female_table_subgroups)==388
assert sum(male_table_subgroups)+sum(female_table_subgroups)==699
assert 710-11==674+25==699

print(dumps({
 "age_summary_schwannoma": {
  "printed_age_mean": 40.7, "printed_age_spread_s": 2.2, "age_groups_n": counts,
  "adult_age_group_counts_only": counts[1:], "adult_n": sum(counts[1:]),
  "mean_rounding_upper": float(mean_hi), "spread_rounding_upper": float(spread_hi),
  "two_extreme_bands_minimum_squared_deviation": float(extreme_ss),
  "two_extreme_bands_minimum_sample_SD": sd(extreme_ss,n-1),
  "two_extreme_bands_minimum_conventional_SEM": sd(extreme_ss,n*(n-1)),
  "all_bands_continuous_relaxation_minimum_sample_SD": sd(all_ss,n-1),
  "all_bands_continuous_relaxation_minimum_conventional_SEM": sd(all_ss,n*(n-1)),
  "median_rank": (n+1)//2, "n_age_lt_40": sum(counts[:2])},
 "publication_accounting": {
  "full_patient_n":699,"full_eye_n":707,"benign_patient_n":598,
  "top_benign_count_rows":top_k,
  "one_decimal_percent_from_full_people":pct_full,
  "one_decimal_percent_from_benign_people":pct_benign,
  "one_decimal_percent_from_full_eyes":pct_eye,
  "benign_counts_by_age":benign_bins,
  "schwannoma_per_benign_age_group":percent_by_benign_age_group,
  "printed_male_n_body":331,"male_eye_n_body_and_abstract":316,"printed_male_n_abstract_and_table":311,
  "female_n":388,"sum_body_male_and_female":331+388,
  "table1_subgroup_sex_totals":[sum(male_table_subgroups),sum(female_table_subgroups)]}
},indent=2))
