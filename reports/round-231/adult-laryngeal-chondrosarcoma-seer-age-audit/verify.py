#!/usr/bin/env python3
"""Recompute the ordinary median constraints from public cohort totals and coding rules."""
import json
from decimal import Decimal
from itertools import accumulate

D = Decimal
n = 143
age_range = (32,88)
labels = ["0–29","30–39","40–49","50–59","60–69","70–79","80+"]
counts = [0,5,13,35,46,32,12]
cumulative = list(accumulate(counts))
rank = (n+1)//2
assert n == sum(counts) and rank == 72 and n % 2 == 1
i = next(i for i,c in enumerate(cumulative) if c >= rank)
assert labels[i] == "60–69" and cumulative[i-1] == 53 and cumulative[i] == 99

m = D("61.7")
lo, hi = m-D("0.05"), m+D("0.05")

def lattice(step):
    return [D(k)/step for k in range(age_range[0]*step,age_range[1]*step+1)]

whole = lattice(1)
half_year = lattice(2)
hull_odd = [v for v in whole if 60 <= v <= 69 and lo <= v <= hi]
hull_any_sample_size = [v for v in half_year if lo <= v <= hi]
assert not hull_odd and not hull_any_sample_size

out = {
  "doi":"10.1002/lary.24618","sample_n":n,"ages_as_printed_range":age_range,
  "age_mean_as_printed":"61.4","age_median_as_printed":"61.7",
  "age_groups":labels,"counts":counts,"cumulative_counts":cumulative,
  "ordinary_median_rank":rank,"rank_bin_as_printed":labels[i],
  "conservative_one_decimal_interval_for_61_7":[str(lo),str(hi)],
  "integer_ages_compatible_with_all_143_median_and_its_rounding":[str(v) for v in hull_odd],
  "half_integer_ages_compatible_with_ordinary_median_any_n_and_its_rounding":[str(v) for v in hull_any_sample_size],
  "nearest_enveloping_half_year_points":[str(max(v for v in half_year if v < lo)),str(min(v for v in half_year if v > hi))],
  "positive_controls":{"male_female_counts":[109,34],"sex_total":109+34,"age_group_total":sum(counts)},
  "domestic_separate_published_aggregate":{"n":5,"study_window_years":[1989,2015]}
}
assert out["positive_controls"]["sex_total"] == n
print(json.dumps(out,sort_keys=True,ensure_ascii=False,indent=2))
