#!/usr/bin/env python3
"""Offline check of a publication's aggregate denominators."""
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP, ROUND_FLOOR
import json

z=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
D=Decimal
x=z["adult_nanjing"]; n=x["total"]; b=x["printed_bulb_fraction"][0]
assert n==x["printed_bulb_fraction"][1]
printed=D(x["printed_bulb_percent"])

def pct(v,t):
    return D(v)*100/D(t)
def s(v,p):
    return format(v.quantize(D(10)**-p,rounding=ROUND_HALF_UP),"f")
def c(pct_text,N):
    return [i for i in range(N+1) if s(pct(i,N),1)==pct_text]

# For positive integers d and 64.75<=5000/d<64.85, d is in an open-closed interval.
f=D("0.05")
open_lower=D(100*b)/(printed+f)
closed_upper=D(100*b)/(printed-f)
bounds=[int(open_lower.to_integral_value(rounding=ROUND_FLOOR))+1,
        int(closed_upper.to_integral_value(rounding=ROUND_FLOOR))]
c_num=c(x["printed_bulb_percent"],n)
assert c_num==[46] and bounds[0]>bounds[1]
ultrasound=s(pct(*x["separate_ultrasound_correct"]),1)
assert ultrasound==x["separate_ultrasound_printed_percent"]
assert x["male"]+x["female"]==n and s(pct(x["male"],n),1)==x["male_printed_percent"] and s(pct(x["female"],n),1)==x["female_printed_percent"]
y=z["liu_domestic_published_aggregate"];assert sum(y["three_initial_bins"])==y["n"]
q=z["zhu_sakurai_citation"]
out={
  "adult_age_range":x["age_years"],
  "bulb":{
    "printed_fraction":[b,n],"printed_percent":x["printed_bulb_percent"],
    "percentage_from_fraction":s(pct(b,n),9),"one_decimal":s(pct(b,n),1),
    "numerator_candidates_fixed_n_71":c_num,
    "unique_candidate_fraction_percent":s(pct(c_num[0],n),9),
    "denominator_if_numerator_fixed_50":{"open_lower":s(open_lower,9),"closed_upper":s(closed_upper,9),
       "integer_window_first_last":bounds,"feasible_integer_count":0},
    "separate_complements_if_binary_and_exhaustive":[n-b,n-c_num[0]]},
  "same_abstract_control_ultrasound":{"published_fraction":x["separate_ultrasound_correct"],"percent":ultrasound},
  "same_abstract_group_counts_match":[x["male_printed_percent"],x["female_printed_percent"]],
  "liu_published_group":{"category_sum":sum(y["three_initial_bins"]),"pathology_match":[y["aligned_with_pathology"],y["n"]]},
  "historical_hyperplasia_citation":{"reference":q["china_review_actual_reference_number"],"denom":q["historical_hyperplasia_total"],
      "labels_and_denominator_fixed_only_candidate_numerators":[c(p,q["historical_hyperplasia_total"]) for p in q["printed_percent_strings"]]}
}
print(json.dumps(out,ensure_ascii=False,indent=2))
