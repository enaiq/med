#!/usr/bin/env python3
"""Verify displayed counts and median-side bounds using aggregate inputs only."""

from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as F
from pathlib import Path
import json

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def pct(k, n, digits):
    a = Decimal(100*k)/Decimal(n)
    return float(a.quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP))

def numerators(n, value, digits):
    return [k for k in range(n+1) if pct(k,n,digits) == value]

def working_point(printed, np, nn):
    candidates = [[tp,tn] for tp in numerators(np,printed[0],2)
                  for tn in numerators(nn,printed[1],2)
                  if pct(tp+tn,np+nn,2) == printed[2]]
    assert len(candidates) == 1
    tp,tn = candidates[0]
    return {"tp":tp,"tn":tn,"correct":tp+tn,"n":np+nn,
            "exact_accuracy_as_fraction":str(F(tp+tn,np+nn))}

def median_based_max(n, median_side, assigned_side):
    # In a sample with a strict median-side relation, at most floor(n/2)
    # observations are on the opposite side, inclusive of the boundary.
    return n if median_side == assigned_side else n//2

c = d["chen_table3_same_working_point"]
np,nn = c["n_by_reference"]
printed = c["published_text_class_corresponding_side"]
med = c["same_scale_medians_relative_to_published_boundary"]
maxima = [median_based_max(n,a,b) for n,a,b in zip((np,nn),med,printed)]
target = working_point(c["published_RPW_sensitivity_specificity_accuracy_pct"],np,nn)
control = working_point(c["published_APW_sensitivity_specificity_accuracy_pct"],np,nn)
assert maxima == [16,18] and [target["tp"],target["tn"]] == [23,29]
assert target["correct"] > sum(maxima)
assert [control["tp"],control["tn"]] == [24,27]
opposite = [median_based_max(n,a,"below" if b=="above" else "above")
            for n,a,b in zip((np,nn),med,printed)]
assert target["tp"] <= opposite[0] and target["tn"] <= opposite[1]

l = d["luo_adult_aggregate"]
n = l["n"]
va = l["abnormal_vascularity_count"]
un = l["portal_branch_involved_count"]
p = numerators(n,l["discussion_hepatic_or_portal_pct"],1)
assert pct(va,n,1) == l["abnormal_vascularity_discussion_printed_pct"]
assert numerators(n,l["abnormal_vascularity_abstract_printed_pct"],1) == []
assert p == [4] and p[0] < un
mistaken = pct(l["initial_misdiagnosis_count"],l["included_in_initial_misdiagnosis_denominator"],1)
assert mistaken == l["initial_discrepancy_printed_pct"]
print(json.dumps({
  "chen":{
    "RPW_printed_working_point_counts":target,
    "APW_printed_working_point_positive_control":control,
    "RPW_published_side_counts_upper_bounds":maxima,
    "RPW_published_side_accuracy_upper_pct":pct(sum(maxima),np+nn,2),
    "RPW_opposite_side_counts_compatible_with_median_bounds":True
  },
  "luo_adult":{
    "abnormal_vascularity_count_rate_pct":pct(va,n,1),
    "abstract_rate_possible_numerators_in_n15":[],
    "hepatic_or_portal_union_lower_count_if_branch_subset":un,
    "same_group_union_lower_pct_if_branch_subset":pct(un,n,1),
    "discussion_pct_numerators":p,
    "initial_diagnosis_discrepancy_positive_control_pct":mistaken
  }
}, ensure_ascii=False, sort_keys=True, indent=2))
