"""Reproduce R266 from published aggregate field values (standard library)."""
import json
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction
from math import comb, erfc, exp, log, sqrt
from pathlib import Path

A = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text())
f, w = A["fang"], A["wu"]

def pct(num, den, precision):
    return str((D(100 * num) / D(den)).quantize(D(precision), rounding=ROUND_HALF_UP))

def fisher(n0, n1, yes0, yes1):
    t = yes0 + yes1
    obs = comb(n0, yes0) * comb(n1, yes1)
    weights = [comb(n0, i) * comb(n1, t-i) for i in range(max(0,t-n1),min(n0,t)+1)]
    return Fraction(sum(x for x in weights if x <= obs), comb(n0+n1,t))

def display_p(v):
    return (D(v.numerator) / D(v.denominator)).quantize(D(".001"), rounding=ROUND_HALF_UP)

labels = f["labels"]
assert [x+y for x,y in zip(f["race_t1_advanced"],f["race_t1_early"])] == f["race_t1_n"]
assert sum(f["stage"]) == sum(f["race_t4_n"]) == sum(f["race_t1_n"]) == f["n"]
race_matches = [labels[f["race_t1_n"].index(n)] for n in f["race_t4_n"]]
same_n_matches = sum(x == y for x,y in zip(f["race_t1_n"],f["race_t4_n"]))
race_pct = [pct(x,n,".01") for x,n in zip(f["race_t4_events"],f["race_t4_n"])]
age_pct = [pct(x,n,".01") for x,n in zip(f["age_t4_events"],f["age_t4_n"])]
assert race_pct == f["race_t4_brackets"]
assert age_pct == ["76.51","82.85"] and f["age_t4_brackets"] == ["76.51","82.95"]
assert f["age_t4_n"] == f["age_t1_n"]
assert sum(f["race_t4_events"]) == sum(f["age_t4_events"]) == 312
assert same_n_matches == 0 and race_matches == labels[1:] + labels[:1]
assert f["race_t3_adjusted"] == f["race_t4_adjusted"]
assert f["age_t3_adjusted"] == f["age_t4_adjusted"]

eps = D(".005")
hr, lo, hi = map(D, f["age_unadjusted"][:3])
squared = [(hr-eps)**2, (hr+eps)**2]
products = [(lo-eps)*(hi-eps),(lo+eps)*(hi+eps)]
assert squared[0] > products[1] and lo+eps < 1 < hi-eps
asian_l, asian_u = map(D, f["asian_unadjusted"][1:3])
assert asian_u < 1 < asian_l
# Illustrative witness for adjusted age display under a usual logarithmic normal interval.
h, se = 1.406, .126
z95 = 1.959963984540054
bounds = [exp(log(h)-z95*se),exp(log(h)+z95*se)]
p = erfc(abs(log(h)/se)/sqrt(2))
witness = [f"{value:.2f}" for value in [h,*bounds]] + [f"{p:.3f}"]
assert list(map(D,witness)) == list(map(D,f["age_t3_adjusted"]))

assert w["scc"] + w["asc"] == w["n"]
nodal = [[y,n] for n in range(1,w["asc"]+1) for y in range(n+1)
         if pct(y,n,".1") == w["nodal_asc_percent"]]
assert nodal == [[9,13]]
prob = [fisher(n,13,0,9) for n in range(1,w["scc"]+1)]
match = [n for n,q in enumerate(prob,1) if display_p(q) == D(w["nodal_p"])]
assert match == [2]
assert [pct(1,w["scc"],".1"),pct(9,w["asc"],".1")] == [w["poor_scc_percent"],w["poor_asc_percent"]]
control = fisher(w["scc"],w["asc"],1,9)
assert display_p(control) == D(w["poor_p"])

print(json.dumps({
  "fang_race":{"display_rows":labels,"table4_sample_size_aligns_to_table1_label":race_matches,
     "same_label_size_matches":same_n_matches,"same_label_cox_tuple_matches_including_reference":4,
     "table4_row_percent_from_events_divided_by_sample_size":race_pct,
     "total_n":sum(f["race_t4_n"]),"total_events":sum(f["race_t4_events"])},
  "fang_age":{"table1_and_table4_n":f["age_t4_n"],"table4_recomputed_event_percent":age_pct,
     "table4_original_brackets":f["age_t4_brackets"],
     "unadjusted_hr_squared_window":list(map(str,squared)),
     "unadjusted_ci_endpoint_product_window":list(map(str,products)),
     "unadjusted_interval_contains_null_even_after_rounding":True,
     "adjusted_display_compatible_witness":{"hr":h,"se_log_hr":se,"lower":round(bounds[0],12),
       "upper":round(bounds[1],12),"p":round(p,12),"display":witness}},
  "fang_table3_asian_univariate":{"printed_order_reversed":True,"contains_null_after_sorting":True},
  "wu":{"nodal_asc_candidates_within_enrollment":nodal,
     "fisher_p_by_scc_assessable_denominator_1_to_5":[round(float(q),12) for q in prob],
     "fisher_scc_candidate_denominators_at_printed_precision":match,
     "poor_differentiation_fisher_p":round(float(control),12)}
},ensure_ascii=False,indent=2,sort_keys=True))
