#!/usr/bin/env python3
"""Reproduce the aggregate numerical checks without fetching sources."""
import json
from decimal import Decimal
from fractions import Fraction
from math import erfc, log, sqrt
from pathlib import Path
from statistics import NormalDist

root = Path(__file__).resolve().parent
d = json.loads((root / "source-values.json").read_text(encoding="utf-8"))
c, t = d["can"], d["tang"]
D = Decimal
num = lambda row: list(map(D, row))
minus = lambda pair: float(D(pair[0]) - D(pair[1]))

def reversals(rows, field, first_precision=None):
    ans = {}
    for o in rows:
        a, b = num(o["orig"]), num(o[field])
        if first_precision is not None:
            b = [x.quantize(first_precision) for x in b]
        ans[o["k"]] = {"direct": a == b, "reversed": a == b[::-1],
                       "source_experiment_minus_control_pp": minus(o["orig"]),
                       "as_printed_experiment_minus_control_pp": minus(o[field])}
    return ans

jcan = reversals(c["main_rows"], "jiang")
lcan = reversals(c["main_rows"], "liu", D("0.1"))
jtang = reversals(t["reported_outcomes"], "jiang")
assert sum(x["reversed"] for x in jcan.values()) == 2
assert sum(x["reversed"] for x in jtang.values()) == 4
assert sum(x["reversed"] for x in lcan.values()) == 2
assert sum(x["direct"] for x in jcan.values()) == 2
ffi = t["reported_outcomes"][0]["orig"]
assert t["jiang_table2"] == ffi == t["xie_survival_unspecified"]
assert t["reported_outcomes"][-1]["orig"] != ffi
tot = sum(c["randomized"])
assert tot == 406 and sum(c["safety_set"]) == 401
assert c["true_registration"][:-1] == c["caca_print"]
assert c["true_control"] != c["liu_control"]

h, l, u = list(map(float, t["paper_primary_hrs"]))
z95 = NormalDist().inv_cdf(0.975)
er = 0.005
se = log(u/l)/(2*z95)
lo_se = log((u-er)/(l+er))/(2*z95)
hi_se = log((u+er)/(l-er))/(2*z95)
p_two = lambda hr, std: erfc(log(hr)/(sqrt(2)*std))
# The interval is conservative, allowing compatible rounded marginal values independently.
pb = [p_two(h+er,lo_se),p_two(h-er,hi_se)]
assert pb[0] < p_two(h,se) < pb[1] < float(t["paper_p"])-er
assert tot-c["prior_induction_count_from_miao"] == 90
assert -t["primary_noninferiority_margin_pp"] < float(t["ni_onesided_lower_pp"])

out = {
 "can": {"randomized":tot,"safety":sum(c["safety_set"]),
   "induction_pct":round(100*c["prior_induction_count_from_miao"]/tot,8),
   "remainder_only_concurrent_n":tot-c["prior_induction_count_from_miao"],
   "caca_shared_table_calendar_days":[x*c["caca_cycle_count"] for x in c["caca_calendar_days_per_cycle"]],
   "additional_chen_anatomic_exclusions":sorted(set(c["trial_excluded_patterns"])-set(c["caca_excluded_patterns"])),
   "jiang_arm_comparisons":jcan,"liu_arm_comparisons":lcan,
   "independently_randomized_miao_n":c["independent_miao_randomized"],
   "independently_randomized_miao_schedule_cycles":c["independent_miao_cycles"]},
 "tang": {"randomized":sum(t["randomized"]),"safety":sum(t["safety"]),
   "jiang_arm_comparisons":jtang,
   "grade3_or4_observed_percent":[round(float(100*Fraction(x,n)),8) for x,n in zip(t["reported_grade3_4"],t["safety"])],
   "cox_log_ci_se":round(se,8),"matched_wald_p":round(p_two(h,se),8),
   "conservative_rounding_p_envelope":[round(x,8) for x in pb],
   "printed_p":t["paper_p"],"distinct_noninferiority_p":t["paper_primary_noninferiority_p"],
   "same_label_3y_FFS":ffi,"distinct_3y_OS":t["reported_outcomes"][-1]["orig"]}
}
print(json.dumps(out, indent=2, ensure_ascii=False, sort_keys=True))
