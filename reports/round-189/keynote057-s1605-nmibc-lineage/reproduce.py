#!/usr/bin/env python3
"""Offline checks of published adult trial group counts and exact binomial intervals."""
from decimal import Decimal as D, ROUND_HALF_UP
from math import comb
from pathlib import Path
import json


def pct(x, n, digits=1):
    return (100*D(x)/D(n)).quantize(D(1).scaleb(-digits), rounding=ROUND_HALF_UP)


def lower_cp(x, n):
    if x == 0:
        return 0.0
    lo, hi = 0.0, 1.0
    for _ in range(75):
        p = (lo + hi) / 2
        tail = sum(comb(n,k)*p**k*(1-p)**(n-k) for k in range(x, n+1))
        if tail < .025:
            lo = p
        else:
            hi = p
    return (hi + lo) / 2


def cp_percent(x, n):
    return 100*lower_cp(x,n), 100*(1-lower_cp(n-x,n))


a = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))["clinical_aggregates"]
c, v, w = a["chinese_first"], a["s1605_early"], a["s1605_final"]
assert v["cis_enrolled"] == c["s1605_cis_printed_population"] == 75
assert pct(v["cr3"],v["cis_evaluable"]) == D(c["s1605_cr3_percent"]) == D("41.1")
assert pct(v["cr6"],v["cis_evaluable"]) == D("26.0")
assert pct(w["cr6_cis"],w["efficacy_cis"],0) == D(c["s1605_cr6_percent"])
assert [x for x in range(76) if pct(x,75) == D(c["s1605_cr3_percent"])] == []
for index, x in [(3,v["cr3"]),(6,v["cr6"])]:
    z = cp_percent(x,v["cis_evaluable"])
    ci = [f"{level:.1f}" for level in z]
    assert ci == v[f"cr{index}_ci95_one_decimal"] == c[f"s1605_cr{index}_ci95"]
    print(f"S1605 first report month {index}: {x}/{v['cis_evaluable']}, "
          f"{pct(x,v['cis_evaluable'])}%, exact CI {z[0]:.6f}%–{z[1]:.6f}%")
assert pct(c["kn_postoperative_mibc_n"], c["kn_cystectomy_group"]) == D("8.3")
print("China index 3/36: printed", c["kn_postoperative_mibc_pct"], "computed",
      pct(c["kn_postoperative_mibc_n"], c["kn_cystectomy_group"]))

l, f = a["kn_lancet_a"], a["kn_fda_label"]
assert l["screened"] == l["ineligible"]+l["assigned_b_during_a_screened_period"]+l["enrolled_a_and_safety"]
assert l["enrolled_a_and_safety"]-l["a_efficacy_exclusions"] == l["a_efficacy_analyzed"] == f["efficacy_population"]
assert l["three_month_cr"] == f["cr_population"]
assert pct(f["cr_population"],f["efficacy_population"]) == D("40.6")
x = f["response_duration_12mo_count"]
assert pct(x,f["cr_population"],0) == f["response_duration_12mo_percent"]
assert pct(x,f["efficacy_population"],2) == D("18.75")
o = a["kn_2019_odac"]
y = o["responders_at_least_1y"]
assert pct(y,o["eligible"],0) == o["printed_percent_all_treated"]
assert pct(y,o["treated"],0) == 19
assert pct(y,o["initial_responders"],0) == o["printed_percent_of_responders"]
print("ODAC 19/97, 19/102, 19/40:", *(pct(y,o[k],2) for k in ("eligible","treated","initial_responders")))
print("FDA label 18/39 and 18/96:", pct(x,f["cr_population"],2), pct(x,f["efficacy_population"],2))

r = w["table_3_rows"]
n1, n2 = w["safety_strata"]
assert n1+n2 == w["safety"] == 166
assert w["efficacy_cis"]+w["efficacy_non_cis"] == w["efficacy"]
for row in ("any_grade_any_cause","grade_3_to_4_treatment_related"):
    a1,a2,total = r[row]
    assert a1+a2 == total
a1,a2,total = r["grade_3_to_4_any_cause"]
assert a1+a2-total == 5
assert [pct(a1,n1,0),pct(a2,n2,0),pct(total,n1+n2)] == [38,37,D("34.3")]
print(f"S1605 Table 3 any-cause grade 3–4: {a1}+{a2}={a1+a2}, printed {total}")
print("Stratum-summed vs printed total shares", pct(a1+a2,n1+n2,3), pct(total,n1+n2,3))
