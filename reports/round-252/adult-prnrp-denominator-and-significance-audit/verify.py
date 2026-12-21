#!/usr/bin/env python3
"""Reproduce aggregate lesion fractions, a printed threshold, and a calendar control."""
import json
from datetime import date
from decimal import Decimal as D, ROUND_HALF_UP, getcontext

getcontext().prec=45
n,d=15,2110
p=D(100*n)/D(d)
def rounded(x,q):
    return str(x.quantize(D(q),rounding=ROUND_HALF_UP))
possible=[k for k in range(d+1) if rounded(D(100*k)/D(d),".01")=="0.54"]
bounds=(D(1500)/D(".545"),D(1500)/D(".535"))
p_arch, alpha=D(".0951"),D(".05")
first,last=date(2017,8,1),date(2022,11,30)
elapsed=(last-first).days
anchor=date(2022,11,1)
months=(anchor.year-first.year)*12+anchor.month-first.month
extra=(last-anchor).days
assert not possible and rounded(p,".01")=="0.71"
assert p_arch > alpha and (months,extra,elapsed)==(63,29,1947)
out={
    "italy_publication_count": {"lesions":n,"renal_neoplasms":d,"printed_pct":"0.54",
        "replayed_pct_8dp":rounded(p,".00000001"),"nearest_2dp_pct":rounded(p,".01"),
        "nearest_1dp_pct":rounded(p,".1"),
        "possible_integer_n_at_2110_for_printed_pct_nearest_2dp":possible,
        "denominator_bound_fixed_15_if_rounding_to_0_54_lower_open_upper_closed_8dp":
            [rounded(x,".00000001") for x in bounds]},
    "architecture_reporting": {"printed_p":str(p_arch), "printed_alpha_open":str(alpha),
        "p_minus_alpha":str(p_arch-alpha), "p_lt_alpha":p_arch<alpha},
    "changhai_calendar_check": {"n":9,"age_years_min_max":[36,74],
        "paper_followup_months_min_max":["11.53","63.97"],
        "earliest_calendar_start_for_bound":str(first),"latest_calendar_cut_for_bound":str(last),
        "upper_calendar_months_and_days":[months,extra],"elapsed_days":elapsed,
        "mean_gregorian_month_days":"30.436875",
        "elapsed_mean_months_8dp":rounded(D(elapsed)/D("30.436875"),".00000001"),
        "elapsed_mean_months_2dp":rounded(D(elapsed)/D("30.436875"),".01")},
}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
