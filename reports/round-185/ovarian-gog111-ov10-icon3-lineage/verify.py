#!/usr/bin/env python3
"""Verify printed public aggregate medians and ICON3 design totals without network."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

x = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
d = Decimal
m = x["CN19"]["reported_medians_months"]
g = x["GOG-111"]["median_month"]
o = x["OV10"]["median_month"]
i = x["ICON3"]
e = ("PFS", "OS")

def nearest_interval(value, precision):
    mid = d(value)
    half = d(precision)/2
    return mid-half, mid+half

def min_interval_gap(a, aw, b, bw):
    u,v = nearest_interval(a, aw)
    s,t = nearest_interval(b, bw)
    return max(s-v, u-t, d(0))

def differences(groups):
    return {key:str(d(groups[key][1])-d(groups[key][0])) for key in e}

def share(n, total):
    return str((100*d(n)/d(total)).quantize(d(".01"),rounding=ROUND_HALF_UP))

same_g = m == g
cell_differences = {key:[str(abs(d(a)-d(b))) for a,b in zip(m[key],o[key])] for key in e}
strict_interval_gaps = {
    key:[str(min_interval_gap(a,"1",b,"0.1")) for a,b in zip(m[key],o[key])] for key in e
}
strata = i["prespecified_control_strata"]
assert x["order"] == "control, comparison"
assert same_g and m != o
assert cell_differences == {"PFS":["1.5","2.5"],"OS":["1.8","2.4"]}
assert strict_interval_gaps == {"PFS":["0.95","1.95"],"OS":["1.25","1.85"]}
assert differences(g) == {"PFS":"5","OS":"14"}
assert differences(o) == {"PFS":"4.0","OS":"9.8"}
assert differences(i["median_month"]) == i["reported_difference_months"]
assert sum(strata.values()) == i["enrolled"] == 2074
assert tuple(strata.values()) == (1421,653)
assert all(i["events"][k] <= i["enrolled"] for k in i["events"])
print(json.dumps({
    "comparison_order": x["order"],
    "four_CN19_values_exactly_equal_to_GOG111": same_g,
    "four_CN19_values_exactly_equal_to_OV10": m == o,
    "CN19_minus_OV10_abs_printed_median_months_differences": cell_differences,
    "min_between_rounding_interval_gaps_months":strict_interval_gaps,
    "within_trial_comparison_minus_control_median_months":{
        "GOG-111":differences(g),"OV10":differences(o),"ICON3":differences(i["median_month"])
    },
    "ICON3_prespecified_control_stratum_counts_sum":sum(strata.values()),
    "ICON3_prespecified_control_stratum_shares_pct":{k:share(n,i["enrolled"]) for k,n in strata.items()},
    "ICON3_event_counts_distinct_from_design_stratum":i["events"]
}, indent=2, ensure_ascii=False))
