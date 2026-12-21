#!/usr/bin/env python3
"""Verify publication-level counts and conditional log-Wald identities."""
import json
import math
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path
from statistics import NormalDist

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))["zhang"]
r = {}
n = d["n"]
r["cohort"] = {
    "screen_minus_exclusions": d["screened"] - sum(d["excluded_counts"]),
    "stage_count_total": sum(d["stage_counts"]),
    "complete_follow_up_percent_one_place": str((D(d["complete_follow_up_count"]) * 100 / n).quantize(D("0.1"), rounding=ROUND_HALF_UP)),
}
os = {k: D(v) for k, v in d["five_year_os_percent"].items()}
r["five_year_os"] = {
    "printed_percent": d["five_year_os_percent"],
    "discussion_minus_results_percentage_points": str(os["discussion"] - os["results"]),
    "gap_between_rounding_intervals_percentage_points": str(os["discussion"] - os["results"] - D("0.10")),
    "median_survival_months": d["median_survival_months"],
}
z = NormalDist().inv_cdf(.975)

def limits(value):
    dval = D(value)
    half = D(5).scaleb(dval.as_tuple().exponent - 1)
    return float(dval - half), float(dval + half)

def wald(v):
    hr, lo, hi = map(float, (v["hr"], v["ci95_low"], v["ci95_high"]))
    lh, uh = limits(v["ci95_low"]), limits(v["ci95_high"])
    rhr = limits(v["hr"])
    gcom = (math.sqrt(lh[0]*uh[0]), math.sqrt(lh[1]*uh[1]))
    center = math.sqrt(lo*hi)
    se = math.log(hi/lo)/(2*z)
    return {
        "variable": v["variable"],
        "printed_p": v["p_printed"],
        "printed_point_inside_printed_interval": lo < hr < hi,
        "ci_geometric_center": round(center, 9),
        "geometric_center_rounding_range": list(map(lambda x: round(x, 9), gcom)),
        "point_rounding_range": list(rhr),
        "rounding_ranges_intersect": max(rhr[0], gcom[0]) < min(rhr[1], gcom[1]),
        "p_if_ci_center_and_width": round(math.erfc(abs(math.log(center))/se/math.sqrt(2)), 9),
        "p_if_printed_hr_and_ci_width": round(math.erfc(abs(math.log(hr))/se/math.sqrt(2)), 9),
    }
r["conditional_wald"] = [wald(row) for row in d["cox_rows"]]
l = d["literature_table"]
r["literature_table"] = {
    "row_count": len(l["printed_case_counts"]),
    "count_strictly_above_stated_threshold": sum(n > l["case_count_required_exclusive_min"] for n in l["printed_case_counts"]),
    "row_ordinal_at_threshold": [i for i, n in enumerate(l["printed_case_counts"], 1) if n == l["case_count_required_exclusive_min"]],
    "huang_printed_count_matches_author_abstract": l["printed_case_counts"][0] == l["huang_author_abstract_case_count"],
}
print(json.dumps(r, ensure_ascii=False, indent=2))
