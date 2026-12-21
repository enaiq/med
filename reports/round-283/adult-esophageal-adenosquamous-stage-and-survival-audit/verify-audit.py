#!/usr/bin/env python3
"""Recheck printed counts, percentages, and estimated survival labels."""
import json
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path

d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))["adult_cohort"]
n=d["n"]
pt=d["pt_counts"]
target=D(d["pt_printed_percentages"][-1])
g1=d["g1_g2_g3_counts"][0]

def pct(k, den, places="0.1"):
    return (D(100*k)/den).quantize(D(places), rounding=ROUND_HALF_UP)

def denominators(k, displayed):
    upper=int(D(100*k)/(displayed-D("0.05"))) + 1
    return [den for den in range(k,upper+1) if pct(k,den)==displayed]

os={k:D(v) for k,v in d["overall_survival_pct_at_five_years"].items()}
r={
    "positive_controls": {
        "pn_total":sum(d["pn_counts"]),
        "tnm_stage_i_to_iii_count_total":sum(d["stage_i_to_iii_counts"]),
        "overall_diagnosis_share_two_places_percent":str(pct(n,d["source_pool_n"],"0.01")),
    },
    "printed_pt": {
        "count_total":sum(pt),
        "pt4a_share_using_printed_numerator_and_cohort_percent":str(pct(pt[-1],n)),
        "possible_pt4a_count_from_printed_percentage_at_n39":[k for k in range(n+1) if pct(k,n)==target],
        "unique_pt4a_count_for_cohort_partition_with_first_three_fixed":n-sum(pt[:-1]),
        "pct_of_count_that_closes_partition":str(pct(n-sum(pt[:-1]),n)),
        "possible_denominators_from_printed_count_and_printed_percentage":denominators(pt[-1],target),
    },
    "printed_g1": {
        "grade_count_total":sum(d["g1_g2_g3_counts"]),
        "g1_percent_from_count_at_n39":str(pct(g1,n)),
        "printed_percent":d["g1_printed_percent"],
    },
    "printed_five_year_os": {
        "abstract_percent":str(os["abstract"]),
        "results_percent":str(os["results"]),
        "discussion_percent":str(os["discussion"]),
        "difference_percentage_points":str(os["discussion"]-os["results"]),
        "gap_between_rounding_intervals_percentage_points":str(os["discussion"]-os["results"]-D("0.10")),
    },
}
print(json.dumps(r,ensure_ascii=False,indent=2))
