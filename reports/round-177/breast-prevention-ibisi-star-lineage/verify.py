#!/usr/bin/env python3
"""Audit only published group totals, printed percentages and an explicit risk-ratio extrapolation."""
import json
from fractions import Fraction as F
from pathlib import Path

v=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
i=v["ibis_i"]
p=i["trial_publication"]
m=i["meeting"]
b=i["bjcancer_report"]
s=v["star_p2"]["original_update"]

def f(x):
    return F(str(x))

def shares(num, den):
    return [F(100*n,d) for n,d in zip(num,den)]

def sub(a,b):
    return [x-y for x,y in zip(a,b)]

def retain(rr, t):
    return float((1-f(rr)*t)/(1-t)*100)

def floatpair(seq):
    return list(map(float,seq))

rounding=[]
for j in (p,m,b):
    o=shares(j["events"],p["randomized"])
    rounding.append({"projected_crude_percent":floatpair(o),
        "at_one_decimal": [round(float(x),1) for x in o],
        "printed_percent":j["percent"]})

ab=f(p["twenty_year_breast_cancer_risk_percent"][1])-f(p["twenty_year_breast_cancer_risk_percent"][0])
crude=shares(p["events"],p["randomized"])
rr_baseline=f(v["star_p2"]["extrapolation_assumed_tamoxifen_vs_hypothetical_placebo_rr"])
out={
 "IBIS-I_partitions":{
  "paper_randomized_check":sum(p["randomized"]),
  "meeting_printed_sum_check":sum(m["events"]),
  "publication_printed_sum_check":sum(p["events"]),
  "local_printed_sum_check":sum(b["events"]),
  "local_arm_sum_minus_same_paragraph_total":sum(b["events"])-b["printed_total"],
  "publication_minus_meeting_by_arm":sub(p["events"],m["events"]),
  "publication_minus_meeting_total":p["printed_total"]-m["printed_total"],
  "local_minus_meeting_by_arm":sub(b["events"],m["events"]),
  "identical_reported_HR_meeting_paper_local":m["hr"]==p["hr"]==b["hr"],
  "one_decimal_observed_percent_using_publication_randomized_denominators":rounding},
 "IBIS-I_NNT":{
  "twenty_year_absolute_difference_percentage_points":float(ab),
  "reciprocal_using_rounded_twenty_year_risks":float(100/ab),
  "reciprocal_range_allowing_rounding_of_each_tenth_of_one_percent":
       [float(100/(ab+F(1,10))),float(100/(ab-F(1,10)))],
  "crude_difference_percentage_points_using_all_randomized":float(crude[1]-crude[0]),
  "reciprocal_using_crude_proportions_different_estimand":float(100/(crude[1]-crude[0]))},
 "STAR-P2_retention":{
  "longer_follow_up_months":s["median_follow_up_months"],
  "difference_of_published_median_follow_up_months":
      s["median_follow_up_months"]-s["initial_median_follow_up_months"],
  "retention_invasive_percent":retain(s["invasive_rr"],rr_baseline),
  "retention_noninvasive_percent":retain(s["noninvasive_rr"],rr_baseline),
  "inverse_direct_RRs_not_retention_percent":
      [float(100/f(s["invasive_rr"])),float(100/f(s["noninvasive_rr"]))]}}
assert out["IBIS-I_partitions"]["publication_minus_meeting_by_arm"]==[5,7]
assert out["IBIS-I_partitions"]["publication_minus_meeting_total"]==12
assert out["IBIS-I_partitions"]["local_arm_sum_minus_same_paragraph_total"]==1
assert all(x["at_one_decimal"]==x["printed_percent"] for x in rounding)
assert round(out["IBIS-I_NNT"]["reciprocal_using_rounded_twenty_year_risks"])==p["nnt"]
assert out["STAR-P2_retention"]["retention_invasive_percent"]==s["retention_percent_invasive"]
assert out["STAR-P2_retention"]["retention_noninvasive_percent"]==s["retention_percent_noninvasive"]
print(json.dumps(out,indent=2,ensure_ascii=False,allow_nan=False))
