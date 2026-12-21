"""R269: reproduce printed subgroup denominators and labels, with no individual data."""
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction
import json
from pathlib import Path

w=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text())["wu"]

def percent(x,n,places=".1"):
    return str((D(x)*100/D(n)).quantize(D(places),rounding=ROUND_HALF_UP))

def signature(x):
    return [x[k] for k in ("HR","CI","P")]

screen=w["gastric_cancer_identified"]
identified=w["gasc_identified"]
total=w["analysis_population"]
n3,n4=w["stage_III"],w["stage_IV"]
counts=w["recurrence_counts"]
rates=w["recurrence_pct_printed"]
assert percent(identified,screen,".01") == w["gasc_identified_percentage"]
assert identified-w["limited_records_excluded"] == total == n3+n4
assert n3 == sum(counts)
each=[[n for n in range(max(1,k),total+1) if percent(k,n)==p] for k,p in zip(counts,rates)]
shared=sorted(set.intersection(*map(set,each)))
assert each==[[12]]*5 and shared==[total]
using_stage3=[percent(k,n3) for k in counts]
using_full=[percent(k,total) for k in counts]
assert using_full==rates and using_stage3==["40.0","20.0","10.0","10.0","20.0"]
control=[percent(k,total) for k in w["analysis_population_control_counts"]]
assert control==w["analysis_population_control_pct"]
a,r,t=[w[k] for k in ("unadjusted_abstract","unadjusted_results","unadjusted_table3")]
assert signature(a)==signature(r)==signature(t)
assert a["label"]!=r["label"]==t["label"]
assert signature(t)!=signature(w["adjusted_table3"])

print(json.dumps({"wu":{
  "identified_percent_positive_control":percent(identified,screen,".01"),
  "analyzed_to_stages_roles":{"n":total,"III":n3,"IV":n4},
  "recurrence_counts_sum":sum(counts),"denominator_candidates_by_each_printed_rate":each,
  "shared_denominator_candidates_up_to_12":shared,"percent_if_stage_III_denominator":using_stage3,
  "percent_if_full_analysis_denominator":using_full,
  "exact_sum_if_full_analysis_denominator":str(Fraction(sum(counts),total)),
  "other_aggregate_positive_control":control,"abstract_to_body_unadjusted_signatures":[signature(a),signature(r),signature(t)],
  "abstract_to_body_unadjusted_labels":[a["label"],r["label"],t["label"]]
}},ensure_ascii=False,sort_keys=True,indent=2))
