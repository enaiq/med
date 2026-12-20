#!/usr/bin/env python3
"""R188. Exact replay of published cohort aggregation. No individual records."""
from fractions import Fraction as F
import json

def value(x):
    return round(float(x), 9)

units = F("0.005")
def candidates(n,p):
    z = F(p)
    return [k for k in range(n+1) if z-units <= F(100*k,n) < z+units]

def stage_row(n,pcts):
    per = [candidates(n,p) for p in pcts]
    assert all(len(k)==1 for k in per)
    counts = [k[0] for k in per]
    return {"printed_stage_percent":list(map(value,pcts)),
            "percent_sum":value(sum(map(F,pcts))),
            "counts_under_nearest_print":counts,
            "count_total_under_nearest_print":sum(counts), "printed_denominator":n,
            "denominator_minus_stage_count_total":n-sum(counts)}

stage = {
    "MC":stage_row(50,["12.00","44.00","34.00","10.00"]),
    "PDA":stage_row(10878,["8.81","28.06","40.10","22.98"]),
    "UDA":stage_row(694,["9.80","27.38","38.90","23.92"]),
}
supper = sum(map(F,["8.81","28.06","40.10","22.98"]))+4*units
assert stage["PDA"]["denominator_minus_stage_count_total"]==6 and supper==F("99.97")
assert stage["MC"]["denominator_minus_stage_count_total"]==stage["UDA"]["denominator_minus_stage_count_total"]==0

published = {
 "1y":{"MC":[92.70,73.20,93.20],"PDA":[70.50,72.50,74.80],"UDA":[69.90,64.70,74.60]},
 "2y":{"MC":[73.80,44.50,89.20],"PDA":[58.40,62.40,65.30],"UDA":[53.10,51.40,64.30]},
}
def interval_checks(triples):
    o = {}
    for group, triple in triples.items():
        p,l,u = map(lambda x:F(str(x)),triple)
        o[group]={"point_inside_printed_interval":l<=p<=u,
                  "printed_point_and_limits":triple,
                  "minimum_gap_if_rounded_pp":value(max(F(0),l-p-2*units,p-u-2*units))}
    mc = F(str(triples["MC"][0]))
    p,l,u = map(lambda x:F(str(x)),triples["PDA"])
    return {"published_group_checks":o,
            "nominal_MC_minus_PDA_point_gap_pp":value(mc-p),
            "MC_held_fixed_and_PDA_in_printed_interval_gap_pp":[value(mc-u),value(mc-l)]}
iv = {k:interval_checks(v) for k,v in published.items()}
assert iv["1y"]["published_group_checks"]["PDA"]["minimum_gap_if_rounded_pp"]==1.99
assert iv["2y"]["published_group_checks"]["PDA"]["minimum_gap_if_rounded_pp"]==3.99
assert all(iv[i]["published_group_checks"][name]["point_inside_printed_interval"]
           for i in ["1y","2y"] for name in ["MC","UDA"])

out = {
 "foundational_SEER_Table_IV_relative_survival":{
   "analysis_N_MC_PDA_UDA":[43,7497,453],"within_table_checks":iv,
   "number_of_points_outside_own_interval":sum(not x["point_inside_printed_interval"]
     for row in iv.values() for x in row["published_group_checks"].values())},
 "foundational_SEER_Table_III_known_stage":{
   "stage_order":["I","II","III","IV"], "rows":stage,
   "PDA_percent_sum_max_after_rounding":value(supper)},
 "Zhejiang_article_9_aggregate_context":{
   "cohort_n":9,"reported_postoperative_recurrences":0,
   "right_side_printed_percent":89,
   "right_side_numerators_if_nearest_integer_percent":[k for k in range(10)
       if F("88.5") <= F(100*k,9) < F("89.5")],
   "hypothetical_common_horizon_complete_binary_followup_95pct_one_sided_upper":
       round(1-0.05**(1/9),9)},
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
