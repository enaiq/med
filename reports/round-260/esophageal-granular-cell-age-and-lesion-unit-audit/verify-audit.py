#!/usr/bin/env python3
"""Repeat counts and summaries from published aggregate inputs."""
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path
import json

d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
g,z=d["gong"],d["zhang"]
def rate(k,n):
    return str((D(k)*100/n).quantize(D(".1"),rounding=ROUND_HALF_UP))
assert g["screened"]-g["lost"]==sum(g["counts_sex"])==g["analyzed"]
assert sum(g["counts_location"])==g["lesion_total"]
assert g["age_range_results"]==g["age_range_discussion"]
gaps=[str(D(b)-D(a)) for a,b in zip(g["reported_results_mean_sd"],g["reported_discussion_mean_sd"])]
counts={name:sum(v) for name,v in z["axes"].items()}
assert all(num==z["later_printed_lesion_total"] for num in counts.values())
midlow=sum(z["axes"]["site"][1:])
midlow_pct=rate(midlow,z["later_printed_lesion_total"])
assert midlow_pct==z["reported_mid_lower_percent"] and gaps==["0.6","0.7"]
result={
  "gong":{"adult_analysis_count":g["analyzed"],"age_mean_sd_difference_discussion_minus_results_years":gaps,"lesion_total":g["lesion_total"],"mid_lower_lesion_pct":rate(sum(g["counts_location"][1:]),g["lesion_total"])},
  "zhang":{"abstract_solitary":z["abstract_solitary"],"early_results_solitary":z["early_results_solitary"],"patient_count":z["patients"],"lesion_axis_totals":counts,"mid_lower_lesion_n":midlow,"mid_lower_pct":midlow_pct}
}
print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2))
