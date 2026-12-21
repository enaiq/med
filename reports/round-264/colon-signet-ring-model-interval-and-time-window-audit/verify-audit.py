from decimal import Decimal as D
from math import erfc, log, sqrt
from pathlib import Path
import json

d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
c=d["jiang"]
s=d["sun"]
out={}
for k,r in c["other_race_adjusted"].items():
    a=D(r["hr"]);l,u=map(D,r["ci"])
    row={"point_inside_published_CI":l<=a<=u,"published_lower_minus_point":str(l-a),
         "published_lower_minus_point_min_rounding":str(l-a-D(".001")),
         "geometric_midpoint_of_printed_CI":sqrt(float(l*u))}
    if k=="stage_II":
        se_width=log(float(u/l))/(2*1.959963984540054)
        se_point_upper=log(float(u/a))/1.959963984540054
        row.update({"fixed_point_and_upper_implied_lower_under_logWald":str(a*a/u),
          "same_published_point_and_width_two_sided_Wald_p":erfc(abs(log(float(a)))/se_width/sqrt(2)),
          "fixed_point_and_upper_two_sided_Wald_p":erfc(abs(log(float(a)))/se_point_upper/sqrt(2))})
    out[k]=row
assert out["stage_II"]["published_lower_minus_point"]=="0.027"
assert out["stage_II"]["published_lower_minus_point_min_rounding"]=="0.026"
assert out["stage_III"]["point_inside_published_CI"] and out["combined_stages_II_III"]["point_inside_published_CI"]
assert s["results_total"]==s["abstract_total"]
assert s["methods_diagnosis_period"]==s["table1_caption_diagnosis_period"]
y=lambda x:x[1]-x[0]+1
result={
  "Jiang": {"all_people_from_histology":sum(c["table_1"].values()),"distinct_other_race_model_rows":out},
  "Sun": {"analysis_total_same_in_abstract_and_results":s["results_total"],
    "signet_percentage_of_stated_analysis_total":100*s["signet_ring"]/s["results_total"],
    "calendar_surgery_period_abstract_inclusive_years":y(s["abstract_surgery_period"]),
    "calendar_diagnosis_period_methods_and_caption_inclusive_years":y(s["methods_diagnosis_period"]),
    "difference_between_labels_in_terminal_years":s["methods_diagnosis_period"][1]-s["abstract_surgery_period"][1]}
}
assert result["Jiang"]["all_people_from_histology"]==142983
assert round(result["Sun"]["signet_percentage_of_stated_analysis_total"],1)==0.9
print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2))
