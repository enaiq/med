from decimal import Decimal as D
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
import json

z=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
s=z["deng"]
y=z["yang"]
half=D(s["survival_percent_rounding_half"])
k=s["survival_pct_by_calendar_month"]
windows=[{"calendar_month":a["month"],"rounding_bounds_percent":[str(D(a["percentage"])-half),str(D(a["percentage"])+half)]} for a in k]
above=max(a["month"] for a in k if D(a["percentage"])-half>D(50))
below=min(a["month"] for a in k if D(a["percentage"])+half<D(50))
p=F(y["matched_size_first_counts"][0],y["matched_n"][0])
q=F(y["matched_size_first_counts"][1],y["matched_n"][1])
smd=float(q-p)/sqrt(float((q*(1-q)+p*(1-p))/2))
assert (above,below)==(36,60)
assert y["matched_size_first_counts"]==y["matched_grade_first_counts"]
assert [y["matched_size_first_counts"][i]+y["complement_counts"][i] for i in (0,1)]==y["matched_n"]
assert D(y["printed_size_SMD"])>0>D(y["printed_grade_SMD"])
assert D(y["published_matched_T_p"])<D(y["published_p_narrative_lower"])
r={
 "Deng_assuming_same_ordinary_Kaplan_Meier_OS":{"window_exclusive_lower_inclusive_upper_months":[above,below],"minimum_gap_to_published_median_months_exclusive":above-s["reported_OS_median_months"],"published_OS_median":s["reported_OS_median_months"],"published_followup_median":s["follow_up_median_months"],"survival_rounding_bounds":windows,"age_range":s["age_range"],"n":s["adult_count"]},
 "Yang_matching_95_each":{"equal_row_proportion_difference":str(q-p),"equal_row_proportion_difference_pp":100*float(q-p),"standardized_difference_both_rows_matched_average_variance":smd,"published_SMDs_size_and_grade":[y["printed_size_SMD"],y["printed_grade_SMD"]],"published_P_difference_from_stated_0.50":str(D(y["published_p_narrative_lower"])-D(y["published_matched_T_p"]))}
}
print(json.dumps(r,ensure_ascii=False,indent=2,sort_keys=True))
