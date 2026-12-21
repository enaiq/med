"""Printed aggregate consistency checks for R268 (standard library)."""
import json
from decimal import Decimal as D, ROUND_HALF_UP
from math import sqrt, log, erfc
from pathlib import Path

a=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text())
h,c=a["hu"],a["chen"]
n=h["adult_n"]
def fmt(num,den,places):
    return str((D(num)*100/D(den)).quantize(D(places),rounding=ROUND_HALF_UP))

assert h["study_n"] == n+h["other_n"]
counts_text=h["stage_text"]
counts_table=h["stage_table"]
assert sum(counts_text)==n+1 and sum(counts_table)==n
table_percent=[fmt(x,n,".1") for x in counts_table]
text_percent=[fmt(x,n,".1") for x in counts_text]
assert table_percent==h["stage_pct_printed"]
assert text_percent[2] == "25.4"
assert all(sum(q)==n for q in h["table_group_controls_59"].values())
unique=[k for k in range(n+1) if fmt(k,n,".1")==h["stage_pct_printed"][2]]
assert unique==[n-sum(counts_text[i] for i in [0,1,3])]==[14]

bad=h["univariate_cox_table2_row3"]
good=h["univariate_cox_table2_neighbor"]
x=D(bad["HR"])
lo,up=map(D,bad["CI"])
diff=x-up
robust_low=(x-D(".005"))-(up+D(".005"))
assert robust_low==D("19.870")
gx=float(good["HR"])
gl,gu=map(float,good["CI"])
assert gl<gx<gu
k=2*1.959963984540054
se=(log(float(up))-log(float(lo)))/k
center=sqrt(float(lo*up))
p=erfc(abs(log(center)/se)/sqrt(2))
gse=(log(gu)-log(gl))/k
gp=erfc(abs(log(gx)/gse)/sqrt(2))
assert f"{p:.3f}"=="0.152" and f"{gp:.3f}"=="0.063"

total=c["n"]
n1,n2=c["chronic_history_text"]["yes"],c["chronic_history_table"]["yes"]
ctp=fmt(n1,total,".01")
cpp=fmt(n2,total,".1")
assert [ctp,cpp]==[c["chronic_history_text"]["pct"],c["chronic_history_table"]["pct"]]
assert n2+c["chronic_history_table"]["no"]==total
assert [fmt(k,total,".1") for k in c["sex_counts"]]==c["sex_pct_printed"]

print(json.dumps({"hu_stage":{"stage_text_sum":sum(counts_text),"stage_table_sum":sum(counts_table),
   "stage_text_displays_on_59":text_percent,"stage_table_displays_on_59":table_percent,
   "stage_iii_unique_numerator_on_59":unique,"other_table_groups_total":{k:sum(v) for k,v in h["table_group_controls_59"].items()}},
 "hu_cox":{"estimate_minus_upper":str(diff),"conservative_gap_after_display_rounding":str(robust_low),
   "illustrative_standard_log_wald_center_from_printed_ci":round(center,12),
   "illustrative_standard_log_wald_p_from_ci_and_its_center":round(p,12),
   "neighbor_standard_log_wald_p_from_printed_hr_and_ci_width":round(gp,12)},
 "chen_history":{"n":total,"yes_text":n1,"yes_table":n2,"percent_text_recomputed":ctp,
   "percent_table_recomputed":cpp,"difference_pp":fmt(n2-n1,total,".000000"),
   "sex_control_percent":c["sex_pct_printed"]}},ensure_ascii=False,sort_keys=True,indent=2))
