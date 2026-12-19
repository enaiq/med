"""Repeat published aggregate checks from the adjacent transcription: stdlib only."""
from collections import Counter
from datetime import date
from decimal import Decimal, ROUND_HALF_UP
import json
from math import erfc, sqrt
from pathlib import Path

here = Path(__file__).resolve().parent
x = json.loads((here / "inputs.json").read_text())

def pct(a, b, digits=1):
    return float((Decimal(a) * 100 / Decimal(b)).quantize(Decimal(10) ** (-digits), rounding=ROUND_HALF_UP))

g = x["guo"]
t = g["main_table_2_codes_by_reference"]
s = t | g["appendix_changes_from_main"]
assert set(map(int, t)) == set(range(11, 29)) and len(t) == len(s) == 18
assert all(len(c) == len(set(c)) for q in (t,s) for c in q.values())
mt, st = [Counter(c for a in q.values() for c in a) for q in (t,s)]
main = {}
for k, reported in g["sec_3_3_reported_pct"].items():
    n = len(t)
    main[g["codes"][k]] = {
        "n_main_table":mt[k], "n_native_appendix": st[k], "denominator": n,
        "pct_main_table":pct(mt[k],n), "pct_native_appendix":pct(st[k],n), "pct_text":reported,
        "references_main": [int(i) for i, codes in t.items() if k in codes],
        "integer_counts_consistent_with_text": [i for i in range(n+1) if pct(i,n)==reported],
        "pct_point_difference_text_vs_main":round(reported-pct(mt[k],n),1)
    }
assert main["cardiovascular_risk_monitoring"]["integer_counts_consistent_with_text"] == [14]
assert main["cardiovascular_risk_monitoring"]["n_main_table"] == main["cardiovascular_risk_monitoring"]["n_native_appendix"] == 11
assert all(main[k]["pct_main_table"]==main[k]["pct_text"] for k in ("exercise","cognition"))
assert main["nutrition"]["n_native_appendix"] == main["nutrition"]["n_main_table"] == 17
assert main["nutrition"]["integer_counts_consistent_with_text"] == [16]
n0=sum(g["search_databases"])
n1=n0-g["before_screen_duplicates"]
n2=n1-sum(g["title_abstract_exclusions"])
n3=n2-sum(g["fulltext_exclusions"])
assert (n0,n1,n2,n3)==(2968,2053,130,18)
m=x["mind_china_2022"]
den=m["eligible_age_60_64"]+m["eligible_age_65_plus"]
seen=den-sum(m["excluded_age_60_64"])-sum(m["excluded_age_65_plus"])
assert den==7698 and seen==5765
f=x["finger_2015"]
assert sum(f["randomized"])==1260 and sum(f["modified_ITT"])==1190
assert f["country_count"]==1 and len(f["cities"])==6
meng=x["meng"]
rp, rs, pp, ps = (set(meng[k]) for k in ("registry_primary","registry_secondary","abstract_primary","abstract_secondary"))
assert sum(meng["registry_target"])==meng["publication_randomized_n"]==96
days=(date.fromisoformat(meng["registry_first_enrollment_date"])-date.fromisoformat(meng["registry_date"])).days
assert days>0 and rs&pp=={"cognition"} and rp&ps=={"dementia_literacy"}
p={}
for name, rec in x["pred_2016"].items():
    ic, it=rec["intervention"]
    cc, ct=rec["control"]
    p[name]={"intervention_pct":pct(ic,it,3),"control_pct":pct(cc,ct,3),
             "crude_risk_ratio":round((ic/it)/(cc/ct),6),
             "crude_risk_difference_pp":round(100*(ic/it-cc/ct),6),
             "HR_model_reported":rec["HR"],"CI_model_reported":rec["CI"],"p_model_reported":rec["p"]}
assert sum(x["pred_2016"]["overall"][k][1] for k in ("intervention","control"))==3454
e=x["exert"]; z=e["estimate"]/e["SE"]
cmin,cmax=g["china_adherence_pct_range"]
omin,omax=g["other_adherence_pct_range"]
paf=x["lancet_2020_PAF"]
paf_sum=float(sum(Decimal(str(a)) for a in paf["weighted_pct_by_table_1_order"]))
assert paf_sum==paf["published_total_pct"]
out={
 "lancet_2020_weighted_PAF_sum_pct":paf_sum,
 "guo_adherence_raw_range_contrast_pp":{"all_reported_endpoints":[cmin-omax,cmax-omin],"using_abstract_china_80":[80-omax,80-omin]},
 "guo_sec_3_3_table_arithmetic":main,
 "guo_flow_positive_control":[n0,n1,n2,n3],
 "guo_displayed_max_actual_duration_months":g["prediva_duration_months_table"],
 "mind_china_2022":{"eligible":den,"attended_baseline":seen,"attended_baseline_pct":pct(seen,den,3),"not_in_baseline":den-seen,"guo_table_population_matches_eligible":m["table_2_guo_n"]==den},
 "meng":{"registry_before_planned_first_enrollment_days":days,"registry_secondary_to_publication_primary":sorted(rs&pp),"registry_primary_to_publication_secondary":sorted(rp&ps),"registry_primary_still_publication_primary":sorted(rp&pp),"registry_secondary_not_listed_in_abstract":sorted(rs-(pp|ps))},
 "finger":{"countries":f["country_count"],"centers":len(f["cities"]),"randomized":sum(f["randomized"]),"modified_ITT":sum(f["modified_ITT"]),"rounded_two_year_within_arm_difference":round(f["NTB_Z_at_2_y"][0]-f["NTB_Z_at_2_y"][1],3),"reported_annual_model_difference":f["NTB_Z_annual_difference"]},
 "prediva":p,"mapt_adjusted_p":x["mapt"]["p_adjusted"],
 "exert":{"normal_approx_two_sided_p":round(erfc(abs(z)/sqrt(2)),6),"normal_approx_CI":[round(e["estimate"]-1.96*e["SE"],6),round(e["estimate"]+1.96*e["SE"],6)],"reported":e}
}
print(json.dumps(out,ensure_ascii=False,indent=2))
