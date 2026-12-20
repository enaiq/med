#!/usr/bin/env python3
"""Offline checks using only published aggregate text copied into source-values.json."""
import json
from decimal import Decimal, ROUND_DOWN, ROUND_HALF_UP
from math import ceil, comb, erfc, exp, log, sqrt
from pathlib import Path
from statistics import NormalDist

V = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
Z = NormalDist().inv_cdf(0.975)
D = Decimal

def report_round(x, pattern, mode=ROUND_HALF_UP):
    return x.quantize(D(pattern), rounding=mode) == D(pattern)

def count_candidates(n, print_value):
    return [k for k in range(n + 1) if report_round(D(100 * k) / D(n), print_value)]

def denominators(k, print_value, cap, mode=ROUND_HALF_UP):
    return [n for n in range(max(1, k), cap + 1)
            if report_round(D(k * 100) / D(n), print_value, mode)]

def half_print(s):
    return D(1).scaleb(D(s).as_tuple().exponent) / 2

def cox_binary(row):
    lo, hi = (D(row[key]) for key in ("low", "high"))
    lowest, highest = lo-half_print(row["low"]), hi+half_print(row["high"])
    se_min = 2/sqrt(row["upper_events"])
    se_max_given_print = log(float(highest/lowest))/(2*Z)
    se_from_print = log(float(hi/lo))/(2*Z)
    raw_events_needed = 4/se_max_given_print**2
    point = float(row["hr"])
    return {"conventional_model_event_bound":row["upper_events"],
            "single_binary_log_Cox_Wald_se_min":se_min,
            "reported_95ci_se_max_including_rounding":se_max_given_print,
            "required_events_unrounded_lower_bound":raw_events_needed,
            "required_integer_events_at_least":ceil(raw_events_needed),
            "interval_information_compatible_with_event_budget":ceil(raw_events_needed)<=row["upper_events"],
            "implied_Wald_two_sided_p_at_printed_midpoint_width":erfc(abs(log(point)/se_from_print)/sqrt(2)),
            "log_symmetric_geometric_center_of_printed_limits":sqrt(float(hi*lo))}

def categorical(cells):
    a,b,c,d=cells
    n=a+b+c+d
    row1,row2,col1,col2=a+b,c+d,a+c,b+d
    numer=a*d-b*c
    denom=row1*row2*col1*col2
    chisq=n*numer**2/denom
    yates=n*max(0,abs(numer)-n/2)**2/denom
    line=lambda x:comb(col1,x)*comb(col2,row1-x)
    ref=line(a)
    weights=[line(x) for x in range(max(0,row1-col2),min(row1,col1)+1)]
    return {"Pearson_chi2":chisq,"Pearson_two_sided_p":erfc(sqrt(chisq/2)),
            "Yates_two_sided_p":erfc(sqrt(yates/2)),
            "Fisher_probability_order_two_sided_p":sum(w for w in weights if w<=ref)/comb(n,row1)}

def mh_rr(rows, correction):
    num=den=varnum=0.0
    for a,n,c,m in rows:
        if correction and min(a,n-a,c,m-c)==0:
            a,c,n,m=a+0.5,c+0.5,n+1,m+1
        t=n+m
        num+=a*m/t
        den+=c*n/t
        varnum+=(n*m*(a+c)-a*c*t)/t**2
    rr=num/den
    se=sqrt(varnum/(num*den))
    return {"RR_six_vs_extended":rr,
            "lo":rr*exp(-Z*se),"hi":rr*exp(Z*se)}

A,S,E,T,M=map(V.get,["asco_2021","swedish_2024","geino_2020","xu_2016","xu_2017"])
cross_pair={
    "matched_HR_and_95CI_fields_count":sum(x==y for x,y in zip(A["OS_Cox"][:3],S["table3_PS_1to2"][:3])),
    "P_difference_in_printed_units":float(D(S["table3_PS_1to2"][3])-D(A["OS_Cox"][3])),
    "SE_normal_Wald_from_shared_limits": log(float(D(A["OS_Cox"][2])/D(A["OS_Cox"][1])))/(2*Z),
    "n_randomized_vs_registry": [A["randomized"],S["registry_total"]],
}
survival=[]
for label,median,rate in zip(["control","extended"],A["OS_median_months"],A["OS_24m_pct"]):
    mmax=D(median)+half_print(median)
    pmin=D(rate)-half_print(rate)
    assert mmax<24 and pmin>50
    survival.append({"arm":label,"median_latest_month_with_rounding":float(mmax),
                     "24mo_same_KM_upper_pct":50,
                     "24mo_print_lower_pct":float(pmin),
                     "min_gap_percentage_points":float(pmin-50)})
frac={k:count_candidates(A["randomized"],A[k]) for k in ["deaths_pct","progression_pct","total_LTS_pct"]}
assert frac=={"deaths_pct":[131],"progression_pct":[143],"total_LTS_pct":[79]}
cox={row["id"]:cox_binary(row) for row in V["cox_ci_rows"]}
assert [cox[k]["required_integer_events_at_least"] for k in [
    "GEINO2019 randomized PFS","GEINO2019 randomized OS",
    "GEINO2020 randomized OS","GEINO2021 randomized OS"]]==[467,332,111,519]
assert cox["GEINO2020 randomized OS"]["interval_information_compatible_with_event_budget"]
assert cross_pair["matched_HR_and_95CI_fields_count"]==3
early=V["early_mgmt"]
point_lo,point_hi=D(early["hr"])-half_print(early["hr"]),D(early["hr"])+half_print(early["hr"])
ci_floor=D(early["low"])-half_print(early["low"])
assert ci_floor>point_hi
labels={"same_article_mgmt_pfs_ci_min_separation":float(ci_floor-point_hi)}
h=E["safety_table"][0]
group=E["arms_control_and_extended"]
per_n={m:denominators(k,p,n) for m,k,p,n in zip(["control","extended"],h["counts"],h["percent"],group)}
assert per_n=={"control":[],"extended":[]}
h_result={"published_pct": h["percent"],"recomputed_percent": [100*k/n for k,n in zip(h["counts"],group)],
          "compatible_integer_denominators_up_to_declared_population":per_n}
for mode,tag in [(ROUND_HALF_UP,"nearest"),(ROUND_DOWN,"truncated")]:
    x,y=[denominators(k,p,300,mode) for k,p in zip(h["counts"],h["percent"])]
    h_result["common_integer_denom_"+tag]=sorted(set(x).intersection(y))
    assert h_result["common_integer_denom_"+tag]==[100]
h_result["neighbor_pct_rounding_positive_controls"]=[
    all(report_round(100*D(k)/D(n),p) for n,k,p in zip(group,row["counts"],row["percent"]))
    for row in E["safety_table"][1:]]
assert all(h_result["neighbor_pct_rounding_positive_controls"])
baseline={}
for row in T["baseline"]:
    r=categorical(row["cells"])
    r["printed_p"]=row["printed_p"]
    r["Pearson_matches_printed_p"]=report_round(D(r["Pearson_two_sided_p"]),row["printed_p"])
    baseline[row["id"]]=r
assert sum(row["Pearson_matches_printed_p"] for row in baseline.values())==4
assert not baseline["intraoperative_MRI"]["Pearson_matches_printed_p"]
tox=[]
for row in T["aggregate_toxicity"]:
    k,p=row["count"],row["pct"]
    tox.append({"label":row["label"],"whole_group_count":k,"publication_pct":p,
                "actual_percent_n93":100*k/T["total"],
                "compatible_n_up_to_93":denominators(k,p,T["total"]),
                "compatible_n_up_to_300":denominators(k,p,300)})
assert tox[-1]["compatible_n_up_to_300"]==[96]
assert tox[-1]["compatible_n_up_to_93"]==[]
events=sum(row["whole_group_count"] for row in tox)
rows=[v["count_and_total_6_count_and_total_long"] for v in M["rows"]]
assert events==rows[-1][0] and rows[-1][2]==0
assert sum(a+c for a,n,c,m in rows)==M["printed_combined_events"]
ref=mh_rr(rows,True)
assert [f"{ref[k]:.2f}" for k in ("RR_six_vs_extended","lo","hi")]==M["printed_mantel_haenszel_RR"]
alt=[{"events_hypothetical_6_cycle":i,"events_hypothetical_extended":events-i,
      **mh_rr(rows[:-1]+[(i,48,events-i,45)],True)} for i in range(events+1)]
sensitivity={"reported_rows_corrected":ref,"same_rows_without_half_cell_correction":mh_rr(rows,False),
             "exclude_Xu_2016_row":mh_rr(rows[:-1],True),
             "assume_20_distinct_people_hypothetical_allocations":alt,
             "condition_min_RR":min(r["RR_six_vs_extended"] for r in alt),
             "condition_max_RR":max(r["RR_six_vs_extended"] for r in alt),
             "condition_intervals_containing_null":sum(r["lo"]<=1<=r["hi"] for r in alt)}
totals=[sum(row[i] for row in rows) for i in (1,3)]
assert totals==[170,174]
whole={"sweden_table_matches_GEINO_numeric_fields":cross_pair,
       "GEINO2021_same_survival_clock":survival,
       "GEINO2021_published_counts_inverted_by_display_rounding":frac,
       "conventional_Cox_event_bounds":cox,
       "GEINO2019_MGMT_PFS":labels,
       "GEINO2020_hospitalization":h_result,
       "Xu2016_baseline":baseline,
       "Xu2016_safety":tox,
       "Xu2016_concurrent_radiochemotherapy":29+24,
       "Xu2017_safety_rows_total_6_and_long":totals,
       "Xu2017_toxicity_sensitivity":sensitivity}
print(json.dumps(whole,ensure_ascii=False,indent=2,sort_keys=True))
