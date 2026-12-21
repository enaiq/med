#!/usr/bin/env python3
"""Read public group totals only and verify R197's tabular field correspondences."""
import json
from decimal import Decimal, ROUND_HALF_UP
from math import erfc, sqrt
from pathlib import Path

d = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
cn, paper, reg = d["domestic_Liu2025"], d["Guigay2021"], d["EudraCT_v1"]
S, C = d["KEYNOTE_B10"], d["separate_controls"]

def pct(k, n):
    return Decimal(k) * 100 / Decimal(n)

def rounded_str(x, decimals):
    return str(Decimal(x).quantize(Decimal(1).scaleb(-decimals), rounding=ROUND_HALF_UP))

def counts_for_rounding(r, n, decimals=1):
    return [k for k in range(n+1) if rounded_str(pct(k,n),decimals) == rounded_str(r,decimals)]

def pct_list(k, n, decimals):
    return [rounded_str(pct(a, b), decimals) for a,b in zip(k,n)]

def add(a,b):
    return [x+y for x,y in zip(a,b)]

def sub(a,b):
    return [x-y for x,y in zip(a,b)]

def chi2_two_proportions(a,n,c,m):
    b, e = n-a, m-c
    z = (n+m) * (a*e-b*c)**2 / (n*m*(a+c)*(b+e))
    return z, erfc(sqrt(z/2))

week = paper["central_week12"]
best = paper["investigator_best_tumor_response"]
wevents = add(week["cr"], week["pr"])
bevents = add(best["cr"], best["pr"])
ws = pct_list(wevents, week["submitted"], 0)
assert ws == week["print_pct"]
assert add(add(add(bevents,best["sd"]),best["pd"]),best["unevaluable_or_missing"]) == paper["itt"]
bestp = chi2_two_proportions(bevents[0],paper["itt"][0],bevents[1],paper["itt"][1])
weekp = chi2_two_proportions(wevents[0],week["submitted"][0],wevents[1],week["submitted"][1])
assert rounded_str(weekp[1],2) == week["print_p"]
assert rounded_str(bestp[1],2) == best["print_p"]

keys = ("orr_pct","pfs_month","os_month")
original = dict(zip(keys,(ws,reg["pfs_month"],paper["os_month"])))
matched = {}
first_arm_minus_second = {}
for t in keys:
    got = list(map(Decimal,cn["cited_outcomes"][t]))
    target = list(map(Decimal,original[t]))
    matched[t] = {
        "same_arm_matches":sum(x==y for x,y in zip(got,target)),
        "swapped_arm_matches":sum(x==y for x,y in zip(got,target[::-1])),
        "domestic_minus_crossed": [str(x-y) for x,y in zip(got,target[::-1])]
    }
    first_arm_minus_second[t] = {"domestic":str(got[0]-got[1]),"source":str(target[0]-target[1])}
direct = sum(v["same_arm_matches"] for v in matched.values())
swapped = sum(v["swapped_arm_matches"] for v in matched.values())
assert (direct,swapped)==(0,5)
assert matched["pfs_month"]["domestic_minus_crossed"]==["-0.1","0.0"]
assert sub(paper["enrolled_randomized"],paper["excluded_from_analysis"]) == paper["itt"]
assert sum(paper["enrolled_randomized"])==541 and sum(paper["itt"])==cn["enrolled_stated"]==539
assert reg["pfs_number_of_subjects_analysed"]==paper["pfs_events"]
assert reg["os_number_of_subjects_analysed"]==reg["sae_all_cause_deaths"]
assert reg["os_number_of_subjects_analysed"]!=paper["os_events"]

r1=reg["objective_response"]; r2=reg["best_overall_tumor_response"]
assert r1==r2 and r1["number_of_subjects_analysed"]==paper["itt"]
registry_pct_numerators=[counts_for_rounding(row[0],n) for row,n in zip(r1["point_and_ci"],r1["number_of_subjects_analysed"])]
assert registry_pct_numerators==[[],[16]]

L=cn["domestic_total"]
recur = pct_list(cn["table1_recur"]["n"],[L,L],1)
metastasis=pct_list(cn["table1_metastasis"]["n"],[L,L],1)
assert recur==["68.4","31.6"] and metastasis==cn["table1_metastasis"]["printed_pct"]
o=cn["observed_outcomes"]
assert sum(o)==L
own_outcome=pct_list([sum(o[:2]),sum(o[:3])],[L,L],1)
assert own_outcome==cn["printed_orr_dcr_pct"]
early=S["early_2022"]; late=S["later_2024"]
assert pct_list([early["orr_n"]],[early["efficacy_n"]],1)==[cn["body_b10_early_orr_pct"]]
assert int(rounded_str(pct(early["orr_n"],early["efficacy_n"]),0))==early["printed_orr_pct"]
assert [cn["body_b10_phase"], early["title_phase"], early["methods_phase"],late["phase"]]==["IV","VI","IV","IV"]

out = {
  "axis":d["axis"],
  "endpoints_alignment":{"rows":matched,"direct_matches_of_6":direct,"exchanged_matches_of_6":swapped,"arm_differences":first_arm_minus_second},
  "Guigay2021":{"randomized":sum(paper["enrolled_randomized"]),"itt":sum(paper["itt"]),"week12_pct":pct_list(wevents,week["submitted"],6),"central_week12_pearson_p":round(weekp[1],9),"investigator_best_itt_pct":pct_list(bevents,paper["itt"],6),"investigator_best_pearson_p":round(bestp[1],9),"sae_pct":pct_list(paper["serious_adverse_event"],paper["safety"],4),"pfs_events":paper["pfs_events"]},
  "registry":{"identical_orr_cells_including_ci":6,"displayed_as_tenths_percent_candidate_numerators":registry_pct_numerators,"os_analysis_label_equals_same_registry_all_cause_deaths":reg["os_number_of_subjects_analysed"],"pfs_analysis_label_equals_2021_events":reg["pfs_number_of_subjects_analysed"]},
  "domestic":{"local_recurrence_one_decimal":recur,"metastasis_one_decimal":metastasis,"orr_dcr_one_decimal":own_outcome},
  "keynote_b10":{"early_percent":pct_list([early["orr_n"]],[early["efficacy_n"]],6)[0],"early_efficacy_n":early["efficacy_n"],"early_safety_n":early["safety_n"],"later_percent_on_enrolled_total":pct_list([late["orr_n"]],[late["published_enrolled_n"]],6)[0]},
  "independent_trials":{"extreme_randomized":C["EXTREME_2008"]["randomized"],"change2_randomized":sum(C["CHANGE2_2021"]["randomized"])}
}
print(json.dumps(out, ensure_ascii=False, sort_keys=True, indent=2))
