#!/usr/bin/env python3
"""Reconcile published study identifiers, clinical endpoints and aggregate counts."""
import json
from decimal import Decimal, ROUND_HALF_UP
from math import exp, log, sqrt
from pathlib import Path
from statistics import NormalDist

def rounded_fraction(k,n,d=1):
    scale=Decimal(1).scaleb(-d)
    return float((Decimal(100)*Decimal(k)/Decimal(n)).quantize(scale,rounding=ROUND_HALF_UP))

def feasible_total(n,rates):
    out=[]
    for a in range(1,n):
        b=n-a
        ap=[i for i in range(a+1) if rounded_fraction(i,a)==rates[0]]
        bp=[i for i in range(b+1) if rounded_fraction(i,b)==rates[1]]
        if ap and bp: out.append([a,b,ap,bp])
    return out

def main():
    d=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    c,p,g,h,m,e,r=[d[k] for k in ("domestic_2020","paragon","logs","domestic_2024","milo","emr","identifier_transfer")]
    assert len(p["best_CR_PR_SD_PD"])==4 and sum(p["best_CR_PR_SD_PD"])==sum(p["cohort_histology_reporting"])==p["n"]
    cb3=sum(p["cb_3mo_by_PR_SD"]); bestORR=sum(p["best_CR_PR_SD_PD"][:2])
    assert rounded_fraction(cb3,p["n"],0)==c["paragon_two_time_rates"][0]==p["cb_3mo_printed_pct"]
    assert c["paragon_two_time_rates"][1]==p["cb_6mo_printed_pct"] and c["paragon_label"]=="ORR"
    assert [rounded_fraction(i,p["n"],0) for i in p["best_CR_PR_SD_PD"][1:]]==c["same_paragon_best_PR_SD_PD"]
    assert bestORR==5 and p["cb_3mo_by_PR_SD"][0]==1
    g_rates=[rounded_fraction(a,b) for a,b in zip(g["response_counts"],g["randomized"])]
    assert c["logs_sentence_ORR_order"]==g_rates[::-1] and g_rates==g["nrgo_2019_orr_pct"]
    assert c["logs_sentence_DOR_order"]==g["DOR"] and c["logs_sentence_PFS_order"]==g["reported_main_PFS"]==h["quoted_logs_PFS"]
    x,y=g["response_counts"]; a,b=g["randomized"]
    odds=x*(b-y)/(y*(a-x))
    se=sqrt(1/x+1/(a-x)+1/y+1/(b-y))
    q=NormalDist().inv_cdf(.975)
    rr=[round(odds,2),round(exp(log(odds)-q*se),2),round(exp(log(odds)+q*se),2)]
    assert rr==g["nrgo_2019_orr_or_ci"]
    g_ne=sum(g["standard_preselected_letrozole_tamoxifen"])
    assert g_ne==70 and h["same_sentence_lists_endocrine_options"]==2
    assert m["interim_n"]==h["milo_cutoff_n"] and m["interim_PFS"]==h["milo_PFS"] and m["PFS_assessor"]!=g["PFS_assessor"]
    em64=feasible_total(e["registry_safety_total"],e["ORR_pct"])
    em65=feasible_total(sum(e["randomized"]),e["ORR_pct"])
    assert em64==[] and em65==[[32,33,[3],[4]]]
    assert [rounded_fraction(a,b) for a,b in zip(e["discontinued_count"],e["randomized"])]==e["discontinued_pct"]
    assert e["asco"]["stated_study_sample"]==e["registry_safety_total"]!=sum(e["randomized"])
    assert set.intersection(*(set(row) for row in e["arm_aggregate_regimens"]))=={"pimasertib"}
    assert set.intersection(*(set(row) for row in e["asco"]["wording_implied_arms"]))==set()
    assert r["gog_actual_nct"]==g["trial_id"]!=r["nrggy004_actual_nct"]
    out={"fixed_commit":d["fixed_commit"],
      "PARAGON":{"clinical_benefit_3months":[cb3,p["n"],rounded_fraction(cb3,p["n"],3)],"its_PR_SD":p["cb_3mo_by_PR_SD"],"clinical_benefit_6months_published_percent":p["cb_6mo_printed_pct"],"best_ORR":[bestORR,p["n"],rounded_fraction(bestORR,p["n"],3)],"same_original_best_CR_PR_SD_PD":p["best_CR_PR_SD_PD"]},
      "LOGS":{"trial_arms":g["names"],"randomized":g["randomized"],"response_counts":g["response_counts"],"source_ORR_percent":g_rates,"China_2020_order":c["logs_sentence_ORR_order"],"ordinarily_unadjusted_OR_and_CI":rr,"same_China_2020_sentence_correct_PFS_and_DOR":[g["reported_main_PFS"],g["DOR"]],"preselected_endocrine_in_investigator_choice_arm":[g["standard_preselected_letrozole_tamoxifen"],g_ne,130,rounded_fraction(g_ne,130,6)]},
      "MILO":{"preplanned_interim_and_accumulated_final":[m["interim_n"],m["final_randomized_n"]],"difference":m["final_randomized_n"]-m["interim_n"],"BICR_interim_PFS":m["interim_PFS"],"HR_and_CI":m["interim_PFS_hr_ci"],"assessment_differs_from_LOGS":m["PFS_assessor"]!=g["PFS_assessor"]},
      "EMR":{"actual_arms":e["arm_aggregate_regimens"],"as_read_from_ASCO_as_two_monotherapies":e["asco"]["wording_implied_arms"],"randomized_groups":e["randomized"],"separate_safety_n":e["registry_safety_total"],"rounding_compatible_all_arm_assignments_with_total_64":em64,"with_total_65":em65,"compatible_discontinuations":e["discontinued_count"]},
      "identity":{"LOGS":r["gog_actual_nct"],"NRG-GY004":r["nrggy004_actual_nct"]}}
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
