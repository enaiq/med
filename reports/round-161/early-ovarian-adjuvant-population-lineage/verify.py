#!/usr/bin/env python3
"""Recompute public aggregate denominator and interval checks. Standard library only."""
from decimal import Decimal, ROUND_HALF_UP
from math import erfc, log, sqrt
from pathlib import Path
from statistics import NormalDist
import json

def displayed_percent(k, n, places=1):
    return str((Decimal(k) * 100 / Decimal(n)).quantize(
        Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP))

def fits_pct(k,n,p):
    return displayed_percent(k,n,len(p.partition(".")[2])) == p

def p_normal(z):
    return erfc(abs(z) / sqrt(2))

def wald(hr,ci,level,hr_places,ci_places):
    critical=NormalDist().inv_cdf((1+level)/2)
    h=0.5*10**(-hr_places)
    c=0.5*10**(-ci_places)
    lo,hi=ci
    minimum_se=log((hi-c)/(lo+c))/(2*critical)
    maximum_se=log((hi+c)/(lo-c))/(2*critical)
    min_z=min(abs(log(hr-h)),abs(log(hr+h)))/maximum_se
    max_z=max(abs(log(hr-h)),abs(log(hr+h)))/minimum_se
    se=log(hi/lo)/(2*critical)
    return {"level":level,"se":se,"center_z":abs(log(hr))/se,"center_p":p_normal(log(hr)/se),
            "rounding_outer_p":[p_normal(max_z),p_normal(min_z)]}

def main():
    d=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    pk,co=d["pku"],d["cochrane"]
    identity={}
    for cut in ("five","ten"):
        for endpoint in ("OS","PFS"):
            key=f"{cut}_{endpoint}"
            src=co[cut][endpoint]
            identity[key]={"same_HR":pk[cut][endpoint]==src["HR"],"trials":src["trials"],"n":src["n"],
                           "coverage_vs_1277":src["n"]/co["review_n"]}
    assert co["trials_screened_to_review"]==5 and co["meta_trials"]==4 and all(x["same_HR"] for x in identity.values())
    g=d["gog"]; b, c, f=g["bell"],g["chan"],g["foundation"]
    eligible_percent=b["eligible"]/b["enrolled"]*100
    neuro=[x/y*100 for x,y in zip(b["grade_3_4_neurotoxicity"],b["treated"])]
    assert c["stage_1"]+c["stage_2"]==c["eligible"]==b["eligible"]
    assert [displayed_percent(k,n,0) for k,n in zip(b["grade_3_4_neurotoxicity"],b["treated"])]==["2","11"]
    assert c["five_year_serous_RFS_long_short"]==f["serous_five_year_as_labeled_long_short"][::-1]
    w95=wald(c["serous_HR"],c["serous_CI"],0.95,2,2)
    w99=wald(c["serous_HR"],c["serous_CI"],0.99,2,2)
    same_prefix=[(c["adjacent_p"]-.005,c["adjacent_p"]+.005),(f["adjacent_p"]-.0005,f["adjacent_p"]+.0005)]
    assert all(w["rounding_outer_p"][1]<lo for w in (w95,w99) for lo,hi in same_prefix[:1])
    assert w95["rounding_outer_p"][0]>same_prefix[1][1] and w99["rounding_outer_p"][1]<same_prefix[1][0]
    all_bell=wald(b["recurrence_HR"],b["recurrence_CI"],.95,3,2)
    br=all_bell["rounding_outer_p"]
    assert max(br[0],.175)<min(br[1],.185)
    a=d["icon_action"]
    assert a["icon_n"]+a["action_n"]==sum(a["randomized_arms"])==a["oncolo_table_population"]
    assert a["oncolo_text_OS_5y"]==a["all_OS_5y"] and a["oncolo_text_OS_p"]==a["all_OS_p"]
    s=d["seer"]
    totals=s["OCCC_fixed_arm_totals"]; a0=s["OCCC_abstract_chemo"]; pp=s["OCCC_rows"]
    assert sum(totals)==s["OCCC_total"]
    percentages={str(n):[sum(fits_pct(k,n,p) for row in pp.values() for k,p in zip(row["counts"][j],row["pct"][j])) for j in range(2)] for n in [totals[0],totals[1],a0,s["OCCC_total"]-a0]}
    slots=sum(len(row["counts"][0]) for row in pp.values())
    hits=[[n for n in range(1,s["OCCC_total"]+1) if all(
        fits_pct(k,n,p) for row in pp.values() for k,p in zip(row["counts"][j],row["pct"][j])
    )] for j in range(2)]
    assert hits==[[totals[0]],[totals[1]]]
    assert all([sum(group) for group in row["counts"]]==totals for row in pp.values())
    assert s["OCCC_fup_ci"][0]>s["OCCC_fup_ci"][1]>s["OCCC_fup_mean"]
    assert s["EEOC_fup_median"]<s["EEOC_fup_ci"][0]
    assert s["OCCC_stratum"]["IA_IB"]["oncolo"][-1]==s["OCCC_stratum"]["IC"]["published"][-1]
    assert s["OCCC_stratum"]["IA_IB"]["published"][-1]!=s["OCCC_stratum"]["IA_IB"]["oncolo"][-1]
    p=d["pumch"]
    assert [x+y for x,y in zip(p["chemo_counts"],p["observation_counts"])]==p["six_cohort_totals"]
    assert [sum(p["chemo_counts"]),sum(p["observation_counts"])]==p["total_arms_reported"]
    assert sum(p["six_cohort_totals"])==p["overall_reported_n"]
    assert [displayed_percent(x,sum(totals)) for x in totals]==p["OCCC_seer_pct"]
    assert [displayed_percent(x,sum(p["stage_IC_counts"])) for x in p["stage_IC_counts"]]==p["stage_IC_pct"]
    out={
       "cochrane_fingerprint":identity,
       "gog_population":{"enrolled":b["enrolled"],"eligible":b["eligible"],"delta":b["enrolled"]-b["eligible"],"eligible_percent":eligible_percent,"treated":sum(b["treated"]),"grade3_4_neurotoxicity_percents":[round(x,6) for x in neuro],"serous_n_possible_from_rounded_percent":[n for n in range(1,c["eligible"]+1) if fits_pct(n,c["eligible"],str(c["serous_pct"]))]},
       "gog_ci_recalculation":{"chan_under_95_percent":w95,"chan_under_99_percent":w99,"positive_control_bell_95_percent":all_bell,"distinct_printed_p":{"chan_HR_adjacent":c["adjacent_p"],"chan_KM_five_year_text":c["P_curve"],"chan_all_histology_homogeneity":c["P_homogeneity_all_cell_types"],"gog_foundation_HR_adjacent":f["adjacent_p"]},"actual_test_choice_uninferred":True},
       "gog_RFS_order":{"source":c["five_year_serous_RFS_long_short"],"foundation_as_labeled":f["serous_five_year_as_labeled_long_short"]},
       "icon_action":{"total":sum(a["randomized_arms"]),"OS_at_5y_delta_pp":a["all_OS_5y"][0]-a["all_OS_5y"][1],"RFS_at_5y_delta_pp":a["all_RFS_5y"][0]-a["all_RFS_5y"][1],"pooled_OS_matches_later_histology_sentence":True},
       "seer_table1":{"slots_per_arm":slots,"pct_matches_for_candidate_n_versus_chemo_and_control":percentages,"unique_denominators":hits,"abstract_minus_tabulated_chemo_n":a0-totals[0],"abstract_chemo_plus_tabulated_obs":a0+totals[1],"EEOC_5y":s["EEOC_5y"],"OCCC_5y_abstract":s["OCCC_5y_abstract"],"OCCC_5y_body":s["OCCC_5y_body"],"OCCC_subgroup_p_comparisons":s["OCCC_stratum"],"followup":{"EEOC_median_minus_printed_lower":s["EEOC_fup_median"]-s["EEOC_fup_ci"][0],"OCCC_CI_endpoint_order_gap":round(s["OCCC_fup_ci"][0]-s["OCCC_fup_ci"][1],5),"OCCC_mean_minus_sorted_lower":round(s["OCCC_fup_mean"]-min(s["OCCC_fup_ci"]),5)}},
       "pumch_positive_control":{"patient_slots":sum(p["six_cohort_totals"]),"chemo_then_obs":p["total_arms_reported"],"SEER_controlled_counts":totals,"stage_IC_population":sum(p["stage_IC_counts"])}
    }
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
