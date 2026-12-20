#!/usr/bin/env python3
"""Recompute numerical identifications and randomized-denominator boundaries."""
import json
from decimal import Decimal
from math import comb, erfc, sqrt
from pathlib import Path

def exact_round_candidates(n, printed, digits=1):
    mid=Decimal(str(printed))
    half=Decimal(5).scaleb(-digits-1)
    return [k for k in range(n+1) if mid-half <= Decimal(k)*100/n < mid+half]

def fisher_two_sided(k1,n1,k2,n2):
    k=k1+k2
    low,high=max(0,k-n2),min(k,n1)
    mass=lambda x: comb(n1,x)*comb(n2,k-x)
    obs=mass(k1)
    return sum(mass(x) for x in range(low,high+1) if mass(x)<=obs)/comb(n1+n2,k)

def pearson_p(k1,n1,k2,n2):
    p=(k1+k2)/(n1+n2)
    z=(k1/n1-k2/n2)/sqrt(p*(1-p)*(1/n1+1/n2))
    return erfc(abs(z)/sqrt(2))

def pct(n,d):
    return round(100*n/d,6)

def main():
    d=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    c,w,f,s,r=[d[k] for k in ("china","walsh","ffcd","stahl","cureus")]
    walsh_print_vector=c["time_months_both_versions"]+sum(c["two_arm_survival_1_2_3_years_both_versions"],[])+[c["headline_p_both_versions"]]
    walsh_source_vector=w["median_survival_months"]+sum(w["survival_1_2_3_year_pct"],[])+[w["survival_p"]]
    assert len(walsh_print_vector)==9 and walsh_print_vector==walsh_source_vector
    assert c["time_months_both_versions"]!=w["median_follow_up_months"]
    assert c["publisher_PDF_attribution"]!=c["reference_4_actual_author"]==c["publisher_HTML_attribution"]
    assert sum(w["randomized"])==113
    w_follow_diff=[x-y for x,y in zip(w["median_survival_months"],w["median_follow_up_months"])]
    f_total=sum(f["randomized"])
    assert f_total==259==sum(f["histology_scc_adeno"])
    assert sum(f["eligible_nonrandom_reasons_counts"])==f["eligible"]-f_total==185
    assert f["registered"]-f["eligible"]==7
    duo=f_total+sum(s["randomized"])
    assert duo==d["prior_literature"]["randomized_total"]==431
    vect=s["local_pfs_2y_pct"]+[s["local_pfs_p"]]
    assert r["duplicated_local_result_stahl_para"]==r["duplicated_local_result_ffcd_para"]==vect
    assert r["duplicated_local_result_ffcd_para"][:2]!=f["local_control_2y_pct"]
    assert r["correct_FFCD_same_para_os_and_p"]==f["os_2y_pct"]+[f["os_adjusted_p_for_difference"]]
    assert r["correct_FFCD_3mo_mortality_and_p"]==f["mortality_3m_pct"]+[f["mortality_3m_p"]]
    candidates=[exact_round_candidates(n,r) for n,r in zip(f["randomized"],f["mortality_3m_pct"])]
    assert candidates==[[12],[1]]
    ni,nj=f["randomized"];x,y=(t[0] for t in candidates)
    p_val=pearson_p(x,ni,y,nj)
    out={"fixed_commit":d["fixed_commit"],"China_Walsh":{
    "matching_number_fields":len(walsh_source_vector),"source_values_matched":walsh_source_vector,
    "quoted_as_follow_up_months":c["time_months_both_versions"],
    "source_follow_up_months":w["median_follow_up_months"],
    "differences_in_months":w_follow_diff,"source_verbs_authors":[c["publisher_PDF_attribution"],c["publisher_HTML_attribution"],c["reference_4_actual_author"]],
    "randomized_ITT":w["randomized"]},
    "FFCD":{"registered_eligible_randomized":[f["registered"],f["eligible"],f_total],
    "randomized_by_arm":f["randomized"],"percent_randomized_among_registered_or_eligible":[pct(f_total,f["registered"]),pct(f_total,f["eligible"])],
    "registered_minus_eligible":f["registered"]-f["eligible"],"eligible_nonrandom_counts":f["eligible_nonrandom_reasons_counts"],
    "eligible_nonrandom_total":sum(f["eligible_nonrandom_reasons_counts"]),
    "histology_pct":[pct(x,f_total) for x in f["histology_scc_adeno"]],
    "mortality_numerators_ordinary_rounding_if_full_randomized_arm":candidates,
    "mortality_3mo_Pearson_description_only":round(p_val,9),
    "mortality_3mo_Fisher_description_only":round(fisher_two_sided(x,ni,y,nj),9)},
    "adjacent_downstream_repeat":{"vector_as_Stahl_and_FFCD_text":vect,"FFCD_actual_2y_local_control":f["local_control_2y_pct"],
    "difference_in_percentage_points_at_the_published_local_endpoints_not_a_cross_trial_comparison":[round(s["local_pfs_2y_pct"][0]-s["local_pfs_2y_pct"][1],2),round(f["local_control_2y_pct"][0]-f["local_control_2y_pct"][1],2)],
    "FFCD_same_paragraph_positive_control_OS":r["correct_FFCD_same_para_os_and_p"],
    "FFCD_same_paragraph_positive_control_mortality":r["correct_FFCD_3mo_mortality_and_p"],
    "Stahl_equivalence_p_separate":[s["os_2y_pct"],s["os_equivalence_abstract_p_upper"]]},
    "cochrane_number_of_participants_in_two_distinct_trials":duo}
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
