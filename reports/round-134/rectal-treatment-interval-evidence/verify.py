#!/usr/bin/env python3
"""Reproduce comparisons from the explicitly listed published aggregate values."""
from fractions import Fraction
from math import comb, erfc, exp, log, sqrt
from pathlib import Path
import json


def compatible_counts(n,pct,step=1):
    p,width=Fraction(str(pct)),Fraction(str(step))/2
    return [k for k in range(n+1) if p-width <= Fraction(100*k,n) < p+width]

def table_stats(k1,n1,k0,n0):
    f1,f0=n1-k1,n0-k0
    rr=(k1/n1)/(k0/n0)
    est=k1*f0/(f1*k0)
    se=sqrt(1/k1+1/k0+1/f1+1/f0)
    K,N=k1+k0,n1+n0
    observed=comb(n1,k1)*comb(n0,k0)
    terms=[comb(n1,t)*comb(n0,K-t) for t in range(max(0,K-n0),min(n1,K)+1)]
    fisher=float(Fraction(sum(x for x in terms if x<=observed),comb(N,K)))
    chi=N*(k1*f0-f1*k0)**2/(n1*n0*K*(N-K))
    return {"risks_percent":[100*k1/n1,100*k0/n0],"risk_ratio":rr,"odds_ratio":est,
            "odds_Wald95":[exp(log(est)-1.959963984540054*se),exp(log(est)+1.959963984540054*se)],
            "risk_difference_pp":100*(k1/n1-k0/n0),"Pearson_P":erfc(sqrt(chi/2)),"Fisher_two_sided_P":fisher}

def ratio_bounds(pct1,pct0):
    return [(pct1-.5)/(pct0+.5),(pct1+.5)/(pct0-.5)]

def center(row):
    key,est,lo,hi,p,level=row
    est_range=[est-.005,est+.005]
    center_range=[sqrt((lo-.005)*(hi-.005)),sqrt((lo+.005)*(hi+.005))]
    overlap=max(est_range[0],center_range[0])<=min(est_range[1],center_range[1])
    return {"key":key,"printed_point":est,"printed_p":p,"level":level,"point_range":est_range,
      "log_symmetric_center":sqrt(lo*hi),"log_symmetric_center_range":center_range,
      "compatible_allowing_rounding":overlap}

def compute(d):
    o={}
    s=d["stock"]; c=s["chinese"]; ix=s["covered_as_known"]; t=s["trial"]
    imm,delay=t["pooled_n"]
    pair=table_stats(c["table1_any"][1],delay,c["table1_any"][0],imm)
    surg=table_stats(c["table1_surgical"][1],delay,c["table1_surgical"][0],imm)
    byrow=[center(x) for x in s["extended_T3"]]
    assert [x["key"] for x in byrow if not x["compatible_allowing_rounding"]]==["three_SRTdelay_RFS","three_LRTdelay_RFS"]
    assert [round(x) for x in pair["risks_percent"][::-1]]==c["table1_pct_any"]==ix["lan_oncology_abstract_percent_aligned_immediate_delayed"][::-1]
    assert round(pair["odds_ratio"],2)==.61 and round(surg["odds_ratio"],2)==.70
    assert sum(t["three_arm_n"])+sum(t["two_arm_n"])==sum(t["pooled_n"])+t["three_arm_n"][-1]==840
    o["stockholm"]={"any_complication_delayed_vs_immediate":pair,"surgical_complication_delayed_vs_immediate":surg,
        "RFS_center":byrow,"other_center_checks_compatible":sum(x["compatible_allowing_rounding"] for x in byrow),
        "paper_2017_reported_and_later_design_limits":[ix["initial_noninferiority_margin"],ix["recalculated_margin_documented_in_update"]],
        "LR_first_and_updated":{"initial_pooled_counts":t["early_lr_events"][:2],"updated_pooled_counts":t["extended_short_course_lr_events"]}}
    p=d["polish"]
    e0,e1=p["eligible"]
    k0,k1=p["R0"]
    n0,n1=[n-m for n,m in zip(p["eligible"],p["margin_unavailable"])]
    whole=table_stats(k0,e0,k1,e1)
    complete=table_stats(k0,n0,k1,n1)
    dm=p["distant"]; lr=p["locoregional"]
    dm_limits=ratio_bounds(dm[0],dm[1])
    lr_limits=ratio_bounds(lr[0],lr[1])
    assert dm[2]-.005>max(dm_limits[1],dm[4]+.005)
    assert lr_limits[0]<=lr[2]<=lr_limits[1]
    assert [round(x) for x in complete["risks_percent"]]==p["table_R0_print_pct"]
    assert round(complete["odds_ratio"],2)==p["R0_OR"][0]
    assert sum(p["eligible"])==515 and sum(p["randomized"])==541
    o["Polish_II"]={"rounded_distant_risk_ratio_bounds":dm_limits,
        "display_distant_point_below_or_above_interval":dm[2]-dm[4],
        "conservative_distant_ratio_gap":dm[2]-.005-dm_limits[1],
        "rounded_local_failure_ratio_bounds":lr_limits,
        "R0_all_eligible":whole,"R0_when_two_unknown_margins_excluded":complete,
        "three_year_simple_rate_difference_pp":p["early_OS_3y"][0]-p["early_OS_3y"][1],
        "eight_year_rounded_rate_difference_pp":p["long_OS_8y"][0]-p["long_OS_8y"][1]}
    u=d["synthesis"]
    cns=[n for _,n,arr in u["study_rows"] if sum(arr)==n]
    assert len(cns)==13
    hn=next(z[2] for z in u["study_rows"] if z[0]=="Habr-Gama")
    cand=[compatible_counts(n,v) for n,v in zip(hn,u["habr_pcr_pct"])]
    assert cand==[[7],[14]]
    stage=[compatible_counts(n,v) for n,v in zip(hn,u["habr_primary_stage_III_pct"])]
    ph=table_stats(cand[1][0],hn[1],cand[0][0],hn[0])
    assert round(100*hn[0]/sum(hn),1)==u["habr_primary_share_short"]
    assert ph["Pearson_P"]>u["habr_pcr_chinese_p"] and ph["Fisher_two_sided_P"]>u["habr_pcr_chinese_p"]
    o["Chinese_synthesis"]={
     "13_checked_group_sums":cns,"printed_rows_sum":sum(cns),"printed_prose_total":u["chinese_text_and_petrelli_abstract_total"],
     "row_vs_prose_difference":sum(cns)-u["chinese_text_and_petrelli_abstract_total"],
     "Habr_pCR_marginal_rounding_counts":cand,"Habr_pCR_descriptive_late_vs_short":ph,
     "Habr_stage_III_display_rounding_counts":stage,"Habr_stage_III_source_p":u["habr_primary_stage_III_p"]}
    l=d["lyon"]
    o["Lyon"]={"clinical_response_difference_pp":l["clinical_tumor_response"][1]-l["clinical_tumor_response"][0],
        "pathology_downstage_difference_pp":l["pathology_downstage"][1]-l["pathology_downstage"][0],
        "sphincter_preservation_difference_pp":l["sphincter_preservation"][1]-l["sphincter_preservation"][0],
        "first_report_and_followup_enrollment_labels":[l["first_report_enrolled"],l["extended_randomized"]]}
    g=d["greccar"]; n1,n2=g["randomized"]; a,b=g["pcr"]; m1,m2=g["groups_resected"]
    assert a+b==g["ypT0"]-g["nodal_positives_among_ypT0"] and m1+m2==g["space_resection_n"]
    assert n1+n2==g["nct_actual_n"] and sum(g["randomized"])-g["space_resection_n"]==12
    o["GRECCAR_6"]={"ITT_rates_pct":[100*a/n1,100*b/n2],
      "descriptive_rates_if_resection_set_used_pct":[100*a/m1,100*b/m2],
      "displayed_ITT_risk_difference_pp":100*(b/n2-a/n1),"total_randomized_minus_resection_n":12,
      "tumour_pathology_ypT0_to_primary_pcr":[g["ypT0"],g["nodal_positives_among_ypT0"],a+b]}
    return o

if __name__ == "__main__":
    root=Path(__file__).resolve().parent
    print(json.dumps(compute(json.loads((root/"source-values.json").read_text(encoding="utf-8"))),ensure_ascii=False,indent=2,sort_keys=True))
