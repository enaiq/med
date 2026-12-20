#!/usr/bin/env python3
"""Recalculate published group totals, operating points and exact paired-test bounds."""
import json
from datetime import date
from fractions import Fraction as F
from math import comb, erfc, floor, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
X = json.loads((ROOT / "aggregate-inputs.json").read_text(encoding="utf-8"))

def n_grid(value,n):
    eps=F(1,2*10**len(value.partition(".")[2]))
    return [k for k in range(n+1) if F(value)-eps <= F(100*k,n) < F(value)+eps]

def unique(value,n):
    k,=n_grid(value,n)
    return k

def pct(k,n):
    return round(float(F(100*k,n)),8)

def half_up(x,places):
    s=10**places
    return F(floor(x*s+F(1,2)),s)

def rate_dec(k,n,places):
    return float(half_up(F(100*k,n),places))

def matrix(tp,fn,tn,fp):
    return {"tp":tp,"fn":fn,"tn":tn,"fp":fp,"n":tp+fn+tn+fp,
            "sensitivity_pct":pct(tp,tp+fn),"specificity_pct":pct(tn,tn+fp),
            "ppv_pct":pct(tp,tp+fp),"npv_pct":pct(tn,tn+fn)}

def wilson(k,n):
    p=k/n; z=1.959963984540054; den=1+z*z/n
    c=(p+z*z/(2*n))/den
    w=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return [round(100*(c-w),8),round(100*(c+w),8)]

def pearson(a,b,c,d):
    t=(a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return t,erfc(sqrt(t/2))

def exact_pair(b,c):
    size=b+c
    if not size:
        return F(1)
    return min(F(1),F(2*sum(comb(size,i) for i in range(min(b,c)+1)),2**size))

def pair_bounds(n_ocs,a,n_comparator,b):
    out=[]
    for r in range(n_ocs-n_comparator+1):
        ap=a-r
        if not 0<=ap<=n_comparator or n_ocs-n_comparator-r>n_ocs-a:
            continue
        tests=[exact_pair(ap-j,b-j)
               for j in range(max(0,ap+b-n_comparator),min(ap,b)+1)]
        assert all(tests)
        out.append({"ocs_positives_in_common":ap,
                    "distinct_compatible_tables":len(tests),
                    "exact_two_sided_p_range":[float(min(tests)),float(max(tests))],
                    "compatible_tables_p_below_0_05":sum(p<F("0.05") for p in tests)})
    return {"by_ocs_positive_count":out,
            "overall_p_range":[min(v["exact_two_sided_p_range"][0] for v in out),
                               max(v["exact_two_sided_p_range"][1] for v in out)]}

def double_round(k,n,printed):
    return {"count":k,"denominator":n,"printed_pct":float(printed),
            "exact_pct":pct(k,n),"nearest_single_pct":rate_dec(k,n,1),
            "earlier_two_then_one_decimal_pct":float(half_up(half_up(F(100*k,n),2),1)),
            "printed_candidates_single_round":n_grid(printed,n)}

r=X["clinical_device_review"]
p=X["published_2025"]
f=p["figure_1"]
s=p["table_3_combined"]
o=X["cn_consensus_2025"]
g=X["cn_book_2024"]
assert r["all"]==r["eoc"]+r["other"]==g["all"]==o["claimed_all_prospective"]
assert sum(f["prospective_centers"])==f["eligible_prospective"]
assert f["eligible_prospective"]-sum(f["excluded_prospective"].values())==f["included_prospective"]["all"]
assert f["biobank_initial"]-f["excluded_biobank"]==f["included_biobank"]["all"]
fp0,fb0=f["included_prospective"],f["included_biobank"]
assert fp0["eoc"]+fb0["eoc"]==f["merged_box_eoc"]==r["eoc"]
assert fp0["benign"]+fb0["benign"]==f["merged_box_benign"]
fullpaper=f["merged_box_eoc"]+f["merged_box_benign"]
assert fullpaper==fp0["all"]+fb0["all"]
assert f["merged_box_eoc"]==sum(p["final_eoc_by_stage"].values())
rt=unique(r["sensitivity"],r["eoc"])
rn=unique(r["specificity"],r["other"])
pt=unique(s["sensitivity"],f["merged_box_eoc"])
pn=unique(s["specificity"],f["merged_box_benign"])
reg=matrix(rt,r["eoc"]-rt,rn,r["other"]-rn)
pub=matrix(pt,f["merged_box_eoc"]-pt,pn,f["merged_box_benign"]-pn)
assert (rt,rn,pt,pn)==(318,953,318,767)
assert pub["ppv_pct"]==pct(318,401) and pub["npv_pct"]==pct(767,782)
assert [rate_dec(pt,pt+pub["fp"],1),rate_dec(pn,pn+pub["fn"],1)]==[float(s["ppv"]),float(s["npv"])]
assert [s[k] for k in ("sensitivity","specificity","npv")]==[o[k] for k in ("sensitivity_overall","specificity_overall","npv_overall")]
assert r["specificity"]==g["specificity_overall"] and s["specificity"]==g["specificity_benign_subgroup"]
conditional_other_n=r["other"]-f["merged_box_benign"]
conditional_other_tn=rn-pn
conditional_other_fp=reg["fp"]-pub["fp"]
assert conditional_other_n==conditional_other_tn+conditional_other_fp

comp=p["t3_early_states"]
stage_i_t=unique(comp["stage_i"]["sensitivity"],comp["stage_i"]["eoc"])
stage_i_plus_ii_t=unique(comp["early_total"]["sensitivity"],comp["early_total"]["eoc"])
stage_ii_t=stage_i_plus_ii_t-stage_i_t
assert stage_ii_t==58 and unique(comp["stage_ii"]["ppv"],stage_ii_t+pub["fp"])==stage_ii_t
e=p["added_early_stage"]
assert e["prospective_early"]+e["from_methods_early"]==e["combined_early_table_3"]==comp["early_total"]["eoc"]
assert e["from_methods_early"]+e["from_methods_late"]==fb0["eoc"]

t=p["table_2_prospective"]
tu,tc=t["ocs_all"],t["ca125_all"]
a0=unique(tu["sensitivity"],tu["eoc"]); b0=unique(tc["sensitivity"],tc["eoc"])
ocstn,=[k for k in range(tu["benign"]+1)
        if a0 in n_grid(tu["ppv"],a0+tu["benign"]-k)]
ai=unique(t["ocs_stage_i"]["sensitivity"],t["ocs_stage_i"]["eoc"])
bi=unique(t["ca125_stage_i"]["sensitivity"],t["ca125_stage_i"]["eoc"])
bii=unique(t["ca125_stage_ii"]["sensitivity"],t["ca125_stage_ii"]["eoc"])
rounding={"prospective_OCS_specificity":double_round(ocstn,tu["benign"],tu["specificity"]),
 "prospective_OCS_npv":double_round(ocstn,ocstn+tu["eoc"]-a0,tu["npv"]),
 "prospective_CA125_early_stage_sensitivity":double_round(bi+bii,t["ca125_stages_i_ii"]["eoc"],
                                             t["ca125_stages_i_ii"]["sensitivity_printed"]),
 "combined_OCS_stage_ii_sensitivity":double_round(stage_ii_t,comp["stage_ii"]["eoc"],comp["stage_ii"]["sensitivity_printed"])}
assert all(v["earlier_two_then_one_decimal_pct"]==v["printed_pct"] for v in rounding.values())
assert all(v["nearest_single_pct"]!=v["printed_pct"] for v in rounding.values())
assert rounding["combined_OCS_stage_ii_sensitivity"]["nearest_single_pct"]==float(o["sensitivity_stage_ii"])
assert rounding["prospective_OCS_specificity"]["printed_candidates_single_round"]==[]
assert rounding["prospective_CA125_early_stage_sensitivity"]["printed_candidates_single_round"]==[]
assert rounding["combined_OCS_stage_ii_sensitivity"]["printed_candidates_single_round"]==[]

tests={}
for key,n0,a,n,b,printed in [
    ("all_eoc",tu["eoc"],a0,tc["eoc"],b0,p["results_comparison_p"]["overall_pearson"]),
    ("stage_i",t["ocs_stage_i"]["eoc"],ai,t["ca125_stage_i"]["eoc"],bi,p["results_comparison_p"]["stage_i_pearson"])]:
    stat, pv=pearson(a,n0-a,b,n-b)
    tests[key]={"pearson_chi_square_no_continuity":stat,
               "pearson_p_unrounded":pv,"pearson_p_printed":float(printed),
               "pearson_p_nearest_3d":round(pv,3),"pearson_p_truncated_3d":floor(1000*pv)/1000,
               "published_ocs_counts":[a,n0],"published_ca125_counts":[b,n],
               "paired_test_if_same_patients_subset":pair_bounds(n0,a,n,b)}
    assert tests[key]["pearson_p_truncated_3d"]==float(printed)

v=X["registry"]
days=lambda a,b:(date.fromisoformat(a)-date.fromisoformat(b)).days
out={
 "confirmed_citation_fields": {
  "c2025_total_label_used_with_subgroup_rate":True,
  "book_and_device_overall_specificity_pct":float(g["specificity_overall"]),
  "consensus_and_paper_benign_comparison_specificity_pct":float(s["specificity"]),
  "printed_specificity_delta_percentage_points":float(F(s["specificity"])-F(g["specificity_overall"])),
  "exact_specificity_delta_percentage_points":round(float(100*(F(pn,f["merged_box_benign"])-F(rn,r["other"]))),8),
  "exact_ppv_delta_percentage_points":round(pub["ppv_pct"]-reg["ppv_pct"],8),
  "device_review_matrix":reg,"paper_table3_matrix":pub,
  "device_wilson95_pct":{"sensitivity":wilson(rt,r["eoc"]),"specificity":wilson(rn,r["other"])},
  "conditional_extra_controls_if_paper_nested_same_labels_and_threshold":{
   "negative_n":conditional_other_n,"tn":conditional_other_tn,"fp":conditional_other_fp,
   "specificity_pct":pct(conditional_other_tn,conditional_other_n),
   "false_positive_pct":pct(conditional_other_fp,conditional_other_n)}
 },
 "paper_reported_flow":{
  "prospectively_assessed":f["eligible_prospective"],"all_excluded_prospective":sum(f["excluded_prospective"].values()),
  "prospectively_analyzed":fp0["all"],"biobank_analyzed":fb0["all"],
  "combined_by_sources_and_by_diagnosis":fullpaper,"fig1_merged_box_printed_n":f["merged_box_printed_n"],
  "fig1_difference":fullpaper-f["merged_box_printed_n"],
  "combined_early_stage_n_from_methods":e["prospective_early"]+e["from_methods_early"],
  "combined_early_stage_n_if_using_results_prose":e["prospective_early"]+e["from_results_prose_early"],
  "total_records_eligible_if_adding_reported_flows":f["eligible_prospective"]+f["biobank_initial"]},
 "registration":{
  "actual_n":v["actual_enrollment_n"],"type":v["study_type"],
  "study_completion":v["study_completion"],"first_publication":v["first_post"],
  "days_first_submission_after_completion":days(v["first_submit"],v["study_completion"]),
  "days_first_publication_after_completion":days(v["first_post"],v["study_completion"]),
  "difference_vs_sum_of_two_paper_source_flows":v["actual_enrollment_n"]-f["eligible_prospective"]-f["biobank_initial"]},
 "rounding_controls":rounding,"published_and_pairwise_sensitivity_tests":tests
}
assert tests["all_eoc"]["paired_test_if_same_patients_subset"]["overall_p_range"][1]>0.05
assert tests["stage_i"]["paired_test_if_same_patients_subset"]["overall_p_range"][1]<0.05
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
