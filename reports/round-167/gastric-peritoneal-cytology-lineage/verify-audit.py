#!/usr/bin/env python3
"""Audit clinical aggregate publication text with Python standard library; offline."""
from fractions import Fraction as F
from pathlib import Path
import json
import sys


def val(x):
    return round(float(x),12)


def pct(a,b):
    return val(100*F(a,b))


def frac(a,b):
    return F(a,b)


def nominal_X2(a,b,c,d):
    return frac((a+b+c+d)*(a*d-b*c)**2,(a+b)*(c+d)*(a+c)*(b+d))


def table_row(row, cols, total):
    tn,fp=row["negative"]
    fn,tp=row["positive"]
    assert (tn+fp,fn+tp)==tuple(cols) and tn+fp+fn+tp==total
    x=nominal_X2(tp,fp,fn,tn)
    sig=F(row["reported_chi_square"])
    delta=abs(x-sig)
    return {"TP_FP_FN_TN":[tp,fp,fn,tn],"marker_positive_total":tp+fp,
            "sens_count":[tp,tp+fn],"spec_count":[tn,tn+fp],"ppv_count":[tp,tp+fp],
            "accuracy_count":[tp+tn,total],
            "sensitivity_pct":pct(tp,tp+fn),"specificity_pct":pct(tn,tn+fp),
            "ppv_pct":pct(tp,tp+fp),"npv_pct":pct(tn,tn+fn),
            "accuracy_pct":pct(tp+tn,total),
            "ordinary_pearson_chi_square":val(x),"chi_square_within_half_last_print_unit":delta<F(1,2000)}


def print_hypothesis(row,matrix):
    tp1,pos=row["named_sensitivity"]
    tn1,neg=row["named_specificity"]
    tp,fp,fn,tn=matrix["TP_FP_FN_TN"]
    assert [tp1,pos]==[tp,tp+fn]
    assert row["named_accuracy"]==[tp,tp+fp]
    assert row["named_specificity"]!=[tn,tn+fp]
    stated_as_accuracy=frac(*row["named_accuracy"])
    sensitivity=frac(*row["named_sensitivity"])
    specificity=frac(*row["named_specificity"])
    old_acc=frac(tp1+tn1,pos+neg)
    assert stated_as_accuracy < min(sensitivity,specificity)
    return {"reported_accuracy_is_exact_tab1_ppv":True,
            "reported_sensitivity_is_exact_tab1_sensitivity":True,
            "reported_specificity_matches_tab1":False,
            "accuracy_forced_by_same_patient_interpretation_of_reported_sens_and_spec_pct":val(100*old_acc),
            "forced_same_patient_accuracy_count":[tp1+tn1,pos+neg],
            "printed_accuracy_minus_table1_accuracy_pp":val(100*(stated_as_accuracy-frac(*matrix["accuracy_count"]))),
            "reported_accuracy_below_both_reported_sensitivity_and_specificity":True,
            "column_groups_forced_by_printed_sens_spec":[pos,neg]}


def hu(h,s):
    t={name:table_row(g,h["table1_cytology_negative_positive"],h["n_gc"]) for name,g in h["table1_collated_by_cytology_U_M"].items()}
    m_l=t["peritoneal_lavage"]["marker_positive_total"]
    m_s=t["serum"]["marker_positive_total"]
    assert [m_s,m_l]==h["abstract_marker_positive_lavage_then_serum"]
    assert s["table1_hu_marker_positive_n"]==[m_l,h["n_gc"]]
    pr=h["results_text_printed"]["peritoneal_lavage"]
    assert list(pr.values())==s["table1_hu_accuracy_sens_spec"]
    literal=h["results_literal_cytology_positive_among_marker_positive_lavage"]
    assert literal[1]==m_l
    return {"tab1":t,"text_diagnostic_label_comparison":{
         k:print_hypothesis(v,t[k]) for k,v in h["results_text_printed"].items()},
         "table1_marker_positive_lavage_then_serum":[m_l,m_s],
         "abstract_marker_positive_lavage_then_serum":h["abstract_marker_positive_lavage_then_serum"],
         "difference_in_literal_lavage_marker_and_cytology_overlap_vs_tab1":literal[0]-t["peritoneal_lavage"]["TP_FP_FN_TN"][0],
         "table1_lower_bound_cytology_positive_with_reported_M0":max(0,h["table1_cytology_negative_positive"][1]-h["table1_m_stage_0_1"][1])}


def compare_profiles(g):
    x=g["hu_clinical_margins"]
    def match(y):
        assert set(x)==set(y)
        assert set(sum(g) for g in y.values())=={92}
        same=sorted(k for k in x if x[k]==y[k])
        return {"same_n_fields":len(same),"fields_checked":len(x),
                "differing_aggregate_pairs":{k:[x[k],y[k]] for k in sorted(x) if x[k]!=y[k]}}
    return {"yu_wjcd_timp3":match(g["yu_2012_wjcd_timp3_clinical_margins"]),
            "yu_cdh1":match(g["yu_2012_cdh1_clinical_margins"])}


def controls(c):
    x=c["plastic"]; n=x["n_enrolled"]
    a,b,k=x["actionable_pet"],x["actionable_staging"],x["both_actionable"]
    return {"plastic_any_actionable_n_pct":[a+b-k,pct(a+b-k,n)],
            "plastic_all_enrolled_pct_for_pet_staging_and_both":[pct(i,n) for i in (a,b,k)],
            "plastic_fraction_among_staging_examinees":[b,x["n_received_staging"],pct(b,x["n_received_staging"])],
            "guangdong_cytology_positive_among_confirmed_peritoneal_cases_pct":pct(*c["guangdong_confirmed_peritoneal_cases_cytology_positive"]),
            "verified_planned_n_for_separate_chinese_registration_article":c["chinese_multicenter_protocol_planned_n"]}


def main():
    loc=sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name("aggregate-inputs.json")
    d=json.load(sys.stdin) if loc=="-" else json.loads(Path(loc).read_text(encoding="utf-8"))
    out={"hu_2021_and_shanghai_inheritance":hu(d["hu_2021"],d["domestic_review"]),
         "zhejiang_profile":compare_profiles(d["zhejiang_aggregate_names"]),
         "positive_controls":controls(d["staging_positive_controls"])}
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))


if __name__=="__main__":
    main()
