#!/usr/bin/env python3
"""Case-free reproduction from public aggregate article tables and text."""
from fractions import Fraction as F
import json
from math import comb
import pathlib
import sys


def rounding(s):
    s=str(s)
    u=F(1,2*10**len(s.partition(".")[2]))
    v=F(s)
    return [v-u,v+u]


def in_window(number,v):
    a,b=rounding(v)
    return a<=number<b


def effects(treated,control):
    treated,control=F(treated),F(control)
    return {"absolute_pp":treated-control,"relative_pct":100*(treated/control-1)}


def effect_grid_from_rounded(treated,control):
    a,b=rounding(treated),rounding(control)
    return {"absolute_pp_open_bounds":[a[0]-b[1],a[1]-b[0]],
            "relative_pct_open_bounds":[100*(a[0]/b[1]-1),100*(a[1]/b[0]-1)]}


def v_vision(d):
    out={}
    for key,(t,c) in d["printed_arm_percent"].items():
        core=effects(t,c)
        pub=d["risk_difference_pp"][key]
        p1=d["platform_section_1_claim_direction_and_magnitude_pct"][key]
        p3=d["platform_section_3_claim_direction_and_magnitude_pct"][key]
        ci=d["difference_95ci_pp"][key]
        b=effect_grid_from_rounded(t,c)
        q=p1[0]*p1[1]
        assert F(str(pub))==core["absolute_pp"]
        out[key]={"published_risk_difference_pp_and_CI95":[pub,ci],
               "platform_section_1_implied_signed_percent":q,
               "platform_section_3_number_as_signed_value":p3[0]*p3[1],
               "same_section_3_numeric_as_published_risk_difference":F(str(p3[0]*p3[1]))==F(str(pub)),
               "relative_from_published_arm_rates_pct":core["relative_pct"],
               "absolute_if_in_pp_compatible_with_published_diff_rounding":in_window(core["absolute_pp"],q),
               "absolute_if_in_pp_within_reported_95CI":ci[0]<=q<=ci[1],
               "relative_if_in_pct_compatible_with_any_rate_print_rounding":
                    b["relative_pct_open_bounds"][0] < q < b["relative_pct_open_bounds"][1],
               **b}
    return out


def p_precision(d):
    assert d["MRI_non_suspicious_n"]+d["MRI_positive_n"]+d["MRI_assessment_not_completed_n"]==d["n_MRI_strategy"]
    assert sum(d["published_positive_MRI_grade_n"])==d["MRI_positive_n"]
    out=[]
    for grade,n,r,cs in zip(d["grade_order"],d["published_positive_MRI_grade_n"],
                      d["diagnostics_review_labeled_csPCa_detection_rate_percent"],d["published_csPCa_within_grade_percent"]):
        p=F(100*n,d["MRI_positive_n"])
        out.append({"PI_RADS_category":grade,"MRI_positive_by_grade_n":n,
                    "MRI_positive_composition_pct":p,"review_rate_pct":r,
                    "review_reproduces_MRI_positive_composition":in_window(p,r),
                    "NEJM_csPCa_detection_within_grade_pct":cs,
                    "review_minus_NEJM_csPCa_detection_pp":r-cs})
    return out


def rates(row):
    tp,fn,fp,tn=row
    return {"sensitivity":F(100*tp,tp+fn),"specificity":F(100*tn,tn+fp),
            "PPV":F(100*tp,tp+fp),"NPV":F(100*tn,tn+fn)}


def p_promis(p,c):
    for k in ["MRI_aggregate","TRUS_aggregate"]:
        tp,fn,fp,tn=p[k]
        assert tp+fn==p["primary_TPM_positive_n"] and tp+fn+fp+tn==p["same_people_all_tests"]
    mp=rates(p["MRI_aggregate"])
    rt=rates(p["TRUS_aggregate"])
    k,n=c["precision_control_arm_reference_published_csPCa_count_and_n"]
    _,_,fp,tn=p["TRUS_aggregate"]
    rounded_negatives=[k for k in range(fp+tn+1) if in_window(F(100*k,fp+tn),p["formal_Chinese_review_TRUS_specificity_percent"])]
    return {
        "TRUS_true_negatives_matching_printed_Chinese_spec_on_same_reference":rounded_negatives,
        "MRI_rates_pct":mp,"TRUS_rates_pct":rt,
        "specificity_matches_primary_article_integer":in_window(rt["specificity"],p["primary_article_TRUS_specificity_percent"]),
        "specificity_matches_Chinese_review_integer":in_window(rt["specificity"],p["formal_Chinese_review_TRUS_specificity_percent"]),
        "PMC_peer_review_count_40_matches_PROMIS_reference_prevalence":in_window(F(100*p["primary_TPM_positive_n"],p["same_people_all_tests"]),
                            p["Diagnostics_review_quoted_rates_as_PROMIS_MRI_TB_vs_standard"][0]),
        "reference_csPCa_prevalence_pct":F(100*p["primary_TPM_positive_n"],p["same_people_all_tests"]),
        "contemporaneous_PRECISION_control_arm_pct":F(100*k,n),
        "review_26_matches_PRECISION_control_arm":in_window(F(100*k,n),p["Diagnostics_review_quoted_rates_as_PROMIS_MRI_TB_vs_standard"][1]),
        "reference_positive_among_MRI_negative_pct":F(100*p["MRI_aggregate"][1],p["MRI_aggregate"][1]+p["MRI_aggregate"][3])
    }


def fisher_two_sided_from_group_margins(x,n,y,m):
    k=x+y
    nn=n+m
    target=comb(k,x)*comb(nn-k,n-x)
    ws=[comb(k,z)*comb(nn-k,n-z) for z in range(max(0,n-(nn-k)),min(n,k)+1)]
    return F(sum(w for w in ws if w<=target),comb(nn,n))


def s_sextant(d):
    values=[d["table2_grade_1"],d["table2_grade_2"],d["table2_grade_3_4_5"]]
    tab=[]
    for name,(overall,l,h) in zip(["grade1","grade2","grade3_to_5"],values):
        tab.append({"name":name,"printed":overall,"sum_randomized_arms":l+h,
                    "printed_minus_arm_sum":overall-l-h,
                    "printed_overall_pct":F(100*overall,d["column_n"][0]),
                    "arm_sum_overall_pct":F(100*(l+h),d["column_n"][0])})
    arm_n=d["column_n"][1:]
    two=d["results_grade_2_or_higher_yes"]
    assert two==values[1][1:] and all(v==0 for v in values[2])
    for idx in range(2):
        assert sum(row[idx+1] for row in values)==d["results_any_complication_yes"][idx]
    assert all(x+sum(row[i] for row in values)==d["column_n"][i] for i,x in enumerate(d["table2_no_adverse_event"]))
    pb=d["n_post_abdominal_or_pelvic_pain"]
    pn=d["n_post_symptom_assessed"]
    tx,co=F(100*pb[1],pn[1]),F(100*pb[0],pn[0])
    ax,ac=F(100*d["results_any_complication_yes"][1],arm_n[1]),F(100*d["results_any_complication_yes"][0],arm_n[0])
    m1,m2=d["procedure_pain_median_VAS_TB_12SB_then_6SB"]
    for key in ["table2_csPCa_yes","table2_ciPCa_yes","table2_high_grade_yes"]:
        a,b,c=d[key]
        assert a==b+c
    return {"no_adverse_event_published_overall_and_arms":d["table2_no_adverse_event"],
       "same_total_no_adverse_from_arms":d["table2_no_adverse_event"][0]==sum(d["table2_no_adverse_event"][1:]),
       "published_lower_95CI_exceeds_noninferiority_margin":d["reported_primary_RD_CI95_pp"][1]>d["prespecified_noninferiority_margin_pp"],
       "adverse_grade_rows":tab,
       "sum_any_grade_printed_overall":sum(row[0] for row in values),
       "sum_any_grade_from_arms":sum(d["results_any_complication_yes"]),
       "overall_rate_grade2_if_arm_counts_are_authoritative_pct":F(100*sum(two),d["column_n"][0]),
       "grade_2_or_higher_Fisher_two_sided":fisher_two_sided_from_group_margins(two[0],arm_n[0],two[1],arm_n[1]),
       "post_biopsy_pelvic_pain_risk_pct_short_extended":[tx,co],"post_biopsy_pelvic_pain_risk_difference":effects(tx,co),
       "any_adverse_risk_difference":effects(ax,ac),
       "within_procedure_median_VAS_short_extended":[m2,m1],
       "within_procedure_relative_median_shift_pct":100*(F(m2)/F(m1)-1),
       "main_detection_crude_effect":effects(F(100*d["table2_csPCa_yes"][2],arm_n[1]),F(100*d["table2_csPCa_yes"][1],arm_n[0])),
       }


def stable(x):
    if isinstance(x,F):
        return float(format(float(x),".13g"))
    if isinstance(x,float):
        return float(format(x,".13g"))
    if isinstance(x,dict):
        return {k:stable(v) for k,v in x.items()}
    if isinstance(x,list):
        return [stable(v) for v in x]
    return x


def main():
    ds=json.load(sys.stdin) if "--stdin" in sys.argv else json.loads(pathlib.Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    v=v_vision(ds["VISION"])
    p=p_precision(ds["PRECISION_grade_transposition"])
    a=p_promis(ds["PROMIS_transfer"],ds["PRECISION_grade_transposition"])
    s=s_sextant(ds["SEXTANT_PRO"])
    assert all(j["same_section_3_numeric_as_published_risk_difference"] and not j["relative_if_in_pct_compatible_with_any_rate_print_rounding"] and not j["absolute_if_in_pp_within_reported_95CI"] for j in v.values())
    assert all(j["review_reproduces_MRI_positive_composition"] for j in p)
    assert a["specificity_matches_primary_article_integer"] and not a["specificity_matches_Chinese_review_integer"]
    assert s["sum_any_grade_printed_overall"]==s["sum_any_grade_from_arms"]==346
    print(json.dumps(stable({"VISION":v,"PRECISION_grade":p,"PROMIS":a,"SEXTANT_PRO":s}),ensure_ascii=False,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
