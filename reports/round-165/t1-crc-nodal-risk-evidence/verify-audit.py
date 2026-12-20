#!/usr/bin/env python3
"""Recalculate the audit from already published aggregate numbers, offline."""
from fractions import Fraction as F
from pathlib import Path
import json
import sys


def val(x):
    return round(float(x), 12)


def pct(k, n):
    return val(100 * F(k, n))


def in_print(k, n, printed):
    """Check direct nearest rounding on the one-decimal percentage scale."""
    p = F(printed)
    return p-F(1,20) <= 100*F(k,n) < p+F(1,20)


def candidate_rows(n, printed):
    return [k for k in range(n+1) if in_print(k,n,printed)]


def grp_cells(n, pos, hi):
    tp, pred = hi
    fn, fp = pos-tp, pred-tp
    tn = n-pos-fp
    assert min(tp, fp, fn, tn) >= 0
    return {
        "TP_FP_FN_TN": [tp,fp,fn,tn],
        "accuracy_pct": pct(tp+tn,n),
        "sensitivity_pct": pct(tp,tp+fn),
        "specificity_pct": pct(tn,tn+fp),
        "positive_predictive_value_pct": pct(tp,tp+fp),
        "negative_predictive_value_pct": pct(tn,tn+fn),
        "lnm_fraction_with_low_label_pct": pct(fn,fn+tn),
        "high_label_fraction_pct": pct(tp+fp,n),
        "binary_score_auc_if_equal_to_point": val((F(tp,tp+fn)+F(tn,tn+fp))/2)
    }


def wang(w):
    n,pos = w["validation_n"],w["validation_confirmed_lnm_n"]
    assert w["training_n"]+n==w["combined_source_n"]
    v = {name:grp_cells(n,pos,row) for name,row in w["high_counts_lnm_and_all"].items()}
    base,model = v["guideline"]["TP_FP_FN_TN"],v["wang_model"]["TP_FP_FN_TN"]
    low = w["guideline_combination_public_low_counts_lnm_and_all"]
    assert v["guideline_combination"]["TP_FP_FN_TN"][2] == low[0]
    assert sum(v["guideline_combination"]["TP_FP_FN_TN"][2:4]) == low[1]
    b=w["high_counts_lnm_and_all"]["guideline"][1]
    fpd=base[1]-model[1]
    assert base[0]==model[0]
    assert in_print(model[3],model[3]+model[2],w["discussion_prediction_accurate_rate_pct_printed"])
    assert in_print(fpd,n-pos,w["discussion_reduce_oversurgery_pct_printed"])
    return {"threshold_classifiers": v,
            "printed_guideline_rate_implied_numerators_at_n231":[candidate_rows(b,x) for x in w["discussion_guideline_high_pct_printed"]],
            "guideline_high_observed_lnm_not_lnm_pct":[pct(base[0],b),pct(base[1],b)],
            "false_high_label_counts_guidelines_then_model":[base[1],model[1]],
            "false_high_rates_among_actual_nonLNM_pct":[pct(base[1],n-pos),pct(model[1],n-pos)],
            "absolute_drop_among_actual_nonLNM_percentage_points":pct(fpd,n-pos),
            "relative_drop_from_guideline_false_high_pct":pct(fpd,base[1]),
            "net_fewer_high_labels_over_original_guideline_high_pct":pct(fpd,b)}


def two_level_solutions(n,k,p0,p1):
    rows=[]
    for n0 in range(1,n):
        n1=n-n0
        for k0 in range(max(0,k-n1), min(n0,k)+1):
            k1=k-k0
            if in_print(k0,n0,p0) and in_print(k1,n1,p1):
                rows.append([[k0,n0],[k1,n1]])
    return rows


def bmc(x):
    g={}
    for name,row in x["joint_groups"].items():
        n=row["n"]
        rc=candidate_rows(n,row["residual_pct"])
        lm=candidate_rows(n,row["lnm_pct"])
        assert len(rc)==len(lm)==1
        g[name]=[rc[0],lm[0],n]
    total=list(map(sum,zip(*g.values())))
    rc,lm,n=total
    assert n==x["n"] and in_print(rc,n,x["overall_residual_pct"]) and in_print(lm,n,x["overall_lnm_pct"])
    low_n,low_lm=sum(g[k][2] for k in "AC"),sum(g[k][1] for k in "AC")
    high_n,high_lm=n-low_n,lm-low_lm
    last_k,last_n=x["all_four_risk_group_count_lnm_and_n"]
    p0,p1,p2,p3,p4=x["lnm_risk_count_pct"]
    assert in_print(last_k,last_n,p4) and (last_k,last_n)==(1,1)
    lo=two_level_solutions(low_n,low_lm,p0,p1)
    hi=two_level_solutions(high_n-last_n,high_lm-last_k,p2,p3)
    assert len(lo)==len(hi)==1
    assert x["caption_3_plus_risk_group_lnm_pct"]==p3
    upper_printed_3=(F(p3)+F(1,20))/100
    delta_min=100*(1-upper_printed_3)/n
    delta_min_high=100*(1-upper_printed_3)/high_n
    k3,n3=hi[0][1]
    assert not in_print(k3+last_k,n3+last_n,p3)
    assert delta_min>F(1,10)
    return {"joint_groups_RC_LNM_n":g,"group_sums_RC_LNM_n":total,
            "LNM_low_high_group_count_lnm_and_n":[[low_lm,low_n],[high_lm,high_n]],
            "score_groups_point_rounding_solutions_count_lnm_and_n":lo[0]+hi[0]+[[last_k,last_n]],
            "score_3_exactly_pct":pct(k3,n3),"score_3_or_4_lnm_pct":pct(k3+last_k,n3+last_n),
            "infimum_increase_percentage_points_at_n_cap_full_and_high":[val(delta_min),val(delta_min_high)],
            "RC_or_LNM_union_count_bounds_from_four_groups":[sum(max(a,b) for a,b,_ in g.values()),sum(min(a+b,num) for a,b,num in g.values())]}


def cma(x):
    a,b,c,d,n=(x[k] for k in ("only_residual","only_lnm","both","neither","n"))
    assert a+b+c+d==n
    return {"RC_or_LNM_pct":pct(a+b+c,n),"RC_pct":pct(a+c,n),
            "LNM_pct":pct(b+c,n),"both_pct":pct(c,n)}


def guideline(data):
    a,b=(data[k] for k in ("flat_pT1_shallow_to_and_including_um","listed_early_after_local_treatment_depth_from_and_including_um"))
    return {str(x):{"flat_text_near_threshold_qualifies_as_shallow":x<=a,
                   "early_local_treatment_text_lists_this_depth_feature":x>=b}
            for x in range(a-1,b+2)}


def main():
    loc=sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name("aggregate-inputs.json")
    d=json.load(sys.stdin) if loc=="-" else json.loads(Path(loc).read_text(encoding="utf-8"))
    out={"wang_2024":wang(d["wang_2024"]),"oh_2026":bmc(d["oh_2026"]),
         "cancer_hospital_2023":cma(d["cancer_hospital_2023"]),
         "zwager_2022_raw_isolated_dsi_proportion_pct":pct(*d["zwager_2022"]["isolated_dsi_lnm_observed"]),
         "china_crc_2023_edition_literal_thresholds":guideline(d["china_crc_2023_edition"])}
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))


if __name__=="__main__":
    main()
