#!/usr/bin/env python3
"""Recompute the public aggregate CA19-9 audit using only the standard library."""
from fractions import Fraction as F
from itertools import product
from math import erfc, sqrt
from pathlib import Path
import json
import sys


def v(x):
    return round(float(x),12)


def p(k,n):
    return v(100*F(k,n))


def around(text):
    digs=len(text.partition(".")[2])
    x=F(text)/100
    w=F(1,2*100*10**digs)
    return x-w,x+w


def match_frac(k,n,text):
    a,b=around(text)
    return a<=F(k,n)<b


def count_matches(n,text):
    return [k for k in range(n+1) if match_frac(k,n,text)]


def discr(p1,n1,tp,tn):
    fp=n1-tn
    fn=p1-tp
    return {"TP_FP_FN_TN":[tp,fp,fn,tn],
            "sens_pct":p(tp,p1),"spec_pct":p(tn,n1),"accuracy_pct":p(tp+tn,p1+n1),
            "ppv_pct":p(tp,tp+fp),"npv_pct":p(tn,tn+fn)}


def pct_range(f,*inputs):
    vals=[f(*a) for a in product(*(around(x) for x in inputs))]
    return [v(100*min(vals)),v(100*max(vals))]


def prevalence_from_met(x):
    s,c=x["sens"],x["spec"]
    prev={"from_accuracy_outer_bounds_pct":pct_range(lambda s,c,a:(c-a)/(c-s),s,c,x["accuracy"])}
    if "ppv" in x:
        prev["from_ppv_outer_bounds_pct"]=pct_range(lambda s,c,q:q*(1-c)/(q*(1-c)+(1-q)*s),s,c,x["ppv"])
        prev["from_npv_outer_bounds_pct"]=pct_range(lambda s,c,q:(1-q)*c/((1-q)*c+q*(1-s)),s,c,x["npv"])
    return prev


def liu(z):
    n,m=z["main_malignant_benign_n"]
    rows={}
    for name,x in z["diagnostic_percent"].items():
        tp=count_matches(n,x["sens"])
        tn=count_matches(m,x["spec"])
        a=around(x["sens"])
        b=around(x["spec"])
        lo=100*(a[0]*n+b[0]*m)/(n+m)
        hi=100*(a[1]*n+b[1]*m)/(n+m)
        q=around(x["accuracy"])
        assert hi < 100*q[0] or lo > 100*q[1]
        rows[name]={"TP_candidates_TN_candidates":[tp,tn],
                    "table_metrics_when_integer_margins_identified":[discr(n,m,t,c) for t in tp for c in tn],
                    "whole_cohort_accuracy_pct_outer_ranges":[v(lo),v(hi)],
                    "disease_prevalence_constraints":prevalence_from_met(x)}
    h=z["diagnostic_percent"]["ratio_cut_0_88"]
    lam=[F(h["sens"])/100,F(h["spec"])/100]
    like=[v(lam[0]/(1-lam[1])),v((1-lam[0])/lam[1])]
    benign_rat_n=z["ratio_benign"][0]
    assert 100*F(benign_rat_n,m) < 100*around(z["ratio_specificity_at_threshold_0_88"])[0]
    nums=z["ca19_benign_bins"]
    vden=[[i for i in range(k, n+m+1) if match_frac(k,i,y)]
          for k,y in zip(nums,z["ca19_benign_percent_printed"])]
    assert vden==[[162],[142],[142],[142],[142]]
    return {"reported_bins_tbil_malignant_benign":[n,m,sum(z["tbil_malignant"]),sum(z["tbil_benign"])],
            "reported_bins_ratio_malignant_benign":[n,m,sum(z["ratio_malignant"]),sum(z["ratio_benign"])],
            "printed_ca19_benign_percent_denominator_candidates":vden,
            "ordinary_ca19_benign_percent_with_n166":[p(q,m) for q in nums],
            "ca19_benign_any_elevation_fraction_using_published_counts":[sum(nums[1:]),m,p(sum(nums[1:]),m)],
            "ratio_specificity_empirical_upper_bound_using_published_lt1_group_pct":p(benign_rat_n,m),
            "ratio_LR_from_printed_Sens_Spec":like, "rows":rows}


def wen(w):
    n,m=w["malignant_benign_n"]
    a,b=w["cut37_malignant_benign_high"]
    c,d=w["ratio_malignant_benign_high"]
    s, q=w["cut411_printed_sens_spec_percent"]
    tns=count_matches(m,q)
    poss=[(k,j) for j in range(1,m+1) for k in range(j+1) if match_frac(k,j,q)]
    return {"cut37":discr(n,m,a,m-b),"ratio":discr(n,m,c,m-d),
            "cut411_possible_TP_at_n38":count_matches(n,s),
            "cut411_possible_TN_at_n38":tns,
            "cut411_specificity_candidates_if_n_at_most38":poss,
            "cut411_adjacent_TN_32_and_33_pct":[p(32,38),p(33,38)]}


def rank_auc(a,b):
    votes=sum(F(1) if x>y else F(1,2) if x==y else F(0) for x in a for y in b)
    return votes/(len(a)*len(b))


def zhao(z):
    a,b=map(F,z["printed_malignant_slope_and_intercept"])
    assert a>0
    # Pure ordinal positive control: common affine map preserves losses, wins and ties.
    toy_a,toy_b=[0,2,3,5],[0,1,3,4]
    au=rank_auc(toy_a,toy_b)
    af=rank_auc([a*x+b for x in toy_a],[a*x+b for x in toy_b])
    assert au==af
    raw,_,correct=map(F,z["auc_before_after_and_corrected"])
    a_high=raw+F(1,2000)
    c_low=correct-F(1,2000)
    assert a_high < c_low
    candidate=F("0.6322")
    _,pos,neg=z["n_all_malignant_benign"]
    se_null=sqrt((pos+neg+1)/(12*pos*neg))
    rank_p=[v(erfc(abs(float(F(x)-F(1,2)))/se_null/sqrt(2))) for x in z["auc_before_after_and_corrected"]]
    return {"asymptotic_rank_test_p_using_published_margins_no_ties":rank_p,
            "synthetic_rank_positive_control_same_AUC":[v(au),v(af)],
            "AUC_correction_minus_pre":v(correct-raw),
            "AUC_gap_infimum_at_published_precision":v(c_low-a_high),
            "published_rounded_formula_arithmetic_x1000_and_inverse_y1000":[v(a*1000+b),v((1000-b)/a)],
            "one_unrounded_slope_arithmetic_positive_control":[v(candidate),v(candidate*1000+b),v((1000-b)/candidate)]}


def main():
    loc=sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name("aggregate-inputs.json")
    x=json.load(sys.stdin) if loc=="-" else json.loads(Path(loc).read_text(encoding="utf-8"))
    y={"liu_2018":liu(x["liu_2018"]),"wen_2014":wen(x["wen_2014"]),"zhao_2021":zhao(x["zhao_2021"])}
    print(json.dumps(y,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))


if __name__=="__main__":
    main()
