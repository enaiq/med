#!/usr/bin/env python3
"""Offline replay of the public ALS AFQ/SVM aggregate audit (Python standard library)."""
from fractions import Fraction as F
from itertools import product
from math import asin, pi, sin
import json

# Xu et al., 10.12015/issn.1674-8034.2023.09.008, §§1.5–2.4 / Tables 1–2.
# Table 2: accuracy, sensitivity, specificity (percent); AUC (unit interval).
ROWS = {
    "FA": ("72.33", "66.00", "78.44", ".81"),
    "MD": ("57.00", "53.66", "61.33", ".68"),
    "AD": ("75.33", "72.67", "89.81", ".88"),
    "RD": ("62.00", "51.33", "72.66", ".76"),
    "ALL": ("81.00", "72.67", "88.66", ".90"),
}
# Inclusive node intervals transcribed from §2.2; tract names disambiguate side.
NODES = {
    "FA": {"L-CST": [(1,6), (14,19), (28,60)]},
    "MD": {"L-CST": [(68,96)], "R-CST": [(14,28), (62,95)]},
    "AD": {"L-CST": [(38,52)], "L-IFOF": [(79,82)], "R-SLF": [(80,100)]},
    "RD": {"L-CST": [(29,61), (68,75)], "R-CST": [(13,33), (63,74), (88,92)]},
}
METHOD_NODES = {"FA":45, "MD":78, "AD":40, "RD":79}
# §2.3 compared with both language tracks of the conference proceedings.
CORR = [
    ("L-CST FA / ALSFRS-R fine-motor domain", ".386", ".046"),
    ("R-SLF AD / ALSFRS-R bulbar domain", ".422", ".028"),
    ("R-CST MD / ECAS", "-.428", ".026"),
    ("R-CST RD / ECAS", "-.416", ".031"),
]
MEETING = {
    "authors": ["朱默", "徐芮"],
    "printed_pages": [250,251],
    "conference_digest_entries": [107,108],
    "ALS_HC": [29,29],
    "accuracy_percent": 82,
    "AUC": ".88",
    "correlations_chinese_english": [[r,p] for _,r,p in CORR],
}
# Two representative five-fold schedules, and five repeated balanced 20% holdouts.
LAYOUTS = {
    "balanced_disjoint_example": [(6,6)]*4+[(5,5)],
    "nearly_balanced_disjoint_example": [(6,6)]*3+[(6,5),(5,6)],
    "repeated_balanced_holdout_example": [(6,6)]*5,
}


def out_num(f):
    return round(float(f),10)


def between(printed, numerator, denominator=1, digits=2, truncate=False):
    v=F(printed)
    f=F(numerator,denominator)
    one=F(1,10**digits)
    if truncate:
        return v<=f<v+one
    return abs(f-v)<=one/2


def fold_role_candidates(sizes, printed, truncate=False):
    size=len(sizes)
    den=60*size  # 60 is a multiple of the sizes 5 and 6.
    factors=[60//n for n in sizes]
    vals={j for j in range(den+1) if between(printed,j*100,den,truncate=truncate)}
    return [ss for ss in product(*[range(0,n+1) for n in sizes])
            if sum(k*w for k,w in zip(ss,factors)) in vals]


def notional_schedule(rows):
    counts={}
    for key,layout in LAYOUTS.items():
        m,n=zip(*layout)
        records={}
        for label,(a,s,c,auc) in rows.items():
            methods={}
            for trunc in (False,True):
                tp=fold_role_candidates(m,s,trunc)
                tn=fold_role_candidates(n,c,trunc)
                joint=0
                for x,y in product(tp,tn):
                    acc=sum(F(i+j,M+N) for i,j,M,N in zip(x,y,m,n))*F(100,len(layout))
                    joint+=between(a,acc,truncate=trunc)
                methods["truncation" if trunc else "nearest"]=[len(tp),len(tn),joint]
            records[label]=methods
        counts[key]={"positive_negative_fold_sizes":layout,
                    "counts_of_sensitivity_specificity_and_joint_grids":records,
                    "max_absolute_gap_pp_of_Acc_and_mean_Se_Sp":out_num(
                        sum(abs(F(i,i+j)-F(1,2)) for i,j in layout)*F(100,len(layout)))}
    return counts


def feature_counts():
    got={}
    for lab,bytract in NODES.items():
        got[lab]={}
        for name,span in bytract.items():
            select={i for a,b in span for i in range(a,b+1)}
            assert min(select)>=1 and max(select)<=100
            got[lab][name]=len(select)
    found={lab:sum(v.values()) for lab,v in got.items()}
    assert found==METHOD_NODES and sum(found.values())==242
    return {"inclusive_node_intervals_by_index_and_tract":NODES,
            "counts_by_tract":got, "counts_from_results":found,
            "counts_printed_in_methods":METHOD_NODES,
            "total":sum(found.values()),"fold_specific_node_maps_quoted_in_article":0}


def ratio_metrics():
    margins={}
    max_gap=F(20,11)  # Two unequal test folds, 5/6 classes, five folds, in percentage points.
    for label,(a,s,c,au) in ROWS.items():
        A,Se,Sp=map(F,(a,s,c))
        S=(Se+Sp)/2
        gap=A-S
        # Each metric can move .005 pp, so the gap can move .010 pp.
        min_gap=max(F(0),abs(gap)-F(1,100))
        margins[label]={"printed_Acc_Se_Sp_pct":[a,s,c],"printed_AUC":au,"expected_balanced_accuracy_pct":out_num(S),
                        "signed_Acc_minus_mean_Se_Sp_pp":out_num(gap),
                        "min_absolute_gap_allowing_all_roundings_pp":out_num(min_gap),
                        "closed_by_same_balanced_test_and_rounding":not min_gap,
                        "above_max_gap_even_if_5_6_near_balanced_disjoint_folds":min_gap>max_gap,
                        "above_max_gap_any_identical_fold_weights_if_each_class_has_5_or_6":min_gap>F(100,22),
                        "Sp_if_Acc_and_Se_preserved_pct":out_num(2*A-Se),
                        "Se_if_Acc_and_Sp_preserved_pct":out_num(2*A-Sp)}
    assert [k for k,v in margins.items() if v["closed_by_same_balanced_test_and_rounding"]]==["RD"]
    assert [k for k,v in margins.items() if v["above_max_gap_even_if_5_6_near_balanced_disjoint_folds"]]==["AD"]
    assert [k for k,v in margins.items() if v["above_max_gap_any_identical_fold_weights_if_each_class_has_5_or_6"]]==["AD"]
    return margins


def integrate_sin_power(end, power, n=1024):
    # Simpson quadrature; x=π/2−atan(t/√df) turns the t tail into sin(x)^(df−1).
    h=end/n
    values=(sin(j*h)**power for j in range(1,n))
    mid=sum((4 if j%2 else 2)*v for j,v in enumerate(values,1))
    return (sin(0)**power+mid+sin(end)**power)*h/3


def two_sided_p(rc,df):
    end=pi/2-asin(abs(rc))
    return integrate_sin_power(end,df-1)/integrate_sin_power(pi/2,df-1)


def changes_correlation():
    out=[]
    for endpoint,r,p in CORR:
        rr=abs(F(r))
        pp=F(p)
        dh=F(1,2000)
        ans={}
        for d in range(1,59):
            q=(two_sided_p(float(rr+dh),d), two_sided_p(float(rr-dh),d))
            possible=q[0]<=float(pp+dh) and q[1]>=float(pp-dh)
            if possible or d in (24,25):
                center=two_sided_p(float(rr),d)
                ans[d]={"P_range_from_R_rounding":list(map(out_num,q)),"P_at_printed_R":out_num(center),
                        "matches_joint_printing_ranges":possible}
        cand=[d for d,val in ans.items() if val["matches_joint_printing_ranges"]]
        assert cand==[25]
        out.append({"comparison":endpoint,"printed_r":r,"printed_two_sided_P":p,
                    "df_candidates_within_1_through_58":cand,"df_details":ans,
                    "n_implied_by_df25_under_3_full_rank_adjustments":30,
                    "max_df_if_n_le_29_and_k_eq_3":24})
    return out


def methodology_controls():
    # The two independent closed sample summaries are ordinary arithmetic checks.
    n=29
    ec_m1,ec_m2,ec_sd1,ec_sd2=82.48,99.07,24.04,11.40
    ecas=(ec_m1-ec_m2)/((ec_sd1**2+ec_sd2**2)/n)**.5
    a,b,c,d=18,11,13,16
    sx=F((a+b+c+d)*(a*d-b*c)**2,(a+b)*(c+d)*(a+c)*(b+d))
    cs=two_sided_p(.0,25)
    assert abs(cs-1)<1e-12 and abs(float(sx)-1.7323775)<1e-5
    result={"sex_Pearson_chisquare":{"aggregate_counts":[[a,b],[c,d]],"recalculated":out_num(sx),"printed":1.732},
            "ECAS_two_sample_t":{"printed_group_n":[29,29],"recalculated":out_num(ecas),"printed":-3.357},
            "synthetic_t_two_sided_zero":cs}
    x=[5,4,6,4,5]; y=[4,5,5,4,3]; size=[6,6,6,6,5]
    s=sum(F(t,n) for t,n in zip(x,size))/5
    c=sum(F(t,n) for t,n in zip(y,size))/5
    a=sum(F(p+q,2*n) for p,q,n in zip(x,y,size))/5
    assert a==(s+c)/2
    result["synthetic_equal_class_five_folds"]={"A":out_num(a),"Se":out_num(s),"Sp":out_num(c),"identity_ok":True}
    return result


def main():
    data={"scope":"Published aggregates and fixed formulas. No individual health data.",
          "article_DOI":"10.12015/issn.1674-8034.2023.09.008","article_ALS_HC":[29,29],
          "class_balance_table_2":ratio_metrics(),"five_fold_integer_examples":notional_schedule(ROWS),
          "feature_selection_result_to_method":feature_counts(),
          "partial_correlations_standard_two_sided_P":changes_correlation(),
          "comparison_of_conference_and_article":{"conference":MEETING,
             "article":{"accuracy_percent":81,"AUC":".90","ALS_HC":[29,29],
                        "correlations":[[r,p] for _,r,p in CORR]},
             "exact_correlation_numeric_fields_agree":8,
             "same_method_setup_and_institution":"Preliminary-conference and article lineage; aggregate matching"},
          "arithmetic_controls":methodology_controls()}
    print(json.dumps(data,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False))

if __name__=="__main__":
    main()
