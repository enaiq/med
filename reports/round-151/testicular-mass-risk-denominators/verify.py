#!/usr/bin/env python3
"""Reconstruct only published aggregate rates for the testicular diagnostic articles."""
from fractions import Fraction as F
from itertools import product
from math import comb, erfc, exp, sqrt
import json

# Scientific Reports Wang et al. 2026, Results: point estimates and 95% CIs.
# Metric order: Accuracy, sensitivity, specificity, PPV, NPV.
PAPER={
 "training": (209,[".871",".938",".840",".726",".968"],
             [[".818",".913"],[".880",".997"],[".780",".900"],[".631",".822"],[".937",".999"]],
             ".941"),
 "internal": (89,[".854",".903",".828",".737",".941"],
             [[".763",".920"],[".799","1.000"],[".730",".925"],[".597",".877"],[".877","1.000"]],
             ".929"),
 "external": (55,[".836",".950",".771",".704",".964"],
             [[".712",".922"],[".854","1.000"],[".632",".911"],[".531",".876"],[".896","1.000"]],
             ".906"),
}
TOTAL_BENIGN,TOTAL_MALIGNANT=116,237
TRAIN_BENIGN,TRAIN_MALIGNANT=65,144


def in_bin(x,printed):
    if not isinstance(x,F):
        x=F(str(x))
    half=F(1,2*10**len(printed.split(".")[-1])) if "." in printed else F(1,2)
    return F(printed)-half <= x < F(printed)+half


def rate_numerators(n,q):
    return [k for k in range(n+1) if in_bin(F(k,n),q)]


def cells(p,n,tp,tn):
    fn,fp=p-tp,n-tn
    # Ordered by metrics above, as "numerator, denominator" pairs.
    return [(tp+tn,p+n),(tp,p),(tn,n),(tp,tp+fp),(tn,tn+fn)]


def matrix_rows(n, point, fixed_p=None):
    candidates=[]
    for p in range(1,n):
        if fixed_p is not None and p!=fixed_p:
            continue
        for tp,tn in product(rate_numerators(p,point[1]),rate_numerators(n-p,point[2])):
            rates=cells(p,n-p,tp,tn)
            if all(d and in_bin(F(k,d),q) for (k,d),q in zip(rates,point)):
                candidates.append([p,n-p,tp,tn])
    return candidates


def r(x):
    return round(float(x),9)


def wald(k,n):
    p=k/n
    d=1.959963984540054*sqrt(p*(1-p)/n)
    return max(0.,p-d),min(1.,p+d)


def bisect(fn,target,increasing):
    a,b=0.,1.
    for _ in range(60):
        mid=(a+b)/2
        if (fn(mid)<target)==increasing:
            a=mid
        else:
            b=mid
    return (a+b)/2


def clopper(k,n):
    a=0. if not k else bisect(
        lambda p: sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(k,n+1)), .025, True)
    b=1. if k==n else bisect(
        lambda p: sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(k+1)), .025, False)
    return a,b


def rounded_interval_match(values,pair):
    return all(in_bin(v,q) for v,q in zip(values,pair))


def half_win_grid(p,n,q):
    d=2*p*n
    c=rate_numerators(d,q)
    return {"denominator":d,"compatible_numerators":c,"compatible_without_ties":[x for x in c if x%2==0]}


orientation={}
candidates_by_set=[]
for phase,(n,point,cis,auc) in PAPER.items():
    matrices=matrix_rows(n,point)
    assert len(matrices)==1
    p, neg, tp, tn = matrices[0]
    candidates_by_set.append((p,neg))
    printed=cells(p,neg,tp,tn)
    flipped=cells(neg,p,tn,tp)
    ci_records=[]
    for (k,d),ci in zip(printed,cis):
        w,cp=wald(k,d),clopper(k,d)
        ci_records.append({"print":ci,"wald_clipped":list(map(r,w)),"clopper_pearson":list(map(r,cp)),
                           "wald_matches":rounded_interval_match(w,ci),
                           "clopper_pearson_matches":rounded_interval_match(cp,ci)})
    orientation[phase]={
        "n":n,"printed_point":point,"unique_positive_negative_TP_TN":matrices[0],
        "printed_rate_fractions":printed,"printed_rate_replay":[r(F(k,d)) for k,d in printed],
        "malignant_positive_fractions_under_joint_relabeling":flipped,
        "malignant_positive_point_under_joint_relabeling":[r(F(k,d)) for k,d in flipped],
        "malignant_false_negatives_under_joint_relabeling":neg-tn,
        "sensitivity_minus_malignant_positive_sensitivity":r(F(*printed[1])-F(*flipped[1])),
        "NPV_minus_malignant_positive_NPV":r(F(*printed[4])-F(*flipped[4])),
        "confidence_intervals":ci_records,
        "AUC_point_and_empirical_half_win_grid": {"print":auc,**half_win_grid(p,neg,auc)}
    }

possible_class_mappings=[]
for labels in product("BM",repeat=3):  # Are printed positive cases Benign or Malignant?
    benign=[p if label=="B" else n for (p,n),label in zip(candidates_by_set,labels)]
    malignant=[n if label=="B" else p for (p,n),label in zip(candidates_by_set,labels)]
    if benign[0]==TRAIN_BENIGN and malignant[0]==TRAIN_MALIGNANT and sum(benign)==TOTAL_BENIGN and sum(malignant)==TOTAL_MALIGNANT:
        possible_class_mappings.append({"orientation":"".join(labels),"benign":benign,"malignant":malignant})
assert possible_class_mappings==[{"orientation":"BBB","benign":[65,31,20],"malignant":[144,58,35]}]

# Zeng et al. domestic journal abstract. Percentages converted to proportions.
zeng_n=82
zeng_acc,zeng_se,zeng_sp=".8735",".679",".966"
zeng_orientations=[]
for p,n in [(23,59),(59,23)]:
    zeng_orientations.append({"positive_negative":[p,n],"sensitivity_numerators":rate_numerators(p,zeng_se),
                              "specificity_numerators":rate_numerators(n,zeng_sp)})
zeng_compatible=[]
for p in range(1,82):
    for n in range(1,83-p):
        for tp,tn in product(rate_numerators(p,zeng_se),rate_numerators(n,zeng_sp)):
            zeng_compatible.append({"positive_negative_TP_TN":[p,n,tp,tn],"acc":r(F(tp+tn,p+n)),
                                    "all_three":in_bin(F(tp+tn,p+n),zeng_acc)})
zeng_smallest=min(n for n in range(1,400) if rate_numerators(n,zeng_acc))
assert zeng_smallest==166 and not any(row["all_three"] for row in zeng_compatible)
p,n=23,59
m0=(F(zeng_se)*p+F(zeng_sp)*n)/(p+n)
h=F(".0005")
acc_zeng_box=[r(m0-h),r(m0+h)]
assert acc_zeng_box[0]>float(zeng_acc)
zeng={
 "threshold_rates": {"se":zeng_se,"sp":zeng_sp,"accuracy":zeng_acc},
 "labels":zeng_orientations,
 "accuracy_numerators_if_82":rate_numerators(82,zeng_acc),
 "first_denominator_for_accuracy_alone":zeng_smallest,
 "first_denominator_numerators_for_accuracy_alone":rate_numerators(zeng_smallest,zeng_acc),
 "pooled_accuracy_rounding_box_given_positive_23_negative_59":acc_zeng_box,
 "up_to_82_compatible_with_sensitivity_specificity_only":zeng_compatible,
 "auc_empirical_half_win_grid":half_win_grid(23,59,".904")
}

# Wang et al. domestic journal DWI, groups 14 benign/33 malignant. Abstract rates.
wang_acc,wang_se,wang_sp=".766","1.000",".670"
dwi=[]
for p,n in [(14,33),(33,14)]:
    for tp,tn in product(rate_numerators(p,wang_se),range(n+1)):
        if in_bin(F(tp+tn,p+n),wang_acc):
            dwi.append({"positive_negative_TP_TN":[p,n,tp,tn],"true_specificity":r(F(tn,n)),
                        "one_decimal_percent_matches":in_bin(F(tn,n),wang_sp),
                        "whole_percent_67_compatible":in_bin(F(tn,n),".67")})
assert len(dwi)==2 and not any(v["one_decimal_percent_matches"] for v in dwi)
assert sum(v["whole_percent_67_compatible"] for v in dwi)==1
wang={
 "printed_threshold_rates":[wang_acc,wang_se,wang_sp],
 "matrices_matching_accuracy_and_sensitivity":dwi,
 "auc_empirical_half_win_grid":half_win_grid(14,33,".826")
}

# Song et al. AJA 2019, Table 1 two outcome columns; Table 2 point/CI/P.
# Whole-table units and counts are taken from displayed aggregates.
SONG={
 "cryptorchidism": ([[0,216,77],[1,31,1]], ["11.051","1.483","82.332",".019"]),
 "AFP": ([[0,112,37],[1,103,20]], ["1.701",".928","3.119",".086"]),
 "HCG": ([[0,63,44],[1,144,8]], ["12.571","5.596","28.243","<.001"]),
 "echo_hyper_heterogeneous_hypo": ([[0,8,18],[1,41,21],[2,197,39]], ["3.118","2.105","4.619","<.001"]),
 "flow_none_moderate_high": ([[0,18,36],[1,46,17],[2,181,25]], ["3.699","2.613","5.238","<.001"]),
}


def fit_single_logit(rows):
    # Grouped Bernoulli likelihood: each row is code, malignant count, benign count.
    a,b=0.,0.
    for _ in range(80):
        t1,t2,i11,i12,i22=0.,0.,0.,0.,0.
        for x,mal,ben in rows:
            pr=1/(1+exp(-a-b*x))
            err=mal-(mal+ben)*pr
            info=(mal+ben)*pr*(1-pr)
            t1+=err
            t2+=err*x
            i11+=info
            i12+=info*x
            i22+=info*x*x
        det=i11*i22-i12*i12
        da=(i22*t1-i12*t2)/det
        db=(i11*t2-i12*t1)/det
        a,b=a+da,b+db
        if abs(da)+abs(db)<1e-12:
            se=sqrt(i11/det)
            z=1.959963984540054
            return exp(b),exp(b-z*se),exp(b+z*se),erfc(abs(b/se)/sqrt(2))
    raise AssertionError("grouped fit did not converge")


song_v={}
for marker,(rows,printed) in SONG.items():
    fit=fit_single_logit(rows)
    assert all(in_bin(v,q) for v,q in zip(fit[:3],printed[:3]))
    assert fit[3] < .001 if printed[3]=="<.001" else in_bin(fit[3],printed[3])
    song_v[marker]={"published_HR_CI_P":printed,
                    "grouped_logistic_OR_95CI_two_sided_Wald_P":[*map(r,fit[:3]),fit[3]],
                    "score_groups_as_malignant_and_benign_counts":rows}
ben=78
mal=247
ops=325
spared=15
radical=ops-spared
radical_ben=ben-spared
song_source={
    "all_surgeries":ops,"benign":ben,"malignant":mal,"organ_preserving_all_benign":spared,"radical":radical,
    "benign_with_radical":radical_ben,"overall_benign_fraction":r(F(ben,ops)),
    "benign_fraction_among_radical":r(F(radical_ben,radical)),
    "fraction_of_all_patients_benign_and_radical":r(F(radical_ben,ops)),
    "fraction_of_benign_patients_receiving_radical":r(F(radical_ben,ben)),
    "diameter_mm_literal_check":[
        {"groups":"total","size":ops,"table1_median_literal_mm":4.5,"minimum_below_18_5_mm":(ops+1)//2,"discussion_count_below_18_5_mm":64},
        {"groups":"benign","size":ben,"table1_median_literal_mm":2.5,"minimum_below_18_5_mm":(ben+1)//2,"discussion_count_below_18_5_mm":30},
        {"groups":"malignant","size":mal,"table1_median_literal_mm":5.0,"minimum_below_18_5_mm":(mal+1)//2,"discussion_count_below_18_5_mm":64-30},
    ],
    "five_aggregate_logit_control_rows":song_v,
    "nonmissing_HCG_abnormal_rate":{
        "malignant_printed_counts": [144,63], "computed":r(F(144,144+63)),
        "benign_printed_counts":[8,44],"computed_benign":r(F(8,8+44)),
        "discussion_malignant":.706,"discussion_benign":.154,
    },
}
assert all(x["minimum_below_18_5_mm"]>x["discussion_count_below_18_5_mm"] for x in song_source["diameter_mm_literal_check"])
assert sum(c["wald_matches"] for row in orientation.values() for c in row["confidence_intervals"][1:])==12
assert sum(row["confidence_intervals"][0]["clopper_pearson_matches"] for row in orientation.values())==3

result={"song_2019":song_source,"wang_2026":orientation,"wang_2026_cohort_mapping":possible_class_mappings,
        "wang_2026_Wald_CI_count_for_conditional_rates":sum(
           c["wald_matches"] for row in orientation.values() for c in row["confidence_intervals"][1:]),
        "wang_2026_exact_CI_count_for_accuracy":sum(
           row["confidence_intervals"][0]["clopper_pearson_matches"] for row in orientation.values()),
        "zeng_2022":zeng,"wang_2021":wang}
print(json.dumps(result,indent=2,sort_keys=True))
