#!/usr/bin/env python3
"""Exact single-workpoint count and display checks on public clinical aggregates."""

import json
from fractions import Fraction as F
from pathlib import Path


def interval(printed, places, scale):
    half = F(1,2*10**places)
    return (F(printed)-half)/scale, (F(printed)+half)/scale


def hits(k, n, span):
    return span[0] <= F(k,n) < span[1]


def numerators(n, span):
    return [k for k in range(n+1) if hits(k,n,span)]


def count_pairs(max_n, span):
    return [(k,n) for n in range(1,max_n+1) for k in numerators(n,span)]


def evaluate(h):
    ab = h["eligible_patients"]
    a,b = ab["PA"],ab["BCA"]
    x = h["working_point"]
    sensitivity = x["sensitivity_percent"]
    specificity = x["specificity_percent"]
    se2,sp2 = [interval(d,2,100) for d in (sensitivity,specificity)]
    se1,sp1 = [interval(d,1,100) for d in (sensitivity,specificity)]
    sn = count_pairs(max(a,b),se1)
    sp = count_pairs(max(a,b),sp1)
    assert sn == [(19,21),(38,42)] and sp == [(21,25),(42,50)]
    cand_se_90 = count_pairs(a+b,se2)
    cand_sp_55 = count_pairs(max(a,b),sp2)
    assert not cand_se_90 and cand_sp_55==[(21,25),(42,50)]
    l,r = F(19,21),F(143,158)
    assert l.numerator*r.denominator-r.numerator*l.denominator == -1
    assert l<se2[0]<se2[1]<r
    mediant = F(l.numerator+r.numerator,l.denominator+r.denominator)
    assert mediant==F(162,179) and hits(162,179,se2)
    assert count_pairs(179,se2)==[(162,179)]
    orientation = {}
    for label,n_pos,n_ref in (("PA",a,b),("BCA",b,a)):
        assert not(numerators(n_pos,se2) or numerators(n_ref,sp2) or numerators(n_pos,se1) or numerators(n_ref,sp1))
        closest = []
        for n,target in ((n_pos,sensitivity),(n_ref,specificity)):
            k = min(range(n+1),key=lambda x:abs(F(100*x,n)-F(target)))
            closest.append({"numerator":k,"denominator":n,"percent":float(F(100*k,n))})
        orientation[label] = {"full_sample_denominators":[n_pos,n_ref],
            "compatible_print_2dp_counts":[[],[]],"compatible_print_1dp_counts":[[],[]],
            "nearest_integer_rates":closest,
            "conditional_1dp_subpool_positive_and_negative_denominators":[
                [n,m] for _,n in sn if n<=n_pos for _,m in sp if m<=n_ref]}
    auc_span = interval(h["AUC"],3,1)
    possible_2u = [k for k in range(2*a*b+1) if hits(k,2*a*b,auc_span)]
    assert possible_2u==[3371,3372,3373,3374]
    return {"orientation_full_and_possible_subpools":orientation,
        "sensitivity_print_window_2dp":[str(x) for x in se2],
        "minimum_sensitivity_counts_2dp":{"numerator":mediant.numerator,"denominator":mediant.denominator},
        "sensitivity_2dp_with_denominator_no_larger_than_90":cand_se_90,
        "specificity_2dp_with_denominator_no_larger_than_55":cand_sp_55,
        "sensitivity_and_specificity_1dp_candidates_no_larger_than_55":[sn,sp],
        "empirical_auc_rank_score_candidates_given_n_pair": {
            "pair_count":a*b,"scores_half_pairs":[float(F(v,2)) for v in possible_2u],
            "rank_auc_values":[float(F(v,2*a*b)) for v in possible_2u]}}


def main():
    s = json.loads((Path(__file__).resolve().parent/"aggregate-inputs.json").read_text(encoding="utf-8"))
    j = s["shen_2018"]
    k = s["li_2025"]
    a = sum(j["pathology_groups"].values())
    b = sum(k["diagnostic_labels_reported"].values())
    c = sum(k["split"].values())
    assert a == j["total"] == 30 and b == c == 256
    out={"han_2025":evaluate(s["han_2025"]),
         "descriptive_study_control_pathology_total":a,
         "MRI_split_labels_control":{"diagnostic_group_count":b,"split_count":c,"AUC_labels":k["AUC_of_combined_model"]}}
    print(json.dumps(out,indent=2,ensure_ascii=False))


if __name__=="__main__":
    main()
