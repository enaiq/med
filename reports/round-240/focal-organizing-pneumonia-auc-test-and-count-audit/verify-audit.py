#!/usr/bin/env python3
"""Replicate two normal tails, published 2x2 counts, and rounded work points."""
import json
from math import erfc, sqrt
from pathlib import Path
from statistics import NormalDist

def up(k, n, multiplier):
    return (2 * multiplier * k + n) // (2 * n)

def pearson_2x2(a, n, b, m):
    f = n-a
    g = m-b
    stat = (n+m)*(a*g-b*f)**2/(n*m*(a+b)*(f+g))
    return stat, erfc(sqrt(stat/2))

def solve_point(point):
    n,se,sp,ac = point
    out = []
    for pos in range(1,n):
        neg = n-pos
        for tp in range(pos+1):
            if up(tp,pos,1000) != se:
                continue
            for tn in range(neg+1):
                if up(tn,neg,1000) == sp and up(tp+tn,n,1000) == ac:
                    out.append({"n_positive": pos, "tp": tp, "n_negative": neg, "tn": tn, "correct": tp+tn})
    return out

def solve(inp):
    cao, tang, liu = (inp[k] for k in ("cao","tang","liu"))
    zrows = [{"comparison":comp,"z_printed":z, "p_normal_two_sided":erfc(abs(z)/sqrt(2)), "p_normal_upper_tail":erfc(z/sqrt(2))/2}
             for comp,z in zip(cao["z_comparison_order"],cao["z"])]
    a = cao["abstract_p_bound"]
    crit = [NormalDist().inv_cdf(1-a/2), NormalDist().inv_cdf(1-a)]
    assert zrows[0]["p_normal_upper_tail"] > a
    assert zrows[1]["p_normal_two_sided"] < a
    n,m=tang["group_size"]
    rows=[]
    for k,y,v,w,p in tang["rows"]:
        stat,prob=pearson_2x2(y,n,v,m)
        rows.append({"field":k,"study_groups_a_b":[[y,n-y],[v,m-v]],"chi2_recomputed":stat,"p_df1":prob,"chi2_printed":w,"p_printed":p})
    assert round(rows[0]["chi2_recomputed"],3)==14.903
    assert rows[1]["chi2_recomputed"]==rows[3]["chi2_recomputed"]
    assert round(rows[2]["chi2_recomputed"],3)==rows[1]["chi2_printed"]
    assert round(rows[4]["chi2_recomputed"],3)==rows[4]["chi2_printed"]
    assert round(rows[4]["p_df1"],3)!=rows[4]["p_printed"]
    observed=tang["cavitation_print_pct_hundredths"]
    found=next((k,i) for i in range(1,10001) for k in range(i+1) if up(k,i,10000)==observed[0])
    assert found==(90,133)
    cav_yes=rows[0]["study_groups_a_b"][0][0]
    tr,te=solve_point(liu["train"]),solve_point(liu["test"])
    assert len(tr)==len(te)==1
    total=[tr[0][k]+te[0][k] for k in ("n_positive","n_negative")]
    assert total==liu["whole_fop_luad"]
    return {
        "cao_paired_reported_role":{
            "published_model_auc":dict(zip(cao["auc_label_order"],cao["auc"])),
            "printed_p_bound":a,"normal_z_threshold_two_sided_and_one_sided":crit,"normal_p_at_reported_z":zrows},
        "tang_adult_pearson_df1":{
            "source_cavitation_sum_pct_hundredths":sum(observed),
            "correct_cavitation_pct_hundredths":[up(cav_yes,n,10000),up(n-cav_yes,n,10000)],
            "first_integer_fraction_with_printed_cavitation_pct":[*found],
            "column_n":n,"conditional_comparisons":rows},
        "liu_standard_integer_control":{"train":tr[0],"test":te[0],"candidate_total":total}
    }

if __name__=="__main__":
    dat = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    print(json.dumps(solve(dat),ensure_ascii=False,indent=2))
