#!/usr/bin/env python3
"""Offline arithmetic for published aggregate groups only."""
from fractions import Fraction
from json import dumps,loads
from math import comb,erfc,sqrt
from pathlib import Path
from itertools import combinations

D=loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
def q(x): return Fraction(str(x))
def pct(k,n): return round(100*k/n,9)
def frac_fits(z, p, d=1):
    h=Fraction(1,2*10**d)
    return q(p)-h <= 100*z < q(p)+h
def inverse(n,p,d=1): return [k for k in range(n+1) if frac_fits(Fraction(k,n),p,d)]

def km_risksets(ceiling, num_events, p, digits):
    possible=[]
    for inc in combinations(range(1,ceiling+1),num_events):
        R=list(reversed(inc))
        v=Fraction(1)
        for r in R: v*=Fraction(r-1,r)
        if frac_fits(v,p,digits): possible.append(R)
    return possible

def test2(rows):
    (a,b),(c,d)=rows
    n1=a+b; n2=c+d; k=a+c; n=n1+n2
    p_obs=Fraction(comb(n1,a)*comb(n2,c),comb(n,k))
    support=range(max(0,k-n2),min(n1,k)+1)
    tab=[Fraction(comb(n1,i)*comb(n2,k-i),comb(n,k)) for i in support]
    tail=sum((s for s in tab if s<=p_obs),Fraction(0))
    chi2=Fraction(n*(a*d-b*c)**2,n1*n2*k*(n-k))
    expect=min(Fraction(n1*k,n),Fraction(n2*k,n),Fraction(n1*(n-k),n),Fraction(n2*(n-k),n))
    return {"pearson_chi2":round(float(chi2),10),"pearson_two_sided_P":round(erfc(sqrt(float(chi2)/2)),10),
            "fisher_two_sided_P":round(float(tail),10),"min_expected_cell":round(float(expect),10)}

C=D["cn_papillary"]; arms=C["n"]; assert sum(arms)==C["n_total"]
R=C["reported_deaths_by_arm"]; digits=C["OS_print_digits"]; P=C["OS_pct_by_arm"]
K=[km_risksets(n,d,p,m) for n,d,p,m in zip(arms,R,P,digits)]
assert K==[[[96]],[[22,21]]]
assert not km_risksets(C["long_follow_subset"],R[0],P[0],digits[0])
sums=[sum(x) for x in zip(*C["stage_by_arm"])]
assert sums==[68,36,6,7,2] and [sum(a) for a in C["stage_by_arm"]]==arms
assert C["all_119_post_body"]==C["pre_table_rn"]
stage={"combined":sums,"T2_pct_recomputed":pct(sums[2],sum(arms)),"T3_pct_recomputed":pct(sums[3],sum(arms)),
       "printed_5p9_pct_matches_T3_n_not_T2_n":bool(inverse(119,5.9)==[7]),
       "adjacent_pct_cells_match":[frac_fits(Fraction(k,119),p) for k,p in C["body_stage_adjacent_pct"]]}
rows=[]
for row in C["table2"]:
    b=test2(row["matrix"])
    rows.append({"label":row["label"],"printed_P":row["P"],**b,
                 "pearson_matches_print_to_three_decimals":round(b["pearson_two_sided_P"],3)==row["P"]})
assert all(q["pearson_matches_print_to_three_decimals"] for q in rows)
assert all(q["fisher_two_sided_P"]>0.05 for q in rows[1:])
stats={"abstract_minus_preoperative_RN_table":[round(a-b,3) for a,b in zip(C["pre_abs_rn"],C["pre_table_rn"])],
       "same_RN_preoperative_table_and_pooled_postoperative_text":True,"long_follow_n":C["long_follow_subset"],
       "single_death_max_survival_pct_if_no_more_than_29_at_start":pct(28,29),
       "ordinary_OS_KM_risk_set_compatible_with_print_and_death_count":K,
       "minimum_total_initial_size_if_both_arm_OS_and_deaths_share_the_same_scope":sum(z[0][0] for z in K),
       "stage":stage,"table2":rows}

O=D["eortc_OS"]; E=D["eortc_renal"]; y=D["china_yao"]; old=D["earlier_external_repeat"]
assert sum(O["randomized"])==541 and sum(O["all_deaths"])==117 and sum(O["cancer_deaths"])==12
assert y["OS_pcts"]==old["OS_pcts"]==O["overall_10y"] and y["hr"]==old["hr"] and y["p"]==old["p"]
renal=[a-b-c for a,b,c in zip(O["randomized"],E["renal_followup_missing_serum_by_arm"],E["renal_followup_other_not_evaluable_by_arm"])]
assert renal==E["evaluable"]==[259,255]
grid=[[inverse(n,v) for n,v in zip(renal,pr)] for pr in E["observed_pcts"]]
full=[[inverse(n,v) for n,v in zip(O["randomized"],pr)] for pr in E["observed_pcts"]]
assert grid==[[[222],[165]],[[26],[16]],[[4],[4]]]
diffs=[round(pct(a[0],renal[0])-pct(b[0],renal[1]),9) for a,b in grid]
dif_print=[round(a-b,1) for a,b in E["observed_pcts"]]
assert dif_print==E["printed_difference_pp"]
result={"primary_randomized_total":sum(O["randomized"]),"deaths_all_vs_renal":[sum(O["all_deaths"]),sum(O["cancer_deaths"])],
        "renal_evaluable_total":sum(renal),"renal_counts_compatible_with_evaluable_denominators":grid,
        "renal_counts_if_initial_randomized_denominators":full,"differences_from_exact_inverted_counts_pp":diffs,
        "differences_from_displayed_arm_rates_pp":dif_print,"same_81p1_75p7_survival_rates":True,
        "HR_and_P_in_primary":[O["overall_hr"],O["superiority_p"]],"HR_and_P_in_Shanghai_and_earlier_Turkish_paper":[y["hr"],y["p"]]}
print(dumps({"nanjing_original":stats,"eortc_lineage":result},ensure_ascii=False,indent=2))
