#!/usr/bin/env python3
"""Reproduce R163 from formal aggregate entries, with Python standard library."""
import json
from math import comb, erfc, exp, pi, sqrt
from fractions import Fraction as F


def exact_multinomial(margins, marked):
    """Two-sided fixed-margin Fisher/Freeman–Halton probability order."""
    upper = sum(marked)
    cut = 1
    for k,n in zip(marked,margins):
        cut *= comb(n,k)
    result = 0
    distributions = 0
    def walk(i,left,weight):
        nonlocal result, distributions
        if i == len(margins):
            if left == 0:
                distributions += 1
                if weight <= cut:
                    result += weight
            return
        for k in range(min(margins[i],left)+1):
            walk(i+1,left-k,weight*comb(margins[i],k))
    walk(0,upper,1)
    return F(result,comb(sum(margins),upper)),distributions


def binary_tests(pos_a, neg_a, pos_b, neg_b):
    n = pos_a+neg_a+pos_b+neg_b
    delta = abs(pos_a*neg_b-neg_a*pos_b)
    den = (pos_a+neg_a)*(pos_b+neg_b)*(pos_a+pos_b)*(neg_a+neg_b)
    pearson = n*delta**2/den
    yates = n*max(0,delta-n/2)**2/den
    z,_ = exact_multinomial([pos_a+pos_b,neg_a+neg_b],[pos_a,neg_a])
    return {"sample_sizes":[pos_a+neg_a,pos_b+neg_b],
            "published_threshold_pct":[100*pos_a/(pos_a+neg_a),100*pos_b/(pos_b+neg_b)],
            "fisher_two_sided":float(z),
            "pearson":erfc(sqrt(pearson/2)),"yates":erfc(sqrt(yates/2))}


table_binary = binary_tests(10,66,13,455)
prose_candidate = binary_tests(5,33,13,455)
r=[k for k in range(39) if 263*38 <= 2000*k < 265*38]
assert r==[5] and F(10,76)==F(5,38)
assert table_binary["fisher_two_sided"]<.001<prose_candidate["fisher_two_sided"]
assert max(table_binary["pearson"],prose_candidate["pearson"])<.001

baseline = {
    "age":([38,70],[31,58]),"sex":([23,85],[17,72]),
    "resection":([64,44],[58,31]),"site":([60,48],[52,37]),
    "pT":([2,5,35,66],[2,5,21,61]),"pN":([21,27,26,34],[16,20,22,31]),
    "pM":([92,16],[76,13]),"chemotherapy":([53,55],[39,50]),
}
comparison={}
for name,(whole,kept) in baseline.items():
    missing=[a-b for a,b in zip(whole,kept)]
    assert sum(whole)==108 and sum(kept)==89 and sum(missing)==19 and min(missing)>=0
    p,num=exact_multinomial(whole,missing)
    comparison[name]={"fixed_margins":whole,"os_present":kept,"os_missing":missing,
                      "exact_p":float(p),"conditional_configurations":num}
last=0
for i,(name,entry) in enumerate(sorted(comparison.items(),key=lambda x:x[1]["exact_p"])):
    last=min(1,max(last,entry["exact_p"]*(len(comparison)-i)))
    comparison[name]["holm_adjusted_p"]=last
assert comparison["pT"]["os_missing"]==[0,0,14,5]
assert abs(comparison["pT"]["exact_p"]-.0005679543482544476)<1e-15

def exact_mcnemar(b,c):
    n=b+c
    return min(F(1), F(2*sum(comb(n,j) for j in range(min(b,c)+1)),2**n))

gac,pgasc=[2,3,7,65],[2,5,19,51]
n=77
assert sum(gac)==sum(pgasc)==n
a,b=gac[-1],pgasc[-1]
lb,ub=max(0,a+b-n),min(a,b)
pv=[exact_mcnemar(a-z,b-z) for z in range(lb,ub+1)]
aligned=[a/n,b/n]
smd=(aligned[0]-aligned[1])/sqrt(sum(x*(1-x) for x in aligned)/2)
chi=sum((x-y)**2/(x+y) for x,y in zip(gac,pgasc))
z=sqrt(chi/2)
p3=erfc(z)+2*z*exp(-z*z)/sqrt(pi)
assert abs(max(pv)-.03355243967962451)<1e-15 and p3>.05
matched={"both_pT4_count_bounds":[lb,ub],
         "paired_exact_mcnemar_p_range":[float(min(pv)),float(max(pv))],
         "matched_total_each_arm":n,"pT4_gac_pgasc_counts":[a,b],
         "pT4_absolute_standardized_difference":abs(smd),
         "ordinary_four_level_pearson_chi2":chi,"ordinary_four_level_pearson_p":p3}
prior={"seer_total":93,"seer_T_unknown":44,"seer_T3_T4_total":9+14,
       "seer_T3_T4_pct_among_known":100*23/(93-44),
       "seer_T3_T4_pct_over_all_as_written":[100*23/93,100*(23+44)/93],
       "six_centers_T3_T4_pct":100*(35+66)/108,"ncdb_cardia_pct_pair":[65.1,46.0],
       "historical_tianjin_numerator_denominator":[42,5562],
       "historical_tianjin_pct":100*42/5562}
print(json.dumps({"marker":{"published_table":table_binary,"published_prose_inferred":prose_candidate,
          "positive_control_Ki67":[100*44/81,100*309/468]},
         "baseline_os_availability":comparison,"matched_pT":matched,
         "prior_source_comparison":prior},sort_keys=True,indent=2))
