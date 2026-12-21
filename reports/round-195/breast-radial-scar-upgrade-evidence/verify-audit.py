#!/usr/bin/env python3
"""Reproduce the aggregate audit with Python 3's standard library, offline."""
from fractions import Fraction as F
from itertools import product
from math import comb, exp
from pathlib import Path
import json

x = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def q(n, d):
    return round(n / d, 12)

def printed(v, value):
    """Closed one-round decimal window: retain both possible exact ties."""
    p = F(value)
    digits = len(value.partition(".")[2])
    return abs(v - p) <= F(1, 2 * 10**digits)

def rate_pairs(v, max_n):
    return [(k, n) for n in range(1, max_n + 1) for k in range(n + 1)
            if printed(F(k, n), v)]

def mcnemar_exact(b, c):
    n = b + c
    return min(F(1), F(2 * sum(comb(n, j) for j in range(min(b, c) + 1)), 2**n))

def paired(a, b, n):
    # a, b are correct counts for the two tests in the same reference stratum.
    rows = [
        (a - j, b - j, mcnemar_exact(a - j, b - j))
        for j in range(max(0, a + b - n), min(a, b) + 1)
    ]
    lo, hi = min(row[2] for row in rows), max(row[2] for row in rows)
    return {"discordant_pair_count":len(rows),
            "discordant_low_high":[list(rows[-1][:2]), list(rows[0][:2])],
            "two_sided_exact_p_min_max":[q(v.numerator, v.denominator) for v in (lo, hi)]}

def block_test_exact(r1, r2, r3, observed):
    # At fixed row total, all assignments to the three test columns are equally
    # probable under conditional exchangeability. Row sums 3 are uninformative.
    # With total column successes fixed, the Q tail is sum-of-squares >= observed.
    sols = {(r3, r3, r3):1}
    for n, patterns in [(r1,((1,0,0),(0,1,0),(0,0,1))),
                        (r2,((1,1,0),(1,0,1),(0,1,1)))]:
        for _ in range(n):
            upd = {}
            for v, w in sols.items():
                for add in patterns:
                    u = tuple(a + b for a, b in zip(v, add))
                    upd[u] = upd.get(u, 0) + w
            sols = upd
    cutoff = sum(v*v for v in observed)
    tail = sum(w for v,w in sols.items() if sum(a*a for a in v) >= cutoff)
    assert sum(sols.values()) == 3**(r1+r2)
    return F(tail,3**(r1+r2))

def one_event_exact_ci(n):
    # Clopper-Pearson with two equal .025 tails for count 1.
    lower = 1.0 - 0.975**(1.0/n)
    a,b = 0.0,1.0
    for _ in range(100):
        m=(a+b)/2
        upper_tail=(1-m)**n+n*m*(1-m)**(n-1)
        if upper_tail > 0.025: a=m
        else: b=m
    return [round(100*lower,10),round(100*(a+b)/2,10)]

z=x["tianjin_zhao_2021"]
rz=z["combined_score"]
nplus,nminus=z["reference_group_counts"].values()
zs=rate_pairs(rz["sensitivity"],nplus)
zp=rate_pairs(rz["specificity"],nminus)
zg=[]
for (tp,p),(tn,n) in product(zs,zp):
    fp,fn=n-tn,p-tp
    # Twice the concordance score for empirical ROC, half-credit for ties.
    umin,umax=2*tp*tn,2*(p*n-fn*fp)
    h=[u for u in range(umin,umax+1) if printed(F(u,2*p*n),rz["AUC"])]
    zg.append({"TP_FP_FN_TN":[tp,fp,fn,tn],"total":p+n,
               "AUC_double_rank_credit_candidates":h,
               "AUC_double_rank_credit_denominator":2*p*n})
assert len(zg)==6

d=x["hangzhou_dai_2023"]
assert sum(d["pathology_benign_types"])==d["pathology_benign"]
assert sum(d["pathology_malignant_types"])==d["pathology_malignant"]
assert d["pathology_benign"]+d["pathology_malignant"]==d["verified_by_pathology"]
assert d["verified_by_pathology"]+d["imaging_followup_benign"]==d["total"]
rows=d["table2"]
fmeta={}
for name, (tp,fp,fn,tn) in rows.items():
    n=tp+fp+fn+tn
    fmeta[name]={"total":n,"positive":tp+fn,"negative":tn+fp,"correct":tp+tn,
                 "sensitivity_pct":q(100*tp,tp+fn),"specificity_pct":q(100*tn,tn+fp),
                 "accuracy_pct":q(100*(tp+tn),n),"PPV_pct":q(100*tp,tp+fp),"NPV_pct":q(100*tn,tn+fn)}
pnames=[("AB_US","FFDM"),("AB_US_plus_FFDM","FFDM"),("AB_US_plus_FFDM","AB_US")]
pa={f"{a}__vs__{b}":{"sensitivity":paired(rows[a][0],rows[b][0],d["pathology_malignant"]),
                        "accuracy":paired(fmeta[a]["correct"],fmeta[b]["correct"],d["total"])}
    for a,b in pnames}
mx=d["pathology_malignant"]
obs=[rows[k][0] for k in ["AB_US","FFDM","AB_US_plus_FFDM"]]
err_a,err_b=mx-obs[0],mx-obs[1]
assert obs[2]==mx
qt=[]
for j in range(max(0,err_a+err_b-mx), min(err_a,err_b)+1):
    r1,r2,r3=j,err_a+err_b-2*j,mx-err_a-err_b+j
    N=sum(obs)
    Q=F(2*(3*sum(v*v for v in obs)-N*N),3*N-r1-4*r2-9*r3)
    exact=block_test_exact(r1,r2,r3,obs)
    qt.append({"shared_A_B_misses":j,"per_case_number_of_true_positives_1_2_3":[r1,r2,r3],
               "Q":q(Q.numerator,Q.denominator),"Q_asymptotic_df2_p":round(exp(-Q/2),12),
               "conditional_exchangeability_p":q(exact.numerator,exact.denominator)})

h=x["ha_2018"]
a,b,c=h["reported_diagnostic_route_counts"];n=h["lesions"]
sub=h["lesion_subgroups"];n1=sub["without_initial_high_risk"];n2=sub["with_initial_high_risk"]
exc=n1["excised"]+n2["excised"]
fol=n1["followed"]+n2["followed"]
assert n==exc+fol==n1["total"]+n2["total"]
dc=n1["upgrades_to_DCIS"]+n2["upgrades_to_DCIS"]
all_events=dc+n1["upgrades_to_other_high_risk"]+n2["upgrades_to_other_high_risk"]
ha={"reported_route_sum":a+b+c,"excess_route_counts_if_same_lesion_universe":a+b+c-n,
    "minimum_A_and_C_overlap_if_same_lesion_universe":max(0,a+c-n),
    "joint_A_and_C_range_if_routes_cover_all_lesions":[a+c-n,a+c-n+b],
    "excised":exc,"followed":fol,
    "DCIS_per_all_excised_pct":q(100*dc,exc),"observed_DCIS_per_all_enrolled_pct":q(100*dc,n),
    "DCIS_per_initial_lower_risk_excised_pct":q(100*dc,n1["excised"]),
    "composite_per_all_enrolled_pct":q(100*all_events,n),
    "composite_per_all_excised_pct":q(100*all_events,exc),
    "composite_per_initial_lower_risk_excised_pct":q(100*all_events,n1["excised"])}

y=x["yan_2021"];count=y["observed_malignant_upgrade"]
assert count==1
seq=[y["excised"],y["imaging_followup"],y["lost_to_followup"]]
assert sum(seq)==y["RS_without_atypia_or_malignancy"]
y_calc={str(d):{"count":count,"percent":q(100*count,d),"binomial_exact_95_CI_pct":one_event_exact_ci(d)}
        for d in [sum(seq),sum(seq[:2]),seq[0]]}
res={
    "zhao":{"same_n40_has_sensitivity_match":any(i[1]==40 for i in zs),
            "same_n40_has_specificity_match":any(i[1]==40 for i in zp),
            "sensitivity_candidate_success_total":zs,"specificity_candidate_success_total":zp,
            "all_working_point_matrices_under_cap":zg,"maximum_working_point_total":max(v["total"] for v in zg),
            "minimum_gap_from_enrolled_total":nplus+nminus-max(v["total"] for v in zg),
            "max_total_also_AUC_grid_compatible":max(v["total"] for v in zg if v["AUC_double_rank_credit_candidates"])},
    "dai":{"rates_from_printed_counts":fmeta,"binary_paired_marginal_bounds":pa,
           "three_modalities_on_same_reference_positive_cases_conditional_omnibus":qt},
    "ha":ha,
    "yan":{"published_verification_categories":seq,"observed_event_rate_by_denominator":y_calc},
}
print(json.dumps(res,ensure_ascii=False,indent=2,sort_keys=True))
