#!/usr/bin/env python3
"""Offline audit of published clinical aggregate tables. Python standard library only."""
from math import comb, erfc, sqrt
from pathlib import Path
import json
import sys

source = json.load(sys.stdin) if "--stdin" in sys.argv else json.loads(
    Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8")
)
d = source["lu_2025"]
s = source["source_points"]
P,N = d["truth_hcc"],d["truth_non_hcc"]
tot = d["people"]
labels = d["algorithm_order"]
assert P+N == tot
assert d["initial_screening_records"]-sum(d["excluded_counts"]) == tot
assert sum(z["people"] for z in d["page_b_tiers"]) == tot
assert sum(z["disease"] for z in d["page_b_tiers"]) == P
assert sum(z["tp"] for z in d["page_b_tiers"]) == d["true_positive"][-1]
assert sum(z["tn"] for z in d["page_b_tiers"]) == d["true_negative"][-1]

def pct(a,b):
    return round(100*a/b,9) if b else None

def r(x):
    return float(f"{x:.12g}")

def fisher(a,n,b,m):
    # Conditional, fixed column totals, sum tables with probability <= observed.
    k=a+b
    obs=comb(n,a)*comb(m,b)
    den=comb(n+m,k)
    return sum(comb(n,i)*comb(m,k-i)
               for i in range(max(0,k-m),min(n,k)+1)
               if comb(n,i)*comb(m,k-i)<=obs)/den

def binom_cdf(n,k,p):
    return sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(k+1))

def cp(k,n):
    """Equal-tailed 95% interval by inversion of the binomial cumulative law."""
    def inv(h,t):
        lo,hi=0.0,1.0
        for _ in range(53):
            p=(lo+hi)/2
            if binom_cdf(n,h,p) > t:
                lo=p
            else:
                hi=p
        return (lo+hi)/2
    return (0.0 if not k else inv(k-1,.975),1.0 if k==n else inv(k,.025))

def delong_binary_variance(a,n,b,m):
    # For a 0/1 score the within-class midrank influence values differ by 1/2.
    p,q=a/n,b/m
    return (p*(1-p)/(n-1)+q*(1-q)/(m-1))/4

def matches(v,printed):
    return v<.001 if printed=="<.001" else round(v,3)==printed

alg={}
for i,(a,b) in enumerate(zip(d["true_positive"],d["true_negative"])):
    fn,fp = P-a,N-b
    pct0=(a/P+b/N)/2
    se=sqrt(delong_binary_variance(a,P,b,N))
    z=1.959963984540054
    k=round(tot*pct0)
    ci=cp(k,tot)
    assert round(pct0,2)==d["published_aucs"][i]
    assert [round(e,2) for e in ci]==d["published_auc_ci"][i]
    alg[labels[i]]={
        "observed_margins_tp_fn_fp_tn":[a,fn,fp,b],
        "observed_sensitivity_specificity_ppv_npv_pct":[pct(a,P),pct(b,N),pct(a,a+fp),pct(b,b+fn)],
        "binary_auc":r(pct0),
        "ordinary_unweighted_binary_delong_se":r(se),
        "ordinary_unweighted_binary_delong_normal_95ci":list(map(r,(pct0-z*se,pct0+z*se))),
        "whole_cohort_binomial_proxy_n_successes":[tot,k],
        "whole_cohort_binomial_proxy_exact_95ci":list(map(r,ci))
    }

both_new=d["true_positive"][-1],d["true_negative"][-1]
pair={}
for i,(a,b) in enumerate(zip(d["true_positive"][:-1],d["true_negative"][:-1])):
    g,h=both_new[0]-a,b-both_new[1]
    assert g>=0 and h>=0
    pP=2**(1-g) if g else 1
    pN=2**(1-h) if h else 1
    null_fisher={
        "sensitivity":fisher(a,P,both_new[0],P),
        "specificity":fisher(b,N,both_new[1],N),
        "NPV":fisher(b,b+P-a,both_new[1],both_new[1]+P-both_new[0])
    }
    printp=d["published_p_vs_domestic_rule"][labels[i]]
    assert all(matches(v,printp[k]) for k,v in null_fisher.items())
    dif=(g/P-h/N)/2
    se=sqrt(delong_binary_variance(g,P,h,N))
    p_area=erfc(abs(dif/se)/sqrt(2))
    assert matches(p_area,printp["auc"])
    pool_b=both_new[1]+P-both_new[0]
    fnb=P-both_new[0]
    pair[labels[i]]={
        "printed_p":printp,
        "two_sample_fisher_if_independent":{k:r(v) for k,v in null_fisher.items()},
        "additional_screen_positive_hcc":g,"additional_screen_positive_non_hcc":h,
        "exact_paired_mcnemar_for_sensitivity":r(pP),
        "exact_paired_mcnemar_for_specificity":r(pN),
        "same_negative_pool_complement_vs_residual_fisher_p_not_mcnemar":
           r(fisher(g,g+h,fnb,pool_b)),
        "paired_binary_delong_area_difference":r(dif),
        "paired_binary_delong_p":r(p_area)
    }

tier=[]
for z in d["page_b_tiers"]:
    a,b,pp,nn=z["tp"],z["tn"],z["disease"],z["people"]-z["disease"]
    fn,fp=pp-a,nn-b
    tier.append({
        "tier":z["scope"],"tp_fn_fp_tn":[a,fn,fp,b],
        "observed_in_cohort_hcc_fraction_pct":pct(pp,z["people"]),
        "observed_sensitivity_specificity_ppv_npv_pct":[pct(a,pp),pct(b,nn),pct(a,a+fp),pct(b,b+fn)],
        "observed_fnr_fpr_pct":[pct(fn,pp),pct(fp,nn)],
        "cohort_fraction_exact_95ci":list(map(r,cp(pp,z["people"]))),
        "sensitivity_exact_95ci_if_denominator_present":list(map(r,cp(a,pp))) if pp else None,
        "npv_exact_95ci":list(map(r,cp(b,b+fn))),
        "printed_ppv_fnr_pct":[z["printed_ppv"],z["printed_fnr"]]
    })

ct=d["vis_c"]
ca,co=ct["hcc"],ct["people"]-ct["hcc"]
al_total_new=both_new[0]+N-both_new[1]
ca3=both_new[0];co3=N-both_new[1]
ca2=d["true_positive"][1];co2=N-d["true_negative"][1]
guard={
    "visual_c_share_of_positives_pct_if_all_c_flagged":pct(ct["people"],al_total_new),
    "visual_c_hcc_non_hcc_inside_positives_if_all_c_flagged":[ca,co],
    "visual_ab_hcc_non_hcc_inside_positives_if_all_c_flagged":[ca3-ca,co3-co],
    "hcc_flagged_by_remaining_rules_if_auto_c_removed":[ca2,ca3],
    "non_hcc_flagged_by_remaining_rules_if_auto_c_removed":[co2,co3],
    "number_cases_which_c_rule_alone_could_contribute":[0,min(ca,ca3-ca2)],
    "number_non_cases_which_c_rule_alone_could_contribute":[0,min(co,co3-co2)]
}
bm=s["p_papatheodoridis"]
lou=s["lou_zhejiang"]
y=s["yip_hong_kong"]
assert lou["carriers"]+lou["patients_on_treatment"]==lou["total"]
out={
    "analyses":alg,"contrasts_with_domestic_rule":pair,"page_b_subgroups":tier,
    "visualization_bounds":guard,
    "original_page_b_total":sum(bm["cohorts"]),
    "yip_low_either_share_pct":pct(y["classified_low_by_either_score"],y["total"])
}
print(json.dumps(out,ensure_ascii=False,indent=2))
