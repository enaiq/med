#!/usr/bin/env python3
"""Offline rank, rounding, mixture and Wald checks on printed aggregates."""
from decimal import Decimal, ROUND_HALF_UP
from itertools import product
from math import erfc, exp, log, sqrt
from pathlib import Path
import json

data=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
z95=1.959963984540054
def q(x): return round(x,10)

def decimal_round(x, digits):
    return x.quantize(Decimal(1).scaleb(-digits),rounding=ROUND_HALF_UP)

def compatible(target,n,digits,scale=100):
    t=decimal_round(Decimal(str(target)),digits)
    return [i for i in range(n+1) if decimal_round(Decimal(i*scale)/n,digits)==t]

def minimum_published_count(p,digits):
    for n in range(1,501):
        h=compatible(p,n,digits)
        if h: return [h[0],n]
    raise ValueError("No feasible count in scanned range")

def cell(p,n,digits):
    found=compatible(p,n,digits)
    return {"printed_percent":p,"denominator":n,"numerator_candidates":found,
            "strict_subset_has_any_fit":any(compatible(p,k,digits) for k in range(1,n+1)),
            "first_fit_any_denominator_event_and_n":minimum_published_count(p,digits)}

def wald_p(H,L,U):
    se=(log(U)-log(L))/(2*z95)
    return erfc(abs(log(H))/se/sqrt(2))

def wald_row(H,L,U,P):
    eps=.0005
    rr=[wald_p(h,l,u) for h,l,u in product([H-eps,H+eps],[L-eps,L+eps],[U-eps,U+eps])]
    se=(log(U)-log(L))/(2*z95)
    return {"hr":H,"ci":[L,U],"printed_p":P,"p_from_ci_width":q(wald_p(H,L,U)),
            "p_from_ci_width_rounded_box":[q(min(rr)),q(max(rr))],
            "se_log_hr_from_ci_width":q(se),"geometric_ci_center":q(sqrt(L*U)),
            "model":"same two-sided normal log-Wald for interval and test"}

def moment_row(vals,n1,n2):
    (mu1,s1),(mu2,s2),(mut,st)=vals
    N=n1+n2
    eps=.005
    mu=(n1*mu1+n2*mu2)/N
    pool_sd=sqrt(((n1-1)*s1*s1+(n2-1)*s2*s2+n1*(mu1-mu)**2+n2*(mu2-mu)**2)/(N-1))
    def weight(a,b):
        return (a*mu1+b*mu2)/(a+b)
    all_weights=[weight(x,y) for x in range(1,n1+1) for y in range(1,n2+1)]
    full_range=[mu-eps,mu+eps]
    flex_range=[min(all_weights)-eps,max(all_weights)+eps]
    published=[mut-eps,mut+eps]
    overlap=lambda a,b: max(a[0],b[0])<=min(a[1],b[1])
    fmt=lambda a:[q(x) for x in a]
    return {"complete_group_counts":[n1,n2,N],"complete_counts_mean":q(mu),
            "complete_counts_sample_sd":q(pool_sd),"total_rounding_interval":fmt(published),
            "pooled_mean_interval_complete_case_counts":fmt(full_range),
            "pooled_mean_interval_any_positive_within_group_counts":fmt(flex_range),
            "same_unweighted_mean_full_counts_compatible":overlap(published,full_range),
            "same_unweighted_mean_partial_counts_compatible":overlap(published,flex_range),
            "total_duplicates_serum_only_printed_mean_and_sd":(mu2,s2)==(mut,st)}

def auc_bins(value,n1,n2,digits):
    n=n1*n2
    return {"n_positive_negative":[n1,n2],"distinct_pairs":n,
            "compatible_twice_Mann_Whitney_credit":compatible(value,2*n,digits,1),
            "compatible_no_tie_integer_credit":compatible(value,n,digits,1)}

s=data["shi"]
shi={"roc_counts":{k:{"sensitivity":cell(se,n1,1),"specificity":cell(sp,n0,1),"cutoff_pg_ml":cut}
                  for k,n1,n0,se,sp,cut in s["roc_rows"]},
     "cox":{k:wald_row(h,l,u,p) for k,h,l,u,p in s["cox_rows"]}}
assert all(shi["roc_counts"][k][m]["numerator_candidates"] for k in ["serum_NfL","serum_pNfH","CSF_NfL"]
           for m in ["sensitivity","specificity"])
assert not any(shi["roc_counts"]["CSF_pNfH"][m]["strict_subset_has_any_fit"]
               for m in ["sensitivity","specificity"])

d=data["dong"]
dong={"table1":{
        k:moment_row(v,d["paired_n"],d["serum_only_n"])
        for k,v in d["table1_moments"].items()},
      "auc_grid":{k:auc_bins(a,n1,n2,4) for k,n1,n2,a in d["roc"]},
      "events_sum":sum(d["reported_composite_events"][:2]),
      "events_total_printed":d["reported_composite_events"][2]}
assert dong["events_sum"]==dong["events_total_printed"]
# Conditional additivity of rank-credit numerators against the identical controls.
ser_all=dong["auc_grid"]["serum_all"]["compatible_twice_Mann_Whitney_credit"]
ser_pair=dong["auc_grid"]["serum_paired"]["compatible_twice_Mann_Whitney_credit"]
pairs_extra=d["serum_only_n"]*d["controls_n"]
dong["implied_serum_only_auc_if_same_scores_and_controls"]=sorted({
    q((u-v)/(2*pairs_extra)) for u,v in product(ser_all,ser_pair)
    if 0<=u-v<=2*pairs_extra
})

li=data["li"]
li_out={}
for k,n1,n0,se,sp,a in li["roc_rows"]:
    pos=compatible(se,n1,1)
    neg=compatible(sp,n0,1)
    assert len(pos)==len(neg)==1
    nons=li["other_neurological_controls"]
    mimics=li["mimic_controls"]
    mim_count=[max(0,neg[0]-nons),min(mimics,neg[0])]
    assert n0==nons+mimics
    fn=n1-pos[0]
    out={"TP":pos[0],"FN":fn,"TN":neg[0],"FP":n0-neg[0],
         "pooled_sensitivity_pct":q(100*pos[0]/n1),
         "pooled_specificity_pct":q(100*neg[0]/n0),
         "mimic_specificity_sharp_pct_bounds":[q(100*x/mimics) for x in mim_count]}
    if k.startswith("all_"):
        base=li["meta_2016"][k.removeprefix("all_")]
        out["point_estimate_differences_from_2016_meta_Se_Sp_AUC"]=[
            q(s-base[i]) for i,s in enumerate([se,sp,a])]
    li_out[k]=out

st=data["sugimoto"]
sug={f"two_sided_exact_95_ci_{t}_percent_if_all_observed_correct":[q(100*(.025)**(1/st[k])),100]
     for t,k in [("sensitivity","als"),("specificity","healthy")]}
sug["sample_age_median_gap_years"]=st["median_age"][0]-st["median_age"][1]

x=data["sun"]
sun={k:auc_bins(v,x["bulbar_onset"],x["spinal_onset"],3) for k,v in x["auc"]}

u=data["sichuan"]
j=data["comparison"]
cn={"CSF_tuple_matches_Sha_2024_mimic_stratum":u["csf_summary"]==j["Shahim"]["csf_als_mimic"],
    "CSF_tuple_matches_Sha_2024_other_control_stratum":u["csf_summary"]==j["Shahim"]["csf_other_control"],
    "blood_diff_cn_minus_Sha_2024_pct_points":{
      k:q(u["blood_summary"][k][0]-j["Shahim"]["blood"][k][0]) for k in ["sens","spec"]},
    "blood_diff_cn_minus_Vacchiano_plasma_mimic_pct_points":{
      k:q(u["blood_summary"][k][0]-j["Vacchiano"]["plasma_als_mimic"][k]) for k in ["sens","spec"]},
    "Vacchiano_CSF_minus_plasma_auc":q(j["Vacchiano"]["csf_als_mimic"]["auc"]-j["Vacchiano"]["plasma_als_mimic"]["auc"])}
print(json.dumps({"sichuan_provenance":cn,"shi":shi,"dong":dong,"li":li_out,"sugimoto":sug,"sun":sun},
                 sort_keys=True,indent=2,ensure_ascii=False))
