#!/usr/bin/env python3
"""Reproduce chart fingerprints and table arithmetic from public aggregate values."""
from decimal import Decimal, ROUND_HALF_UP
import itertools
import json
from math import comb, erfc, exp, lgamma, pi, sqrt, log
from pathlib import Path

X=json.loads(Path(__file__).with_name("inputs.json").read_text())
t=X["beijing_trial"]
L=X["liang2026"]
F=lambda x:round(x,10)
R2=lambda x:float(Decimal(str(x)).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
Z95=1.959963984540054

def chi_survival(v,df):
    z=v/2
    if df%2:
        p=erfc(sqrt(z))
        for j in range((df-1)//2):
            a=j+.5
            if z: p+=exp(a*log(z)-z-lgamma(a+1))
    else:
        p=exp(-z)
        for a in range(1,df//2):
            if z: p+=exp(a*log(z)-z-lgamma(a+1))
    return p

def exact_2_by_k(a,b):
    n=sum(a)
    groups=[x+y for x,y in zip(a,b)]
    totals=sum(groups)
    obs=1
    for g,aa in zip(groups,a): obs*=comb(g,aa)
    tail=0
    def walk(i,s,prod):
        nonlocal tail
        if i==len(groups)-1:
            if 0<=s<=groups[i]:
                v=prod*comb(groups[i],s)
                if v<=obs: tail+=v
            return
        lo=max(0,s-sum(groups[i+1:]))
        hi=min(groups[i],s)
        for k in range(lo,hi+1):
            walk(i+1,s-k,prod*comb(groups[i],k))
    walk(0,n,1)
    return tail/comb(totals,n)

def table1(a,b,printed):
    assert sum(a)==sum(b)==60
    chi=sum((u-v)**2/(u+v) for u,v in zip(a,b))
    p=chi_survival(chi,len(a)-1)
    ex=exact_2_by_k(a,b)
    record={"counts":[a,b],"printed_P":printed,"pearson_X2":F(chi),"pearson_P":F(p),
            "exact_conditional_Fisher_Freeman_Halton_P":F(ex),"matches_print_pearson_2dp":R2(p)==printed,
            "matches_print_exact_2dp":R2(ex)==printed}
    if len(a)==2:
        a0,a1=a
        b0,b1=b
        y=(sum(a)+sum(b))*(max(0,abs(a0*b1-b0*a1)-(sum(a)+sum(b))/2))**2/(
            sum(a)*sum(b)*(a0+b0)*(a1+b1))
        py=chi_survival(y,1)
        record["yates_X2"]=F(y)
        record["yates_P"]=F(py)
        record["matches_print_yates_2dp"]=R2(py)==printed
    return record

def hedges(m1,s1,n1,m2,s2,n2):
    df=n1+n2-2
    pooled=sqrt(((n1-1)*s1*s1+(n2-1)*s2*s2)/df)
    d=(m1-m2)/pooled
    j=exp(lgamma(df/2)-(log(df/2)/2+lgamma((df-1)/2)))
    g=j*d
    se=sqrt((n1+n2)/(n1*n2)+g*g/(2*df))
    ci=[g,g-Z95*se,g+Z95*se]
    return {"arm_n":[n1,n2],"pooled_SD":F(pooled),"SMD_CI":list(map(F,ci)),
          "SMD_CI_to_printed_precision":list(map(R2,ci)),"SE":F(se)}

tab={label:table1(*q) for label,q in t["table1_counts_arm_pairs_and_printed_P"].items()}
good=[key for key,v in tab.items() if v["matches_print_pearson_2dp"]]
unclosed=[key for key,v in tab.items() if not any(x for a,x in v.items() if a.startswith("matches_print"))]
post=t["table2"]["CBI"][4:8]
comp=hedges(post[0],post[1],L["beijing_trial_table1_n"][0],post[2],post[3],L["beijing_trial_table1_n"][1])
fixed=hedges(post[0],post[1],60,post[2],post[3],60)
assert comp["SMD_CI_to_printed_precision"]==L["beijing_trial_fig3_SMD_and_CI"]
assert fixed["SMD_CI_to_printed_precision"]!=L["beijing_trial_fig3_SMD_and_CI"]
assert sum(t["individuals_completed"])==sum(t["individuals_randomized"])-sum(t["withdrawn"])
assert {"sex","weekly_care_hours","residence","relationship"}.issubset(good)
assert {"occupation","education"}.issubset(unclosed)
assert tab["hyperlipidemia"]["pearson_P"]<.05 and tab["heart_disease"]["pearson_P"]<.05
mods={}
for k,v in t["table2"].items():
    T=v[4]-v[0]
    C=v[6]-v[2]
    mods[k]={"descriptive_T_change":F(T),"descriptive_C_change":F(C),
             "descriptive_difference_in_changes":F(T-C),"printed_group_time":v[8],
             "descriptive_minus_printed":F(T-C-v[8])}
assert max(abs(z["descriptive_minus_printed"]) for z in mods.values())<.011
end=t["registered_outcomes"]
pub=t["published_endpoints"]
registered=set(end["primary"]+end["secondary"])
published=set(pub["primary"]+pub["secondary"]+pub["process"])
pre=t["accepted_preprint_claimed_between_group"]
main=t["published_table2_arm_effects_and_time_effects"]
pubrows={
    k:{**v, **({"Time x Group": t["table2"][k][8:11]} if k in t["table2"] else {})}
    for k,v in main.items()
}
finger={k:[effect for effect, b in pubrows[k].items() if nums==b] for k,nums in pre.items()}
assert finger=={"CBI":["Group"],"HRQOL":["Time"],"SSRS":["Time"],"LEARNING":["Group"]}
xie=L["xie2024"]
xieg={k:hedges(v[0],v[1],xie["arm_n"][0],v[2],v[3],xie["arm_n"][1])
      for k,v in xie["endpoints"].items()}
assert xieg["3m"]["SMD_CI_to_printed_precision"]==xie["figure3_printed_g_and_CI"]
assert xieg["6m"]["SMD_CI_to_printed_precision"]!=xie["figure3_printed_g_and_CI"]
sc=xie["SCIDS_other_fields"]
t_from_scids={str(c):F((sc["intervention_baseline"][0]-c)/
    sqrt(sc["intervention_baseline"][1]**2/xie["arm_n"][0]+sc["control_baseline_SD"]**2/xie["arm_n"][1]))
    for c in xie["SCIDS_control_baseline_table2_table4"]}
control_scids_change={str(c):F(sc["control_6m"]-c) for c in xie["SCIDS_control_baseline_table2_table4"]}
assert abs(t_from_scids["58.76"]-sc["table4_baseline_t"])<.002
assert control_scids_change["58.76"]==sc["table5_control_6m_minus_baseline"]
cats=L["table1_guidance_by_reference"]
assert sorted(cats["Self-Guided"]+cats["Human-Supported"])==list(range(27,62))
counts=[len(cats[k]) for k in ["Self-Guided","Human-Supported"]]
assert counts==L["published_table2_guidance_counts"]
assert all(int(k) in cats["Self-Guided"] for k in L["human_delivery_comparators"])
moves=len(L["human_delivery_comparators"])
out={"beijing_table1_categorical":tab, "pearson_matches":good,"unclosed_by_checked_unadjusted_tests":unclosed,
     "trial_followup_numbers":{"randomized":t["individuals_randomized"],"finished":t["individuals_completed"],
       "withdrawal_percent":[100*k/n for k,n in zip(t["withdrawn"],t["individuals_randomized"])],
       "nominal_teams_if_all_begin_with_10":[n//t["team_size_expected_from_methods"] for n in t["individuals_randomized"]]},
     "trial_covariate_model_vs_descriptive_change_identity":mods,
     "accepted_preprint_coefficients_match_final_table2_rows":finger,
     "trial_endpoint_delta":{"only_in_registry":sorted(registered-published),"only_in_publication":sorted(published-registered),
       "relabelled_from_secondary_to_process":sorted(set(end["secondary"])&set(pub["process"]))},
      "liang2026_forest_replication":{"complete_case_sample":comp,"same_descriptives_full_randomized_sample":fixed},
     "xie2024_forest_replication":xieg,
     "xie2024_SCIDS_control_baseline_rank":{"t_values":t_from_scids,"control_changes_baseline_to_6m":control_scids_change},
     "liang2026_published_guidance_counts_and_two_label_sensitivity":{"table1_matches_table2":counts,
         "if_two_direct_human_delivery_studies_reclassified":[counts[0]-moves,counts[1]+moves]},
     "trial_learning_rate_ratio_if_log_link":list(map(lambda y:F(exp(y)),t["table2_learning_log_model"]["adjusted_log_coefficient_CI"]))}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
