#!/usr/bin/env python3
"""Offline reproduction from already published aggregate diagnostic summaries."""
import json
from fractions import Fraction as F
from itertools import product
from math import comb, sqrt
from pathlib import Path

D = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
g, z, l, y = (D[k] for k in ("guideline", "zhang", "li", "yang"))

def rd(q):
    q = str(q)
    return F(1, 2 * 10**len(q.partition(".")[2]))

def fits(value, print_value):
    return abs(value - F(print_value)) <= rd(print_value)

def numerators(n, print_percent):
    p = F(print_percent)
    delta = rd(print_percent)
    lower, upper = n*(p-delta)/100, n*(p+delta)/100
    first = -((-lower.numerator)//lower.denominator)
    last = upper.numerator//upper.denominator
    return list(range(max(0, first), min(n,last)+1))

def table(t):
    return [t[k] for k in ("tp","fn","tn","fp")]

def rates(t):
    a,b,c,d = table(t)
    se, sp, ppv, npv = F(a,a+b), F(c,c+d), F(a,a+d), F(c,c+b)
    return dict(se=100*se,sp=100*sp,ppv=ppv,npv=npv,youden=se+sp-1)

def kappa(t):
    a,b,c,d = table(t)
    n=a+b+c+d
    E=(a+b)*(a+d)+(c+d)*(c+b)
    return F(n*(a+c)-E,n*n-E)

def pearson_independent(proposed_n, index_positive, comparator_positive):
    a,b = index_positive,proposed_n-index_positive
    c,d = comparator_positive,proposed_n-comparator_positive
    return F((a+b+c+d)*(a*d-b*c)**2,(a+b)*(c+d)*(a+c)*(b+d))

def exact_paired_range(n, left, right):
    ps={}
    for both in range(max(0,left+right-n),min(left,right)+1):
        l_only,r_only=left-both,right-both
        m=l_only+r_only
        ps[m]=min(F(1),F(2*sum(comb(m,j) for j in range(min(l_only,r_only)+1)),2**m))
    return {"discordant_count_range":[min(ps),max(ps)],
            "two_sided_exact_p_range":[float(min(ps.values())),float(max(ps.values()))]}

def metric_export(t):
    r=rates(t)
    return {k:{"recalculated":float(v),"printed":t[k],"matches_last_place":fits(v,t[k])} for k,v in r.items()}

out={}
out["2025_consensus_mini_cog"]={
    "printed_mci_triplet_auc_sensitivity_specificity":g["mini_cog_figure"],
    "underlying_published_subgroups":{k:g[k] for k in ("meta_dementia","meta_mci","meta_combined")},
    "cited_meta_mci_sensitivity_and_specificity_match":g["mini_cog_figure"][1:]==[g["meta_mci"]["se"],g["meta_mci"]["sp"]],
    "cited_meta_auc_matches_dementia_not_mci":F(g["mini_cog_figure"][0])==F(g["meta_dementia"]["auc"]) and g["meta_mci"]["auc"] is None
}
combined={k:sum(t[k] for t in g["meta_published_mci_aggregate"].values()) for k in ("tp","fn","tn","fp")}
out["2025_consensus_mini_cog"]["simple_marginal_check_not_meta_refit"]={
    "n":sum(table(combined)), "sensitivity_pct":float(rates(combined)["se"]), "specificity_pct":float(rates(combined)["sp"])}
t=g["thai_original"]
f=g["meta_published_mci_aggregate"]["thailand"]
o1=dict(tp=t["table1_mc1"]["true_positive"],fn=t["nmild"]-t["table1_mc1"]["true_positive"],
        fp=t["table1_mc1"]["false_positive"],tn=t["ncn"]-t["table1_mc1"]["false_positive"])
o2=dict(tp=t["table1_mc2"]["true_positive"],fn=t["nmild"]-t["table1_mc2"]["true_positive"],
        fp=t["table1_mc2"]["false_positive"],tn=t["ncn"]-t["table1_mc2"]["false_positive"])
out["thai_input_check"]={
    "table1_mc1_sensitivity_pct":float(rates(o1)["se"]), "table1_mc1_specificity_pct":float(rates(o1)["sp"]),
    "meta_figure2_reference33_false_positive":f["fp"], "primary_table1_false_positive":o1["fp"],
    "meta_figure2_reference33_specificity_pct":float(rates(f)["sp"]),
    "table2_mc1_integer_se_numerators":numerators(t["nmild"],t["table2_mc1"]["se"]),
    "table2_mc1_integer_sp_numerators":numerators(t["ncn"],t["table2_mc1"]["sp"]),
    "table2_mc2_positive_control":all(fits(rates(o2)[k],t["table2_mc2"][k]) for k in ("se","sp"))
}
x={}
for label in ("normal","mci"):
    group=z[label]
    x[label]={"n":group["n"],"text_stable_then_decline":group["text_stable_decline"]}
    for test in ("mini_cog","ad8"):
        t=group[test]; a,b,c,d=table(t); k=kappa(t)
        x[label][test]={"derived_stable_then_decline":[c+d,a+b],"kappa":float(k),
                        "print":t["published_kappa"],"matches_last_place":fits(k,t["published_kappa"])}
out["hangzhou_followup"]={
    "baseline":{j:sum(table(t)) for j,t in z["baseline"].items()},
    "baseline_metrics":{j:metric_export(t) for j,t in z["baseline"].items()},
    "reconciled_ad8_youden_using_rounded_components":float((F(z["baseline"]["ad8"]["se"])+F(z["baseline"]["ad8"]["sp"]))/100-1),
    "followup_n":z["n_followup"], "initial_excluded_and_baseline_close":z["n_enrolled"]-z["n_dementia_excluded"]==z["n_baseline_analyzed"],
    "followup_groups":x,
    "common_reference_rows_match":{j:x[j]["mini_cog"]["derived_stable_then_decline"]==x[j]["ad8"]["derived_stable_then_decline"] for j in x}
}
out["cangzhou"]={
 "by_index":{j:metric_export(l[j]) for j in ("mini_cog","mmse")},
 "analysed_mci_n":l["groups_final"][0],"analysed_non_mci_n":l["groups_final"][1],
 "printed_unpaired_test":l["printed_test"],
 "unpaired_pearson_sensitivity_chi2":float(pearson_independent(l["groups_final"][0],l["mini_cog"]["tp"],l["mmse"]["tp"])),
 "unpaired_pearson_specificity_chi2":float(pearson_independent(l["groups_final"][1],l["mini_cog"]["tn"],l["mmse"]["tn"])),
 "conditional_exact_mcnemar_sensitivity":exact_paired_range(l["groups_final"][0],l["mini_cog"]["tp"],l["mmse"]["tp"]),
 "conditional_exact_mcnemar_specificity":exact_paired_range(l["groups_final"][1],l["mini_cog"]["tn"],l["mmse"]["tn"])
}

def age_moments(j):
    n=j["n"]; groups=j["strata"]
    bar=sum(k*F(m) for k,m,s in groups)/n
    lo=sum(k*(F(m)-rd(m)) for k,m,s in groups)/n
    hi=sum(k*(F(m)+rd(m)) for k,m,s in groups)/n
    var=sum((k-1)*F(s)**2+k*(F(m)-bar)**2 for k,m,s in groups)/(n-1)
    p=F(j["table1"][0]); pad=rd(j["table1"][0])
    return {"reported_text_mean_sd":j["text"],"table1_mean_sd":j["table1"],
            "reported_text_education_mean_sd":j["education_text"],"table1_education_mean_sd":j["education_table1"],
            "stratum_sum_n":sum(k for k,m,s in groups),"stratum_weighted_mean":float(bar),
            "stratum_rounding_envelope":[float(lo),float(hi)],"table1_rounding_overlaps":not (hi<p-pad or lo>p+pad),
            "pooled_stratum_sd_nominal":sqrt(var)}
out["cangzhou"]["cross_sectional_moments"]={
    k:age_moments(j) for k,j in l["age_groups"].items()}
out["cangzhou"]["cross_sectional_moments"]["table1_age_p_print"]=l["age_table1_p"]

single={}
for d in (y["n_dem_estimation_prose"],y["n_dem_baseline"]):
    n=y["n_total"]-d
    by={}
    for j,t in y["table2"].items():
        se,sp=numerators(d,t["se"]),numerators(n,t["sp"])
        by[j]={"se_compatible_n":se,"sp_compatible_n":sp}
        if len(se)==1:
            tp=se[0]; fp=t["n_positive"]-tp; tn=n-fp
            by[j]["using_published_sensitivity_and_screen_positive_total"]={
                "diagnostic_counts":[tp,d-tp,tn,fp],
                "specificity_pct":float(F(100*tn,n)),
                "matches_printed_sp":fits(F(100*tn,n),t["sp"]),
                "ppv_pct":float(F(100*tp,t["n_positive"])),
                "npv_pct":float(F(100*tn,y["n_total"]-t["n_positive"]))
            }
    single[str(d)]=by
mm=[]
m=y["table2"]["mini_cog"]; N=y["n_total"]
for p in range(1,N):
    n=N-p
    for tp in numerators(p,m["se"]):
        tn=n-m["n_positive"]+tp
        if tn in numerators(n,m["sp"]):
            mm.append({"dementia_n":p,"nondementia_n":n,"true_positive":tp,"true_negative":tn})
pairs={}
for j,t in y["pairs"].items():
    a,b=j.split("+")
    d=y["n_dem_baseline"]; n=y["n_control_baseline"]
    p1,p2,s1,s2=(F(x) for x in (t[0],t[2],t[1],t[3]))
    original=y["table2"]
    svals={x:numerators(d,original[x]["se"])[0] for x in (a,b)}
    serial,parallel=numerators(d,t[0]),numerators(d,t[2])
    pairs[j]={"serial_true_positive":serial, "parallel_true_positive":parallel,
              "case_count_inclusion_exclusion_closes": any(x1+x2==sum(svals.values()) for x1 in serial for x2 in parallel),
              "specificity_sum_gap_percentage_points":float(s1+s2-F(original[a]["sp"])-F(original[b]["sp"])),
              "printed_pp_compatible_with_equal_specificity_sum":abs(s1+s2-F(original[a]["sp"])-F(original[b]["sp"]))<=F(".020")}
ppv=y["serial_ppv_mmse_ad8"]
out["zhejiang_dementia_reference"]={
    "two_printed_reference_denominators":single,
    "mini_cog_all_full_n_2015_compatibilities":mm,
    "pairs_sensitivity_and_specificity_inclusion_exclusion":pairs,
    "serial_ppv_ci_is_reversed_and_entirely_above_point":F(ppv["ci"][0])>F(ppv["ci"][1])>F(ppv["point"]),
    "same_mini_cog_triplet_in_2021_hospital_citation":y["downstream_triplet"]==[m["auc"],m["se"],m["sp"]]}
cases=[]
for r, clock in product(range(4),(0,2)):
    original=(r==0 or (r in (1,2) and clock==0))
    canonical=r+clock<=2
    widened=r+clock<=3
    assert original==canonical
    if original!=widened:
        cases.append({"delayed_recall":r,"clock_score":clock,"total":r+clock})
out["score_rules"]={"logical_input_patterns_checked":8,"extra_patterns_at_historical_wider_boundary":cases}
assert out["hangzhou_followup"]["initial_excluded_and_baseline_close"]
assert out["hangzhou_followup"]["followup_groups"]["mci"]["mini_cog"]["matches_last_place"]
assert all(j["case_count_inclusion_exclusion_closes"] for j in pairs.values())
assert mm==[{"dementia_n":444,"nondementia_n":1571,"true_positive":389,"true_negative":1340}]
print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
