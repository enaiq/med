#!/usr/bin/env python3
"""Offline audit of published gastric screening aggregates; standard library only."""
import json
from fractions import Fraction as Q
from math import comb, sqrt
from pathlib import Path

a = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
s = a["wang_sichuan"]
j = a["wang_jiaxing"]
w = Q(1, 200)

def q(x): return Q(str(x))
def f(x): return round(float(x), 10)
def r2(x): return (20000*x.numerator+x.denominator)//(2*x.denominator)/100

nall = sum(s["alln"])
groups = s["group"]
means2, sd2 = s["table2"]["mean"], s["table2"]["sd"]
gross = {"mean_fails": [], "between_only_sd_fails": [], "anova": {}}
for i, name in enumerate(groups):
    n, p = s["alln"][i], s["nPlus"][i]
    m = n-p
    for k, lab in enumerate(s["names"]):
        a1, b1 = [q(s["table3"][x][i][k]) for x in ("plusMean", "minusMean")]
        pooled_mean = (p*a1+m*b1)/n
        agg_mean, agg_sd = q(means2[i][k]), q(sd2[i][k])
        split_gap = max(Q(0), abs(a1-b1)-2*w)
        between_only_v = split_gap**2*p*m/(n*(n-1))
        if abs(pooled_mean-agg_mean)>2*w:
            gross["mean_fails"].append([name, lab, f(agg_mean), f(pooled_mean)])
        if between_only_v>(agg_sd+w)**2:
            gross["between_only_sd_fails"].append([name, lab, f(agg_sd), f(sqrt(float(between_only_v)))])

for k, lab in enumerate(s["names"]):
    ns = s["alln"]
    mu = [q(z[k]) for z in means2]
    st = [q(z[k]) for z in sd2]
    grand = sum(n*x for n,x in zip(ns,mu))/nall
    b = sum(n*(x-grand)**2 for n,x in zip(ns,mu))
    d = sum((n-1)*t*t for n,t in zip(ns,st))
    b_up = sum(ns[i]*ns[h]*(abs(mu[i]-mu[h])+2*w)**2 for i in range(len(mu)) for h in range(i+1,len(mu)))/nall
    d_lo = sum((n-1)*(t-w)**2 for n,t in zip(ns,st))
    fac = Q(nall-len(ns), len(ns)-1)
    gross["anova"][lab] = {"printed_F":s["table2"]["anova"][k], "F":f(fac*b/d),
                           "rounding_safe_upper_F":f(fac*b_up/d_lo)}
assert len(gross["mean_fails"])==10
assert len(gross["between_only_sd_fails"])==12
assert all(x["rounding_safe_upper_F"]<x["printed_F"] for x in gross["anova"].values())

moms = []
for i,name in enumerate(groups):
    for side in ("plus","minus"):
        N = s["nPlus"][i] if side=="plus" else s["alln"][i]-s["nPlus"][i]
        for t,lab in enumerate(s["targets"]):
            mu, sd = [q(s["table3"][side+field][i][t+2]) for field in ("Mean","SD")]
            k0 = s["table5"][side+"MarkerPositive"][i][t]
            c = q(s["cutoff"][t])
            # PGR is marker-positive at or below cutoff; all others above.
            k = k0 if (t==0)==(mu>c) else N-k0
            d = max(Q(0),abs(mu-c)-2*w)
            B = (sd+w)**2
            lim = {"sample":N-1,"population":N}
            max_ok = {z:int(Q(N*dof)*B/(N*d*d+dof*B)) for z,dof in lim.items()}
            if k>max_ok["sample"]:
                moms.append({"group":name,"Hp":side,"marker":lab,"n":N,"printed_threshold_crossers":k,
                    "maximum_crossers":max_ok,"printed_SD":f(sd),"minimum_sample_SD":f(sqrt(float(N*Q(k,N-k)*d*d/(N-1))))})
assert len(moms)==11 and all(z["printed_threshold_crossers"]>z["maximum_crossers"]["population"] for z in moms)

p,n = s["nPlus"][-1], s["alln"][-1]-s["nPlus"][-1]
plus_controls = sum(s["nPlus"][:-1])
all_controls = sum(s["alln"][:-1])
assert (p,n,plus_controls,all_controls)==(81,28,285,440)
outroc = {}
for t,lab in enumerate(s["targets"]):
    tp,fp = s["table5"]["plusMarkerPositive"][-1][t], s["table5"]["minusMarkerPositive"][-1][t]
    tn = n-fp
    assert tuple([r2(Q(tp,p)),r2(Q(tn,n))])==(s["table4"]["sensitivity"][t],s["table4"]["specificity"][t])
    positives_in_Hp_plus_controls = [v[t] for v in s["table5"]["plusMarkerPositive"][:-1]]
    positives_in_Hp_minus_controls = [v[t] for v in s["table5"]["minusMarkerPositive"][:-1]]
    TNplus = plus_controls-sum(positives_in_Hp_plus_controls)
    TNall = all_controls-sum(positives_in_Hp_plus_controls)-sum(positives_in_Hp_minus_controls)
    outroc[lab] = {"printed_AUC":s["table4"]["auc"][t], "CI":s["table4"]["CI"][t],
        "within_cancer_Hp_target": {"TP":tp,"FN":p-tp,"TN":tn,"FP":fp},
        "clinically_distinct_Hp_plus_controls": {"n":plus_controls,"TN":TNplus,"specificity":f(Q(TNplus,plus_controls)),
            "AUC_lower":f(Q(tp*TNplus,p*plus_controls))},
        "any_single_complete_Hp_plus_control_group_min_AUC_lower":f(min(
            Q(tp*(N-FP),p*N) for N,FP in zip(s["nPlus"][:-1],positives_in_Hp_plus_controls))),
        "all_Hp_statuses_noncancer_controls": {"n":all_controls,"TN":TNall,"specificity":f(Q(TNall,all_controls)),
            "AUC_lower":f(Q(tp*TNall,p*all_controls))}}
paired_specificities = {}
for lab,stats in outroc.items():
    t = stats["within_cancer_Hp_target"]["TN"]
    x = 27
    bivar = range(max(0,t+x-n),min(t,x)+1)
    def pbin(a,b): 
        return min(Q(1),Q(2*sum(comb(a+b,k) for k in range(min(a,b)+1)),2**(a+b)))
    v = [pbin(x-k,t-k) for k in bivar]
    paired_specificities[lab] = {"possible_exact_two_sided_P_range": [f(min(v)),f(max(v))]}

def rankcheck(pos,tot):
    n = sum(tot); p = sum(pos); non = [a-b for a,b in zip(tot,pos)]
    rank2=sum(pos[i]*(2*sum(non[:i])+non[i]) for i in range(len(pos)))
    w0=sum(k*v for k,v in enumerate(tot)); w2=sum(k*k*v for k,v in enumerate(tot))
    t1=sum(k*v for k,v in enumerate(pos))
    chi=(Q(t1)-Q(p*w0,n))**2/(Q(p,n)*(1-Q(p,n))*(w2-Q(w0*w0,n)))
    p_pearson=sum((Q(x)-Q(p*T,n))**2/(T*Q(p,n)*(1-Q(p,n))) for T,x in zip(tot,pos))
    TP,FN,TN,FP=sum(pos[1:]),pos[0],non[0],sum(non[1:])
    return {"N":n,"positive_n":p,"AUC":f(Q(rank2,2*p*(n-p))),
            "linear_by_linear_X2":f(chi*Q(n-1,n)), "pearson_X2_df2":f(p_pearson),
            "TP":TP,"FN":FN,"TN":TN,"FP":FP,"PPV":f(Q(TP,TP+FP)),
            "specificity":f(Q(TN,TN+FP)),"sensitivity":f(Q(TP,TP+FN))}
def pbin(a,b):
    return min(Q(1),Q(2*sum(comb(a+b,k) for k in range(min(a,b)+1)),2**(a+b)))
def paired(n,a,b):
    pref = [pbin(a-k,b-k) for k in range(max(0,a+b-n),min(a,b)+1)]
    return [float(min(pref)), float(max(pref))]

jiaxing = {name:{label:rankcheck(r[label],r["tot"]) for label in ("ca","ag")} for name,r in j.items()}
jiaxing["paired"] = {
    "ca_sensitivity_exact_P_bounds":paired(12,11,11),
    "ca_specificity_exact_P_bounds":paired(564,381,335),
    "atrophy_sensitivity_exact_P_bounds":paired(201,112,160),
}
p2=lambda k,n: f(Q(100*k,n))
out = {"sichuan": {"binary_ROC_target_fingerprint":outroc, "combined_on_81_28": [f(Q(61,81)),f(Q(27,28))],
                   "paired_specificity_exact_comparison_if_same_28": paired_specificities,
                   "threshold_moment_violations":moms, "table2_vs_3":gross,
                   "low_grade_percent": {"Hp_in_low_grade_if_n112":p2(86,112),"Hp_if_printed_text_n115":p2(86,115),
                      "table5_PGR_using_n86": [p2(71,86),p2(15,86)],"using_adjacent_n83":[p2(71,83),p2(15,83)]}},
       "jiaxing":jiaxing}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
