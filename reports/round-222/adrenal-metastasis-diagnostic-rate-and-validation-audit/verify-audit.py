#!/usr/bin/env python3
"""Offline R222 arithmetic on published clinical aggregate evidence."""
import itertools
import json
from fractions import Fraction as F
from pathlib import Path

d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
L=d["liu_2025"]
B=d["zhu_2026"]
half=F("0.05")
axes=("se","sp","acc","ppv","npv")


def r(x):
    return round(float(x),10)


def match(x, val):
    return x is not None and abs(x-F(val)) <= half


def p(t,n):
    return F(100*t,n) if n else None


def opt(n, value):
    return [k for k in range(n+1) if match(p(k,n),value)]


def matrix_rates(t, u, P, N):
    return (p(t,P),p(u,N),p(t+u,P+N),p(t,t+N-u),p(u,u+P-t))


def initial_candidates(v, cap=180):
    return next((k,n) for n in range(1, cap+1) for k in opt(n,v))


def full_rows(P,N,vals):
    return [(tp,P-tp,tn,N-tn) for tp in opt(P,vals[0]) for tn in opt(N,vals[1])
            if match(p(tp+tn,P+N),vals[2])]


P,N=L["adrenal_metastases"],L["benign_lesions"]
assert P+N==L["n"]
want=tuple(L["combined_rates"][k] for k in axes)
published_pair=[(t,P-t,u,N-u) for t in opt(P,want[0]) for u in opt(N,want[1])]
assert published_pair==[(100,0,56,4)]
lk=published_pair[0]
actual=matrix_rates(lk[0],lk[2],P,N)
liuposs=[]
for ps in range(1,P+1):
    for ns in range(1,N+1):
        for tp in opt(ps,want[0]):
            for tn in opt(ns,want[1]):
                if all(match(x,v) for x,v in zip(matrix_rates(tp,tn,ps,ns),want)):
                    liuposs.append((tp,ps-tp,tn,ns-tn))
assert liuposs==[(15,0,14,1),(30,0,28,2),(45,0,42,3),(60,0,56,4),(61,0,56,4)]
keep=max(sum(x) for x in liuposs)
assert keep==121
assert opt(L["n"], want[2])==[]
ppv_at_zero_fn_fixed_tp=[k for k in range(N+1) if match(p(P,P+k),want[3])]
assert ppv_at_zero_fn_fixed_tp==[]

counts=(B["training_AM_LPA"],B["internal_AM_LPA"],B["external_AM_LPA"])
assert list(map(sum,zip(*counts)))==B["total_AM_and_LPA"]
assert B["pathologically_confirmed_AM"]+B["clinically_imaging_classified_AM"]==B["total_AM_and_LPA"][0]
Z={}
for group, cn in zip(("internal","external"),counts[1:]):
    assert B["abstract_ctv"][group]==[B["table2_lr_auc"][group]["CTV"]]+B["table3_lr_se_sp_acc"][group]["CTV"]
    parsed={}
    for k, vals in B["table3_lr_se_sp_acc"][group].items():
        s,c,a=map(F, vals)
        rec={}
        for polarity,(P0,N0) in zip(("AM","LPA"),[cn,cn[::-1]]):
            w=(P0*s+N0*c)/(P0+N0)
            rec[polarity]={"same_point_matrices":full_rows(P0,N0,vals),
                           "weighted_center":r(w),"weighted_cell":[r(w-half),r(w+half)],
                           "accepts_equal_weight_fixed_prevalence_averages":abs(w-a)<=2*half}
        parsed[k]={"reported_se_sp_acc":vals,"by_positive_class":rec,"accuracy_possible_counts":opt(sum(cn),vals[2])}
    Z[group]=parsed
assert Z["internal"]["CTU"]["by_positive_class"]["LPA"]["same_point_matrices"]==[(54,6,47,4)]
assert Z["internal"]["CTV"]["by_positive_class"]["LPA"]["same_point_matrices"]==[(56,4,47,4)]
ep,en=B["external_AM_LPA"]
extctu=B["table3_lr_se_sp_acc"]["external"]["CTU"]
convex_gap=F(extctu[2])-half-max(F(v)+half for v in extctu[:2])
perms=[list(v) for v in itertools.permutations(extctu) if any(full_rows(a,b,v) for a,b in [(ep,en),(en,ep)])]
assert convex_gap==F("2.70") and perms==[]
for key, k_correct in (("CTU",49),("CTA",50),("CTV",51)):
    assert Z["external"][key]["accuracy_possible_counts"]==[k_correct]

s,c,a=B["table3_lr_se_sp_acc"]["external"]["CTV"]
tp_min,Pmin=initial_candidates(s)
tn_min,Nmin=initial_candidates(c)
assert (tp_min,Pmin,tn_min,Nmin)==(58,67,29,32)
assert all(match(x,y) for x,y in zip(matrix_rates(tp_min,tn_min,Pmin,Nmin),(s,c,a)))
assert sum((ep,en)) < Pmin+Nmin
assert initial_candidates(extctu[0])==(49,60)
pmin100=F("99.95")/100
smin=F("93.25")/100
smax=F("93.35")/100
vmin=F("93.75")/100
vmax=F("93.85")/100
def inferred_ppv_prevalence(v,fpr,se):
    return v*fpr/(se*(1-v)+v*fpr)
ppv_band=[r(100*inferred_ppv_prevalence(vmin,1-smax,1)),r(100*inferred_ppv_prevalence(vmax,1-smin,pmin100))]
res={
    "axis":"TP / FN / TN / FP",
    "liu_2025":{
        "full_Se_Sp_implied":published_pair,
        "full_percent_Se_Sp_Acc_PPV_NPV":[r(x) for x in actual],
        "find_accuracy_96_7_at_160":opt(160,want[2]),
        "find_FP_for_93_8_PPV_with_100_TP":ppv_at_zero_fn_fixed_tp,
        "all_five_rate_subcohort_fits_in_published_bounds":liuposs,
        "same_N60_subcohort_fits":[x for x in liuposs if x[2]+x[3]==60],
        "largest_subcohort_compatible_with_all_five":keep,
        "min_outside_same_case_set_assumption":L["n"]-keep,
        "prevalence_percent_when_ppv_se_sp_share_ordinary_weight":ppv_band,
    },
    "zhu_2026":{
        "by_table3":Z,
        "external_ctu_conservative_min_accuracy_excess_pp":r(convex_gap),
        "external_ctu_column_permutations_compatible_with_full_margins":perms,
        "external_ctu_min_fraction_for_published_sensitivity":[49,60],
        "external_ctv_min_Se_fraction":[tp_min,Pmin],
        "external_ctv_min_Sp_fraction":[tn_min,Nmin],
        "external_ctv_min_any_one_matrix_N_for_all_three_rates":Pmin+Nmin,
        "external_ctv_min_matrix":[tp_min,Pmin-tp_min,tn_min,Nmin-tn_min],
    }
}
print(json.dumps(res,ensure_ascii=False,sort_keys=True,indent=2))
