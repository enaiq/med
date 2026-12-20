#!/usr/bin/env python3
"""Offline arithmetic on printed aggregates and one explicitly synthetic control."""
from decimal import Decimal
from fractions import Fraction
from json import dumps, loads
from math import erfc, log, sqrt
from pathlib import Path
from statistics import NormalDist

DATA=loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))

def frac(x): return Fraction(str(x))
def fit(k,n,p,d=1):
    half=Fraction(1,2*10**d)
    return frac(p)-half <= Fraction(100*k,n) < frac(p)+half
def invert(n,p,d=1): return [k for k in range(n+1) if fit(k,n,p,d)]
def pct(k,n): return round(100*k/n,8)
def holm(ps):
    S=sorted((Decimal(str(p)),i) for i,p in enumerate(ps))
    prev=Decimal(0); out=[None]*len(S)
    for j,(p,i) in enumerate(S):
        prev=max(prev,min(Decimal(1),p*(len(S)-j)))
        out[i]=float(prev)
    return out

P=DATA["mother"]; A=P["late_pathology_assessed"]; F=P["late_pathology_favorable"]; C=P["late_pathology_complete"]
assert sum(P["randomized"])==256 and sum(P["full_protocol"])==222
assert A==119 and F==33 and C==16
assert invert(A,P["late_pathology_favorable_print_pct"])==[F] and invert(A,P["late_pathology_complete_print_pct"])==[C]
assert invert(P["randomized"][0],P["late_pathology_print_pct"])==[]
p=holm(P["mid_subgroup_N2_nominal_p"])
assert p==[.088,.088]
grid=[[invert(n,obj) for obj in arm] for n,arm in zip(P["randomized"],P["terminal_10y_arms"])]
together=[[sum((a[0],b[0])) for a,b in zip(*grid)][i] for i in range(len(P["terminal_10y_endpoints"]))]
assert all(fit(k,256,x,d) for k,x,d in zip(together,P["terminal_10y_total"],P["terminal_10y_total_print_digits"]))
assert grid[0][4][0]>grid[0][0][0]
trial={"full_protocol_n":sum(P["full_protocol"]), "assessed_n128_raw_pct":pct(A,128),
       "raw_FPR_in_assessed":pct(F,A),"raw_CR_in_assessed":pct(C,A),"raw_CR_among_FPR":pct(C,F),
       "mid_cN2_illustrated_two_test_Holm":p,"crude_grid_10y_not_KM_recovery":grid,
       "crude_grid_totals_compatible":together,
       "experimental_DMFS_minus_OS_if_both_crude_success_counts":grid[0][4][0]-grid[0][0][0]}

R=DATA["follow_up_registration"]
pub=R["printed_by_role"]; reg=R["confirmed_public_title_by_role"]
assert set(pub.values())==set(reg.values()) and all(pub[k]!=reg[k] for k in pub)
registr={"roles":list(pub),"printed_numbers":list(pub.values()),"official_title_numbers":list(reg.values()),"crosswalk_is_permutation":[list(pub.values()).index(i) for i in reg.values()]}

W=DATA["wu"]; pools=[W["enrolled"],W["eligible_started"],W["imaging_evaluable"],W["postoperative_path_evaluable"]]
wc={str(n):[invert(n,x) for x in W["pathology_mpr_pcr"]] for n in pools}
assert wc["73"]==[[44],[25]] and wc["82"]==[[],[]] and invert(78,W["imaging_ORR"])==[53]
den={"pathology_inversions_MPR_pCR":wc,"imaging_ORR_53_over_78":pct(53,78),
     "recoverable_pathology_pcts":[pct(44,73),pct(25,73)],
     "different_counts_each_nominal_stage":pools}
S=DATA["synthetic_survival_counterexample"]
alln=sum(S["sizes_in_each_arm"].values()); allsurv=sum(S["survivors_in_each_arm"].values())
counter={"name":"synthetic latent subgroups in two identical hypothetical arms",
         "each_arm_survival_pct":pct(allsurv,alln),"selected_favorable_pct":pct(28,33),
         "selected_unfavorable_pct":pct(32,86)}
assert alln==128 and counter["each_arm_survival_pct"]==50.0
z=DATA["zhao"]; hr,l,u,printed=z["OS"]; assert z["OS"]==z["DMFS"]
se=log(u/l)/(2*NormalDist().inv_cdf(.975)); pp=erfc(abs(log(hr))/se/sqrt(2))
out={"registration":registr,"main_trial":trial,"wu":den,
     "zhao_two_exact_printed_estimates":{"same":True,"wald_P_ordinary_width_check":round(pp,8),"printed_P":printed},
     "noncausal_response_comparison_control":counter}
print(dumps(out,ensure_ascii=False,indent=2))
