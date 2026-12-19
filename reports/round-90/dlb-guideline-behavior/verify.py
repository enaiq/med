#!/usr/bin/env python3
"""Recompute printed published aggregates using Python's standard library."""
import json
import math
from decimal import Decimal as D
from pathlib import Path

A = json.loads((Path(__file__).parent/"inputs.json").read_text())

def window(x):
    val = D(x)
    half = D("0.5").scaleb(val.as_tuple().exponent)
    return (val-half, val+half)

def gap(a,b):
    return max(D(0), a[0]-b[1], b[0]-a[1])

def ci_midpoint(row):
    center,lo,hi = map(window,row)
    mid = ((lo[0]+hi[0])/2,(lo[1]+hi[1])/2)
    return {"printed":row,"printed_midpoint":str((D(row[1])+D(row[2]))/2),"min_centering_gap":str(gap(center,mid))}

def rank(a,b,p):
    n,m,N = sum(a),sum(b),sum(a)+sum(b)
    U = sum(a[i]*(sum(b[:i])+b[i]/2) for i in range(len(a)))
    ties = sum((x+y)**3-x-y for x,y in zip(a,b))
    sd = math.sqrt(n*m/12*(N+1-ties/(N*(N-1))))
    delta = abs(U-n*m/2)
    p0 = math.erfc(delta/sd/math.sqrt(2))
    p1 = math.erfc(max(0,delta-0.5)/sd/math.sqrt(2))
    return {"n":[n,m],"U":U,"published_P":p,"uncorrected_normal_P":round(p0,9),
            "continuity_corrected_normal_P":round(p1,9), "truncated_uncorrected_P_3dp":math.floor(p0*1000)/1000}

def table(placebo,active):
    return [sum(active[:3]),sum(active[3:]),sum(placebo[:3]),sum(placebo[3:])]

def re_or(tables):
    logs = [math.log(a*d/(b*c)) for a,b,c,d in tables]
    vars_ = [sum(1/k for k in t) for t in tables]
    w = [1/v for v in vars_]
    mu_fix = sum(y*z for y,z in zip(logs,w))/sum(w)
    q = sum(z*(y-mu_fix)**2 for y,z in zip(logs,w))
    tau = max(0, (q-len(w)+1)/(sum(w)-sum(z*z for z in w)/sum(w)))
    w2 = [1/(v+tau) for v in vars_]
    mu = sum(y*z for y,z in zip(logs,w2))/sum(w2)
    se = math.sqrt(1/sum(w2))
    return {"arm_counts_active_improved_other_placebo_improved_other":tables,
            "study_ODDS_ratios":[round(math.exp(y),9) for y in logs],"Q":round(q,9),
            "I2_percent":round(100*max(0,(q-len(w)+1)/q),9),
            "DL_tau_sq":round(tau,9),"random_effects_OR_CI":[round(math.exp(z),9) for z in (mu,mu-1.96*se,mu+1.96*se)]}

out={}
out["Chinese_reference_65_direction"] = {k:{"DLB_scrutiny_source_order":"active, placebo, reported contrast, limits, P",
    "published_source":v,"arithmetic_active_minus_placebo_from_rounded_arms":round(v[0]-v[1],1),
    "printed_CI_crosses_zero":v[3]<0<v[4]} for k,v in A["emre_week24_NPI_change"].items()}
out["Stinton_WMD_symmetry"]={k:ci_midpoint(v) for k,v in A["stinton_WMD_CI"].items()}
out["duplicated_NPI4_CI"] = A["stinton_WMD_CI"]["NPI4_pooled"][1:] == A["stinton_WMD_CI"]["NPI4_donepezil"][1:]
out["phase_III"]={**A["phase_III_12wk"],"FAS_total":sum(A["phase_III_12wk"]["FAS"]),
    "randomized_total":sum(A["phase_III_12wk"]["randomized_and_safety"]),
    "joint_criterion_met_at_unadjusted_0_05":[all(v<.05 for v in t) for t in zip(A["phase_III_12wk"]["MMSE_nominal_P"],A["phase_III_12wk"]["NPI2_nominal_P"])]}
out["phase_IV_weight_SD"]={k:{"original_then_pooled":v, "signed_SD_difference_kg":str(D(v[1][1])-D(v[0][1])),
    "min_gap_beyond_rounding_kg":str(gap(window(v[0][1]),window(v[1][1])))} for k,v in A["phase_IV_baseline_weight"].items()}
out["phase_IV_rank_tests"]={k:rank(*v) for k,v in A["phase_IV_rank_counts_placebo_active_P"].items()}
d = A["CIBIC_plus_dichotomy"]
out["pooled_CIBIC_plus_binary_positive_control"] = re_or([table(d["phase_II_placebo"],d["phase_II_10mg"]),
    table(*A["phase_IV_rank_counts_placebo_active_P"]["global_CIBIC_plus"][:2])])
assert [round(x,2) for x in out["pooled_CIBIC_plus_binary_positive_control"]["random_effects_OR_CI"]] == d["forest_OR_CI_2dp"]
assert all(x["published_P"]==x["truncated_uncorrected_P_3dp"] for x in out["phase_IV_rank_tests"].values())
assert out["duplicated_NPI4_CI"] and D(out["Stinton_WMD_symmetry"]["NPI4_pooled"]["min_centering_gap"]) == D("1.43")
assert all(x["n"]==[76,74] for x in out["phase_IV_rank_tests"].values())
print(json.dumps(out,ensure_ascii=False,indent=2))
