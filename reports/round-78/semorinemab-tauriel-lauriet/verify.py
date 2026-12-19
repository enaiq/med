#!/usr/bin/env python3
"""Arithmetic and two-co-primary check for the public semorinemab trials."""
import json
from pathlib import Path
from fractions import Fraction as F

d=json.loads(Path(__file__).with_name("inputs.json").read_text())
t,l=d["tauriel"],d["lauriet"]


def qq(x):
    return F(str(x))


def rounded(n,d):
    x=F(1000*n,d)+F(1,2)
    return float(F(x.numerator//x.denominator,10))


def inverse_num(n,p):
    return [c for c in range(n+1) if rounded(c,n)==p]


def inverse_denom(n,p):
    # A nonzero displayed one-decimal percentage implies
    # N <= 100*n/(p-0.05), hence the search is exhaustive.
    m=int(100*n/(qq(p)-F(1,20)))
    return [u for u in range(n,m+1) if rounded(n,u)==p]


def reduction_bounds(a,b):
    # Absolute signed change contrast divided by placebo change, negative sign
    # used for cognition/functional reductions, first with absolute decimal rounding margins.
    a,b=qq(a),qq(b)
    vals=[100*(bb-aa)/bb for aa in [a-F(1,200),a+F(1,200)]
          for bb in [b-F(1,200),b+F(1,200)]]
    return min(vals),max(vals)


out={"tauriel":[],"lauriet":[]}
assert t["abstract_printed_n"]==t["safety_n"]
assert sum(t["safety_n"])==441
assert sum(t["clin_mitt_n"])==422
assert sum(t["registry_cdr_week73_observed_n"])==369
for i,arm in enumerate(t["columns"]):
    n,pct,num,printed=t["safety_n"][i],t["abstract_pct"][i],t["table2_any_ae_n"][i],t["table2_any_ae_pct"][i]
    registered=t["registry_primary_safety_pct_double_blind_arms"][i]
    assert pct==registered and rounded(num,n)==printed
    inv=inverse_denom(n,pct)
    assert not inv
    registered_candidates=inverse_num(n,registered)
    assert len(registered_candidates)==1
    right=rounded(t["table2_serious_ae_n"][i],n)
    assert right==t["table2_serious_ae_pct"][i]
    out["tauriel"].append({"arm":arm,"printed_n_equals_arm_size":n,"abstract_pct":pct,
                           "table2_any_ae":{"n":num,"pct":printed},
                           "abstract_n_as_events_compatible_denominators":inv,
                           "registry_any_ae_pct":registered,"registry_inferred_n":registered_candidates[0],
                           "registered_inferred_events_minus_table2":registered_candidates[0]-num,
                           "table2_serious_events_passing_control":t["table2_serious_ae_n"][i]})
out["table2_rounding_conflicts"]=[]
for x in t["table2_fixed_denominator_mismatches"]:
    n=t["safety_n"][x["arm_index"]]
    a=rounded(x["count"],n)
    assert a!=x["printed_pct"]
    out["table2_rounding_conflicts"].append(dict(x,denom=n,recomputed_pct=a))
z=t["table1_non_hispanic_white_arm_index_1"]
out["table1_white_row"]={"arm_size":t["clin_mitt_n"][1],"count":z["count"],"printed_pct":z["printed_pct"],
                        "recomputed_pct":rounded(z["count"],t["clin_mitt_n"][1]),
                        "any_integer_denom_for_print_pair":inverse_denom(z["count"],z["printed_pct"])}
assert not out["table1_white_row"]["any_integer_denom_for_print_pair"]
for row in l["co_primary"]:
    a,b=map(qq,row["change"])
    delta=qq(row["contrast"])
    assert abs(a-b-delta)<=F(3,200)
    lo,hi=reduction_bounds(a,b)
    assert lo <= qq(row["reduction_pct"])+F(1,20) and hi >= qq(row["reduction_pct"])-F(1,20)
    assert (row["ci"][0]<=0<=row["ci"][1]) == (row["p"]>=.05)
    out["lauriet"].append({"endpoint":row["endpoint"],"week":row["week"],"cohorts":row["cohorts"],
                           "observed_n":row["observed_n"],"contrast":row["contrast"],"ci":row["ci"],"p":row["p"],
                           "printed_reduction_pct":row["reduction_pct"],"recomputed_reduction_pct_range":[float(lo),float(hi)]})
for e,w,n,r in zip(l["safety_event_pct"],l["columns"],l["safety_n"],l["safety_event_n"]):
    assert e==rounded(r,n),w
out["both_coprimary_nominal_p_less_than_0_05"]={str(w):all(k["p"]<.05 for k in l["co_primary"] if k["week"]==w) for w in (49,61)}
print(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
