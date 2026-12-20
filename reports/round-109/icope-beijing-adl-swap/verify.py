#!/usr/bin/env python3
"""Check published aggregate figures. Standard library only."""
from datetime import date
from decimal import Decimal as D, ROUND_CEILING, ROUND_HALF_UP
from pathlib import Path
import json

data = json.loads(Path(__file__).with_name("inputs.json").read_text())
w = data["wang2024"]
l = data["li_chinagp"]

def eqround(a, b):
    # Overlap of both printed values' closed rounding intervals;
    # accepts halfway points, excludes only discrepancies wider than both intervals.
    a, b = D(a), D(b)
    band = lambda x: D("0.5").scaleb(x.as_tuple().exponent)
    return abs(a-b) <= band(a) + band(b)

def nonoverlap(a,b):
    diff = abs(D(a)-D(b))
    err = D("0.5").scaleb(D(a).as_tuple().exponent) + D("0.5").scaleb(D(b).as_tuple().exponent)
    return max(D(0), diff-err)

def pct(x,n):
    return D(100)*x/n

def q2(x):
    return str(x.quantize(D(".01"), rounding=ROUND_HALF_UP))

def sd_matches(a,b):
    # Treat an identical printed SD as a full match rather than calling adjacent rounded SDs identical.
    return D(a)==D(b)

base = {}
for group, rows in w["table2_baseline"].items():
    t1 = w["baseline"][group]
    checks = {}
    for metric, (mu, sd) in rows.items():
        true_mu,true_sd = t1[metric]
        checks[metric] = {"same_label_mean_rounding_compatible":eqround(mu,true_mu),
                          "same_label_sd_matches":sd_matches(sd,true_sd),
                          "strict_same_label_mean_minimum_gap":str(nonoverlap(mu,true_mu)),
                          "matched_table1_mean_and_sd_labels": sorted(m for m,(m1,s1) in t1.items() if eqround(mu,m1) and sd_matches(sd,s1))}
    base[group] = checks

assert [base[g]["ADL"]["matched_table1_mean_and_sd_labels"] for g in ("high_I","high_C")] == [["age"],["age"]]
assert [base[g]["ADL"]["matched_table1_mean_and_sd_labels"] for g in ("all_I","all_C")] == [["ADL"],["ADL"]]

delta = {}
for source in ("baseline","table2_baseline"):
    a = {}
    for g in w[source]:
        start = D(w[source][g]["ADL"][0])
        end = D(w["table2_followup"][g]["ADL"][0])
        a[g]=end-start
    a["high_delta_I_minus_delta_C"]=a["high_I"]-a["high_C"]
    delta[source] = {k:str(v) for k,v in a.items()}
delta_intervals = {}
for source in ("baseline","table2_baseline"):
    m = D(delta[source]["high_delta_I_minus_delta_C"])
    printed_values = [w[source][g]["ADL"][0] for g in ("high_I","high_C")] + [w["table2_followup"][g]["ADL"][0] for g in ("high_I","high_C")]
    radius = sum(D("0.5").scaleb(D(v).as_tuple().exponent) for v in printed_values)
    delta_intervals[source] = [str(m-radius),str(m+radius)]
adl_all = nonoverlap(w["table2_baseline"]["all_I"]["ADL"][0],w["table2_followup"]["all_I"]["ADL"][0])

ci = {}
for k, (al,au) in w["abstract_CIs"].items():
    _, tl, tu, p = w["adjusted"][k]
    ci[k] = {
        "abstract": [al,au], "table2":[tl,tu],
        "abstract_covers_zero": D(al)<=0<=D(au), "table2_covers_zero": D(tl)<=0<=D(tu),
        "upper_sign_switch": D(au)*D(tu)<0,
        "table2_p":p}
assert sum(r["upper_sign_switch"] for r in ci.values())==2

f=w["figure1"]
flow={
    "first_reason_sum":sum(f["first_exclusion_reasons"]),
    "first_remaining_arithmetic":f["first_screened"]-f["first_excluded"],
    "first_remaining_printed":f["age_area_contact_verified"],
    "first_remaining_arithmetic_minus_printed":f["first_screened"]-f["first_excluded"]-f["age_area_contact_verified"],
    "second_reason_sum":sum(f["second_exclusion_reasons"]),
    "second_remaining_arithmetic":f["age_area_contact_verified"]-f["second_excluded"],
    "allocation_arm_sum":sum(f[g]["allocated"] for g in ("I","C")),
    "all_matched_total":sum(f[g]["matched_all"] for g in ("I","C")),
    "high_matched_total":sum(f[g]["matched_high"] for g in ("I","C")),
    "I_completed_plus_lost":f["I"]["completed"]+f["I"]["lost"],
    "C_completed_plus_lost":f["C"]["completed"]+f["C"]["lost"],
    "C_completed_then_not_matched":f["C"]["completed"]-f["C"]["matched_all"],
    "I_completed_percent":q2(pct(f["I"]["completed"],f["I"]["allocated"])),
    "C_completed_percent":q2(pct(f["C"]["completed"],f["C"]["allocated"])),
    "I_risk_breakdown_sum":f["I"]["risk_high_pre_match"]+f["I"]["one_domain_decline"]
}
assert flow["first_reason_sum"]==f["first_excluded"] and flow["second_reason_sum"]==f["second_excluded"]
assert flow["first_remaining_arithmetic_minus_printed"]==1000 and flow["second_remaining_arithmetic"]==f["allocated"]

g=w["registration_public"]
reg_days={k:(date.fromisoformat(g["posted"])-date.fromisoformat(g[k])).days for k in ("start","primary_completion","end")}
r=w["registry_age_note"]
bound=D(r["controls_before_match_n"])*(r["who_2020_lower_age"]-(D(r["controls_before_match_age_mean"])+D(".005")))/(r["who_2020_lower_age"]-r["registry_lower_age"])
bound=int(bound.to_integral_value(rounding=ROUND_CEILING))

dom={}
for name, row in l["table3"].items():
    tp,fn,fp,tn=row["cells"]
    n=tp+fn+fp+tn
    vals=[q2(pct(tp,tp+fn)),q2(pct(tn,tn+fp)),q2(pct(tp+tn,n))]
    totals=[tp+fp,tp+fn]
    rt={"n":n,"screen_reference_totals":totals,"se_sp_accuracy_round_2dp":vals,
        "table3_reproduced":vals==row["printed"],"table2_totals_match":totals==row["table2_screen_reference_totals"],
        "sample_ppv_percent":q2(pct(tp,tp+fp)),
        "screen_percent":q2(pct(totals[0],n)),"reference_percent":q2(pct(totals[1],n))}
    if name=="overall":
        denominators=[tp+fn,tn+fp,n]
        rt["abstract_exact_integer_numerators_at_table3_denominators"]=[
            [x for x in range(d+1) if q2(pct(x,d))==a] for d,a in zip(denominators,l["abstract"])]
        rt["table3_minus_abstract_percentage_points"]=[str(D(t)-D(a)) for t,a in zip(vals,l["abstract"])]
    assert n==l["n"] and rt["table3_reproduced"] and rt["table2_totals_match"]
    dom[name]=rt

print(json.dumps({
    "trial_baseline_fingerprint":base,
    "same_label_rounding_and_exact_printed_sd_total":sum(
        x["same_label_mean_rounding_compatible"] and x["same_label_sd_matches"] for group in base.values() for x in group.values()),
    "raw_adl_change_only_retrospective_arithmetic":delta,
    "raw_high_ADL_difference_in_changes_rounding_intervals":delta_intervals,
    "all_I_ADL_minimum_decline_under_rounding":str(adl_all),
    "different_interval_signs":ci,"flow":flow,"registration_days_until_posted":reg_days,
    "conditional_minimum_control_age_below_80":bound,"china_gp_table3":dom
},ensure_ascii=False,indent=2,sort_keys=True))
