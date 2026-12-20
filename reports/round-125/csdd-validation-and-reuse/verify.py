#!/usr/bin/env python3
"""Recompute bounds from published aggregate values; no external packages."""
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

x = json.loads(sys.argv[1] if len(sys.argv) == 2 else Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))


def rnd(x, places=9):
    return round(x, places)


def abs_t(delta, s1, s2, n1, n2, pooled=False):
    if pooled:
        se2 = ((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / (n1 + n2 - 2) * (1 / n1 + 1 / n2)
    else:
        se2 = s1**2 / n1 + s2**2 / n2
    return delta / math.sqrt(se2)


def contains(interval, value, epsilon):
    return interval[0] <= value + epsilon and interval[1] >= value - epsilon


def mean_counts(mean_string, n):
    # Closed rounding interval includes ties as a tolerance in the published value's favour.
    mu = F(mean_string)
    h = F(1, 2 * 10 ** len(mean_string.partition(".")[2]))
    return [k for k in range(math.ceil((mu-h)*n), math.floor((mu+h)*n) + 1)
            if k >= 0]


def k_from_percentage(value, n):
    p = F(value) / 100
    h = F(1, 200 * 10**len(value.partition(".")[2]))
    return [k for k in range(n+1) if p-h <= F(k, n) <= p+h]


l = x["liu2026"]
n1, n2 = l["capacities_group_sizes"]
assert n1 + n2 == l["abstract_n"] and n2 == l["event_n"]
table1 = []
for key, m1, s1, m2, s2, printed in l["continuous_table1"]:
    d = abs(m1-m2)
    w = [abs_t(d-.01, s1+.005, s2+.005, n1, n2),
         abs_t(d+.01, s1-.005, s2-.005, n1, n2)]
    p = [abs_t(d-.01, s1+.005, s2+.005, n1, n2, True),
         abs_t(d+.01, s1-.005, s2-.005, n1, n2, True)]
    # Welch upper bound monotone in n. Pooled case checked for every pair,
    # including both complete groups, with printed moments held in their intervals.
    max_p = max(abs_t(d+.01, s1-.005, s2-.005, j, k, True)
                for j in range(2,n1+1) for k in range(2,n2+1))
    table1.append(dict(row=key, printed_abs_t=printed,
        welch_abs_t=rnd(abs_t(d,s1,s2,n1,n2)), pooled_abs_t=rnd(abs_t(d,s1,s2,n1,n2,True)),
        welch_rounding_interval=list(map(rnd,w)),pooled_rounding_interval=list(map(rnd,p)),
        compatible_full_Welch=contains(w,printed,.0005),compatible_full_pooled=contains(p,printed,.0005),
        upper_bound_allow_smaller_n=rnd(max(w[1],max_p)), above_all_with_n_caps=printed-.0005>max(w[1],max_p)))

cat = []
for key,a,b,reported in l["category_table1"]:
    assert sum(a)==n1 and sum(b)==n2
    val = 0.
    for a1,b1 in zip(a,b):
        ex = (a1+b1)*n1/(n1+n2)
        ey = (a1+b1)*n2/(n1+n2)
        val += (a1-ex)**2/ex + (b1-ey)**2/ey
    cat.append(dict(row=key,printed=reported,computed=rnd(val),exact_at_printed_precision=round(val,3)==reported))
prc = [dict(row=key,printed=reported,recomputed=rnd(100*k/n),compatible=round(100*k/n,2)==reported)
       for key,k,n,reported in l["percentage_rows_table1"]]

_,m1,s1,m2,s2,_ = l["continuous_table1"][0]
mean = (n1*m1+n2*m2)/(n1+n2)
sd = math.sqrt(((n1-1)*s1**2+(n2-1)*s2**2+n1*(m1-mean)**2+n2*(m2-mean)**2)/(n1+n2-1))
assert [round(mean,2),round(sd,2)] == l["age_overall"]
j = l["self_efficacy_table2"]
orf = j["or"]
lo,hi = j["ci"]
assert l["discussion_self_efficacy"]["unit"] == "one_point_decrease" and j["unit"] == "one_point_increase"

v = x["lin2008"]
n = v["rater_n"]
lo_age,hi_age = v["rater_age_observed_range"]
mu = v["rater_age_mean"]
mu_pad = (mu-.05,mu+.05)
pad_l,pad_h = lo_age-.5,hi_age+.5
nearest_mu = min(max((pad_l+pad_h)/2,mu_pad[0]),mu_pad[1])
wide_bound = math.sqrt(n/(n-1)*(pad_h-nearest_mu)*(nearest_mu-pad_l))
raw_range = math.sqrt(n/(n-1))*(hi_age-lo_age)/2
# The arithmetic upper bounds are valid even for fractional years. For the ordinary
# sample SD, both bounds sit below the lowest rounding-compatible printed age SD.
assert wide_bound < v["rater_reported_age_sd"]-.05
assert raw_range < v["rater_reported_age_sd"]-.05
lo_a,hi_a = v["scale_results_sd"]-.005,v["scale_results_sd"]+.005
lo_b,hi_b = v["scale_discussion_sd"]-.005,v["scale_discussion_sd"]+.005
assert hi_a<lo_b and v["scale_results_mean"] == v["scale_discussion_mean"]
assert sum(v["participant_gender"]) == v["analysis_n"]

h = x["hong_kong_followup"]
allow_n = [
    [n for n in range(2,h["table6_n"]+1) if mean_counts(m,n)]
    for m in h["mean_t0_t1_t2"]
]
common = sorted(set(allow_n[0]).intersection(*[set(t) for t in allow_n[1:]]))
p = x["hong_kong_registration"]
assert p["item_count"] == v["original_item_count"] and p["scale_range"] == [0,v["original_maximum"]]

a = x["lam2004"]
cases = a["n_reference_depression"]
others = a["n_reference_no_depression"]
m,z = a["severity"]
def split_n(total, field):
    return [[t,total-t] for t in range(1,total) if
            k_from_percentage(m[field],t) and k_from_percentage(z[field],total-t)]
splits = dict(
    cases_csdd=split_n(cases,"csdd_sensitivity_percent"),
    controls_csdd=split_n(others,"csdd_specificity_percent"),
    cases_single_question=split_n(cases,"single_question_sensitivity_percent"),
    controls_single_question=split_n(others,"single_question_specificity_percent"))
assert all(len(s)==1 for s in splits.values())
assert splits["cases_csdd"]==splits["cases_single_question"] and splits["controls_csdd"]==splits["controls_single_question"]
s = x["shi2026"]
out = dict(
    liu2026=dict(
        table1_row_controls=table1, 
        full_n_outside_both=sum(not (u["compatible_full_Welch"] or u["compatible_full_pooled"]) for u in table1),
        above_all_with_n_caps=sum(u["above_all_with_n_caps"] for u in table1),
        categorical_chi2=cat, 
        correct_categorical_chi2_count=sum(r["exact_at_printed_precision"] for r in cat),
        exact_percentage_checks=prc,
        reconstructed_age={"mean":rnd(mean),"sample_sd":rnd(sd),"at_printed_precision":True},
        capacity_decline_percent=rnd(100*n2/(n1+n2)),
        self_efficacy=dict(or_per_increase=orf,or_per_decrease=rnd(1/orf),
                         ci_per_decrease=[rnd(1/hi),rnd(1/lo)],pct_odds_increase_per_decrease=rnd(100*(1/orf-1)),
                         or_per_decrease_from_printed_beta=rnd(math.exp(-j["b"])))),
    lin2008=dict(rater_sd_bound_exact_printed_range_only=rnd(raw_range),
                 rater_sd_bound_allow_endpoints_halfyear_mean_last_place=rnd(wide_bound),
                 total_score_sd_intervals=[list(map(rnd,[lo_a,hi_a])),list(map(rnd,[lo_b,hi_b]))],
                 sd_intervals_gap=rnd(lo_b-hi_a),
                 participant_gender_percentage=[round(100*k/v["analysis_n"],1) for k in v["participant_gender"]]),
    hong_kong_registration=dict(alpha_from_source=v["alpha"],alpha_recorded=p["alpha_attributed_to_lin_2008"],
                                difference=rnd(v["alpha"]-p["alpha_attributed_to_lin_2008"])),
    hong_kong_followup=dict(
        raw_integer_mean_intervals_for_printed_N=[
            [rnd((float(q)-.005)*h["table6_n"]),rnd((float(q)+.005)*h["table6_n"])]
            for q in h["mean_t0_t1_t2"]],
        raw_integer_mean_compatible_at_printed_N=[h["table6_n"] in k for k in allow_n],
        max_compatible_n_each_within_printed_N=list(map(max,allow_n)),
        compatible_common_n_up_to_printed_N=common),
    lam2004_compatible_severity_stratum_sizes=splits,
    shi2026_sleep_positive_control=dict(n=s["n"],events=s["sleep_events"],percent=rnd(100*s["sleep_events"]/s["n"]),
                                      display_reproduced=round(100*s["sleep_events"]/s["n"],2)==s["sleep_pct"])
)
assert out["liu2026"]["full_n_outside_both"]==5 and out["liu2026"]["above_all_with_n_caps"]==4
assert out["liu2026"]["correct_categorical_chi2_count"]==6 and common==[53]
print(json.dumps(out,indent=2,ensure_ascii=False))
