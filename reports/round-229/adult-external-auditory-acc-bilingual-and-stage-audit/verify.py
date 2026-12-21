#!/usr/bin/env python3
"""R229: refit ordinary table tests to aggregate margins, not to individual records."""
import json
from decimal import Decimal, ROUND_DOWN, ROUND_HALF_UP
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, erfc, exp, prod, sqrt

ALPHA = Fraction(1,20)

def p_pearson(positive, totals):
    n, k = sum(totals), sum(positive)
    stat = 0.0
    for a, row in zip(positive, totals):
        for obs, col in ((a, k), (row-a, n-k)):
            expected = row * col / n
            stat += (obs - expected) ** 2 / expected
    df = len(totals)-1
    if df == 1:
        return erfc(sqrt(stat/2))
    if df == 2:
        return exp(-stat/2)
    raise ValueError(df)

def p_exact(positive, totals):
    """Two-sided probability ordering; equals Fisher–Freeman–Halton for three rows."""
    n, k = sum(totals), sum(positive)
    obs = prod(comb(t,v) for t,v in zip(totals,positive))
    rare = 0
    for a in product(*(range(t+1) for t in totals[:-1])):
        last = k - sum(a)
        if 0 <= last <= totals[-1]:
            mass = comb(totals[-1],last)*prod(comb(t,v) for t,v in zip(totals[:-1],a))
            if mass <= obs:
                rare += mass
    return Fraction(rare,comb(n,k))

def all_bounded_counts(total, caps):
    if len(caps) == 1:
        if total <= caps[0]:
            yield (total,)
        return
    for x in range(min(total,caps[0])+1):
        for rest in all_bounded_counts(total-x,caps[1:]):
            yield (x,)+rest

# Whole-cohort stage counts (each row: early, advanced); same abstract's follow-up positives.
baseline = ((20,15),(6,8),(5,9))
positives_stage = (15,22)
positives_type = (21,4,12)
base_stage = tuple(map(sum,zip(*baseline)))
types = tuple(map(sum,baseline))
assert base_stage == (31,32) and types == (35,14,14)
assert sum(positives_stage) == sum(positives_type) == 37
missing = sum(base_stage)-57

@lru_cache(None)
def eval_stage(missing_early):
    follow = (base_stage[0]-missing_early,base_stage[1]-(missing-missing_early))
    return follow, p_pearson(positives_stage,follow), p_exact(positives_stage,follow)

stage_scenarios = []
for es in range(missing+1):
    remaining, pearson, exact = eval_stage(es)
    stage_scenarios.append({
        "early_missing": es,
        "advanced_missing": missing-es,
        "early_advanced_followup_sizes": remaining,
        "p_pearson_no_continuity_correction": round(pearson,11),
        "p_two_sided_fisher_probability_ordering": round(float(exact),11),
        "pearson_below_0_05": pearson < float(ALPHA),
        "fisher_below_0_05": exact < ALPHA
    })
assert [x["early_missing"] for x in stage_scenarios if x["pearson_below_0_05"]] == [0,1,2]
assert [x["early_missing"] for x in stage_scenarios if x["fisher_below_0_05"]] == [0,1]

# Aggregate cross-margin feasibility only. No individual timelines or rows.
@lru_cache(None)
def eval_type(type_remaining):
    return (p_pearson(positives_type,type_remaining), p_exact(positives_type,type_remaining))

joint = {"row_capacity_patterns":0,"patterns_compatible_with_both_positive_margins":0,
         "patterns_with_both_pearson_p_below_0_05":0,"patterns_with_both_exact_p_below_0_05":0}
stage_joint_pearson, stage_joint_exact = set(), set()
caps = sum(baseline,())
for losses in all_bounded_counts(missing,caps):
    joint["row_capacity_patterns"] += 1
    retained = tuple(c-m for c,m in zip(caps,losses))
    type_followup = tuple(retained[2*i]+retained[2*i+1] for i in range(3))
    # The number of positives in each early cell has a contiguous integer interval.
    low = [max(0,positives_type[i]-retained[2*i+1]) for i in range(3)]
    high = [min(positives_type[i],retained[2*i]) for i in range(3)]
    if any(l>h for l,h in zip(low,high)) or not sum(low) <= positives_stage[0] <= sum(high):
        continue
    joint["patterns_compatible_with_both_positive_margins"] += 1
    es = sum(losses[::2])
    follow_sizes, y1, y2 = eval_stage(es)
    x1, x2 = eval_type(type_followup)
    if x1 < float(ALPHA) and y1 < float(ALPHA):
        joint["patterns_with_both_pearson_p_below_0_05"] += 1
        stage_joint_pearson.add(es)
    if x2 < ALPHA and y2 < ALPHA:
        joint["patterns_with_both_exact_p_below_0_05"] += 1
        stage_joint_exact.add(es)
joint["early_missing_where_both_pearson_can_be_below_0_05"] = sorted(stage_joint_pearson)
joint["early_missing_where_both_exact_can_be_below_0_05"] = sorted(stage_joint_exact)
assert joint["patterns_with_both_pearson_p_below_0_05"] > 0
assert joint["patterns_with_both_exact_p_below_0_05"] > 0

def pct(k,n,style):
    return str((Decimal(100)*Decimal(k)/Decimal(n)).quantize(Decimal("0.1"),rounding=style))

fudan_n = 143
fudan_counts = [6,47,30,60]
fudan_printed = ["4.2","32.9","21.0","41.9"]
fudan_nearest = [pct(k,fudan_n,ROUND_HALF_UP) for k in fudan_counts]
assert pct(60,fudan_n,ROUND_DOWN) == "41.9"
assert fudan_nearest[-1] == "42.0"
assert sum(fudan_counts) == fudan_n

english_cut, chinese_cut=(2017,2),(2017,12)
calendar_gap = (chinese_cut[0]-english_cut[0])*12+chinese_cut[1]-english_cut[1]
assert calendar_gap == 10

out={
 "chinese_journal_main": {
    "doi":"10.3760/cma.j.issn.0529-5807.2018.09.008","n":63,"age_range_years":[22,81],
    "n_with_followup":57,"english_end_year_month":english_cut,"chinese_end_year_month":chinese_cut,
    "end_month_difference":calendar_gap,"stage_rows_early_advanced":baseline,
    "histology_row_labels":["cribriform","tubular","solid"],
    "followup_nerve_invasion_by_histology":positives_type,
    "followup_nerve_invasion_by_stage":positives_stage,
    "stage_missingness_scenarios":stage_scenarios,"joint_aggregate_feasibility":joint,
    "stage_by_histology_pearson_control":round(p_pearson([r[1] for r in baseline],types),11)
 },
 "fudan_independent": {
    "doi":"10.1016/j.clon.2023.10.001","n":fudan_n,"age_range_years":[19,81],
    "t_stage_counts":fudan_counts,"t_stage_published_percent":fudan_printed,
    "t_stage_percent_nearest_one_place":fudan_nearest,
    "t_stage_published_sum_percent":str(sum(map(Decimal,fudan_printed))),
    "t_stage_nearest_sum_percent":str(sum(map(Decimal,fudan_nearest))),
    "T4_printed_percent":"41.9","no_perineural_infiltration_printed_percent":"42.0",
    "same_count_in_both_rows":60,"one_place_truncation":pct(60,fudan_n,ROUND_DOWN)
 }
}
print(json.dumps(out,sort_keys=True,ensure_ascii=False,indent=2))
