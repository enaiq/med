#!/usr/bin/env python3
"""Recompute aggregate checks from journal Tables 1–3, section 2.2 and Palmer Table 4A. Stdlib only."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, erfc, exp, log, sqrt
from statistics import NormalDist
import json

Z = NormalDist().inv_cdf(.975)
# 廖等 p322 表1；前者阑尾腺癌，后者原刊杯状细胞类癌。每格均为已刊聚合计数。
COUNTS = {
    "race": ([[129,24,14],[135,10,8]], 6.938),
    "sex": ([[92,75],[73,80]], 1.740),
    "age": ([[83,84],[107,46]], 13.553),
    "maximum_diameter": ([[19,24,82,42],[26,38,61,28]], 9.540),
    "differentiation": ([[21,112,24,10],[37,35,9,72]], 98.018),
    "node_dissection_count": ([[44,123],[63,90]], 7.889),
    "T": ([[12,17,65,73],[6,16,107,24]], 36.496),
    "N": ([[114,33,20],[134,16,3]], 19.501),
    "M": ([[125,42],[142,11]], 18.638),
    "surgery": ([[47,120],[63,90]], 6.012),
    "AJCC7": ([[26,69,30,42],[20,110,12,11]], 35.475)
}

def pchi(x, df):
    if df == 1:
        return erfc(sqrt(x / 2))
    if df == 2:
        return exp(-x / 2)
    if df == 3:
        return erfc(sqrt(x / 2)) + sqrt(2*x/3.141592653589793)*exp(-x / 2)
    raise ValueError(df)

def pearson(x):
    m = [sum(row) for row in x]
    k = [sum(col) for col in zip(*x)]
    n = sum(m)
    es = [[float(F(row*col,n)) for col in k] for row in m]
    v = sum((a-e)**2/e for obs, fus in zip(x, es) for a,e in zip(obs, fus))
    return {"rows":m, "chi2":v, "df":len(k)-1, "p":pchi(v,len(k)-1)}

def rounding(display):
    """Outward display rounding interval as exact rational numbers."""
    places = len(display.partition(".")[2])
    h = F(1, 2 * 10**places)
    return F(display)-h, F(display)+h

def ci_check(hr_s, low_s, high_s, p_s, cap=None):
    hr, lo, hi, p = [float(x) for x in (hr_s,low_s,high_s,p_s)]
    hrmin, hrmax = map(float, rounding(hr_s))
    lomin, lomax = map(float, rounding(low_s))
    himin, himax = map(float, rounding(high_s))
    se = log(hi/lo)/(2*Z)
    min_se = log(himin/lomax)/(2*Z)
    max_se = log(himax/lomin)/(2*Z)
    abs_min = 0.0 if hrmin <= 1 <= hrmax else min(abs(log(hrmin)),abs(log(hrmax)))
    abs_max = max(abs(log(hrmin)),abs(log(hrmax)))
    ans = {
        "printed": [hr_s,low_s,high_s,p_s],
        "ci_implied_geometric_center": sqrt(lo*hi),
        "all_rounding_centers_bounded": [sqrt(lomin*himin),sqrt(lomax*himax)],
        "all_rounding_HR_bounded": [hrmin,hrmax],
        "allowed_center_overlap": max(hrmin,sqrt(lomin*himin)) <= min(hrmax,sqrt(lomax*himax)),
        "log_Wald_SE_by_width": se,
        "log_Wald_same_coefficient_p_two_sided": erfc(abs(log(hr))/se/sqrt(2)),
        "log_Wald_outward_rounding_p_outer": [
            erfc(abs_max/min_se/sqrt(2)), erfc(abs_min/max_se/sqrt(2))
        ],
        "largest_rounding_compatible_SE": max_se,
        "smallest_rounding_compatible_information": 1/max_se**2,
        "smallest_death_count_under_binary_information_bound": ceil(4/max_se**2),
        "max_log_interval_width_from_rounding": log(himax/lomin),
        "max_log_center_to_lower_distance": log(hrmax/lomin),
    }
    if cap is not None:
        ans.update({"maximum_events_from_baseline": cap,
                    "min_log_Wald_SE_from_baseline": 2/sqrt(cap),
                    "min_95_log_interval_width_from_baseline": 4*Z/sqrt(cap)})
    return ans

def km_states(n, percentage):
    """All distinct aggregate states at a fixed horizon under ordinary right-censored KM."""
    low, high = [r/100 for r in rounding(percentage)]
    @lru_cache(None)
    def walk(at_risk, deaths, censors, survival):
        out = set()
        if survival < low:
            return frozenset()
        if survival <= high:
            out.add((at_risk, deaths, censors, survival))
        if at_risk:
            out.update(walk(at_risk-1, deaths+1, censors,
                            survival*F(at_risk-1, at_risk)))
            out.update(walk(at_risk-1, deaths, censors+1, survival))
        return frozenset(out)
    states = walk(n,0,0,F(1))
    return {
        "baseline_n":n, "printed_survival_percent":percentage,
        "distinct_aggregate_states":len(states),
        "survival_fractions_compatible_with_rounding": sorted({str(t[3]) for t in states}),
        "minimum_censors_by_horizon":min(t[2] for t in states),
        "maximum_total_deaths_over_full_follow_up":max(t[0]+t[1] for t in states),
    }

table1={}
for key,(cells,pub) in COUNTS.items():
    stats=pearson(cells)
    stats.update({"printed_chi2":pub, "chi2_matches_to_3_decimals":round(stats["chi2"],3)==pub})
    table1[key]=stats
n_adenoca,n_gca=table1["AJCC7"]["rows"]
adenoca=ci_check("2.255","1.751","2.904","0.001",n_adenoca)
gca=ci_check("3.434","2.175","5.423","0.037",n_gca)
nodes=ci_check("0.533","0.313","0.907","0.020",n_adenoca)

n3,n4=COUNTS["AJCC7"][0][1][2:]
km3=km_states(n3,"72.7")
km4=km_states(n4,"26.5")
d1_max=km3["maximum_total_deaths_over_full_follow_up"]+km4["maximum_total_deaths_over_full_follow_up"]
D_max=n_gca-km3["minimum_censors_by_horizon"]-km4["minimum_censors_by_horizon"]
info_max = d1_max*(1-d1_max/D_max)
# At the regular maximum, score balance fixes sum of expected binary failures at d1.
# On the lower-beta side with fitted nuisance coefficients fixed, this sum only decreases.
gca.update({
    "late_stage_n":n3+n4, "stage_III_KM":km3, "stage_IV_KM":km4,
    "d1_max_given_KM_and_common_cohort":d1_max,
    "D_max_given_KM_and_common_cohort":D_max,
    "max_information_given_KM_and_common_cohort":info_max,
    "min_log_Wald_SE_given_KM_and_common_cohort":1/sqrt(info_max),
    "min_95_profile_lower_log_distance_given_KM_and_common_cohort":Z/sqrt(info_max),
    "max_profile_LR_at_printed_lower_bound_given_KM":info_max*gca["max_log_center_to_lower_distance"]**2,
    "stated_reference_and_exposure":["I-II","III-IV"],
})
# Natural same-dataset control plus two synthetic zero-censor KM calibrations.
palmer=ci_check("1.34","1.3","1.74","0.029")
palmer.update({"registry_full":1225,"registry_2009_2018":751,
               "reflection_of_upper_around_displayed_HR":1.34**2/1.74})
palmer_control=ci_check("0.85","0.45","1.60","0.616")
n_cases=COUNTS["N"][0]
node_text=[100*(row[1]+row[2])/sum(row) for row in n_cases]
assert n_adenoca==167 and n_gca==153 and n3==12 and n4==11
assert all(m["chi2_matches_to_3_decimals"] for m in table1.values())
assert adenoca["smallest_death_count_under_binary_information_bound"]==240
assert adenoca["min_95_log_interval_width_from_baseline"]>adenoca["max_log_interval_width_from_rounding"]
assert (km3["minimum_censors_by_horizon"],km4["minimum_censors_by_horizon"])==(1,2)
assert d1_max==20 and D_max==150 and info_max<gca["smallest_rounding_compatible_information"]
assert gca["min_95_profile_lower_log_distance_given_KM_and_common_cohort"]>gca["max_log_center_to_lower_distance"]
assert not palmer["allowed_center_overlap"] and palmer_control["allowed_center_overlap"]
assert palmer_control["log_Wald_outward_rounding_p_outer"][0] < .616 < palmer_control["log_Wald_outward_rounding_p_outer"][1]
out={
    "liao_p322_table1":table1,
    "liao_p322_table1_node_positive_percentage":{"printed_in_text":[31.8,12.7],"from_counts":node_text},
    "liao_p324_table2_AJCC7":adenoca,
    "liao_p324_table2_nodes_over_12_control":nodes,
    "liao_p325_table3_AJCC7":gca,
    "synthetic_right_censored_KM_controls":[km_states(12,"75.0"),km_states(11,"27.3")],
    "palmer_p9_table4A_sex":palmer,
    "palmer_p9_table4A_stage2_control":palmer_control,
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
