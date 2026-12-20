#!/usr/bin/env python3
"""R192: offline checks of published group aggregates, no external inputs."""

from fractions import Fraction
from math import comb, erfc, exp, floor, log, sqrt
import json


# Chinese Journal of Clinical Medicine 2025, Table 2.
# Each tuple: beta, Wald chi-square (df=1), HR, LCL, UCL, P.
rows_css = {
    "group_indicator": (.986, 3.238, 2.681, .916, 7.850, .072),
    "male_vs_female": (.624, 1.256, 1.867, .627, 5.560, .262),
    "t2_vs_t1": (1.019, 1.256, 2.771, .916, 7.850, .262),
    "grade_g2_vs_g1": (1.464, 4.075, 4.324, 1.043, 17.922, .044),
}
rows_os = {"t2_vs_t1": (.291, .758, 1.338, .694, 2.579, .384)}
z95 = 1.959963984540054
d = .0005


def audit_wald(row):
    b, w, h, l, u, p = row
    se = abs(b) / sqrt(w)
    se_from_ends = log(u/l) / (2*z95)
    midpoint_range = [sqrt((l-d)*(u-d)), sqrt((l+d)*(u+d))]
    ci_range = []
    for sign in (-1,1):
        corners = [exp(bb*(1+sign*z95/sqrt(ww)))
                   for bb in (b-d,b+d) for ww in (w-d,w+d)]
        ci_range.append([min(corners),max(corners)])
    return {
        "printed_beta_wald_hr_lo_hi_p": row,
        "hr_from_beta": exp(b),
        "p_from_wald": erfc(sqrt(w/2)),
        "log_se_from_beta_and_wald": se,
        "hr_ci_from_beta_and_wald": [exp(b-z95*se), exp(b+z95*se)],
        "hr_ci_outward_ranges_from_displayed_beta_wald": ci_range,
        "ci_geometric_center": sqrt(l*u),
        "ci_geometric_center_rounding_range": midpoint_range,
        "printed_hr_rounding_range": [h-d, h+d],
        "log_se_from_interval_width": se_from_ends,
        "p_from_beta_and_interval_width": erfc(abs(b)/se_from_ends/sqrt(2)),
    }


css = {k: audit_wald(v) for k,v in rows_css.items()}
os = {k: audit_wald(v) for k,v in rows_os.items()}
t = css["t2_vs_t1"]
assert rows_css["t2_vs_t1"][3:5] == rows_css["group_indicator"][3:5]
assert rows_css["t2_vs_t1"][1::4] == rows_css["male_vs_female"][1::4]
assert t["ci_geometric_center_rounding_range"][1] < t["printed_hr_rounding_range"][0]
assert t["hr_ci_outward_ranges_from_displayed_beta_wald"][0][1] < rows_css["t2_vs_t1"][3]-d
assert t["hr_ci_outward_ranges_from_displayed_beta_wald"][1][0] > rows_css["t2_vs_t1"][4]+d
assert round(t["p_from_wald"],3) == .262
assert round(os["t2_vs_t1"]["p_from_wald"],3) == .384


def a_wald_control_witness(printed):
    """Return a synthetic, rounding-compatible beta and Wald for a control row."""
    b,w,*_ = printed
    step = .00001
    for ib in range(-49,50):
        for iw in range(-49,50):
            bb,ww = b+ib*step,w+iw*step
            se = bb/sqrt(ww)
            calc = (bb,ww,exp(bb),exp(bb-z95*se),exp(bb+z95*se),erfc(sqrt(ww/2)))
            if all(abs(v-p)<d for v,p in zip(calc,printed)):
                return [bb,ww]
    return None


controls = {k:a_wald_control_witness(rows_css[k])
            for k in ("group_indicator","male_vs_female","grade_g2_vs_g1")}
assert all(v is not None for v in controls.values())


def fisher(a,b,c,d):
    """Conditional two-sided probability ordering, exact integer weights."""
    n, r, k = a+b+c+d, a+b, a+c
    def num(x):
        return comb(k,x)*comb(n-k,r-x)
    observed = num(a)
    return float(Fraction(sum(num(x) for x in range(max(0,r-(n-k)),min(k,r)+1)
                              if num(x) <= observed), comb(n,r)))


# Peng 2026, Section 3.1: cohort A and the depth-available subset.
n_a, met_a = 2101,198
depth_den = [156,1644]
depth_num = [39,74]
n_seen, met_seen = sum(depth_den),sum(depth_num)
n_rest, met_rest = n_a-n_seen,met_a-met_seen
assert [n_seen,met_seen,n_rest,met_rest] == [1800,113,301,85]
no_rest,no_seen = n_rest-met_rest,n_seen-met_seen
frac_excluded_events = Fraction(met_rest,met_a)
fraction_excluded_all = Fraction(n_rest,n_a)
odds_missing_vs_seen = Fraction(met_rest*no_seen,no_rest*met_seen)
risk_missing_vs_seen = Fraction(met_rest,n_rest)/Fraction(met_seen,n_seen)
crude_depth_or = Fraction(depth_num[0]*(depth_den[1]-depth_num[1]),
                          (depth_den[0]-depth_num[0])*depth_num[1])
size_n = [1540,429,132]
size_met = [68,76,54]
assert sum(size_n) == n_a and sum(size_met) == met_a
assert sum([151,27,20]) == met_a
assert sum([1122,374]) == 1496
assert sum([457,199]) == 656


def max_events_km(n, printed_tenth_percent, last_unit_tenth_percent=1):
    """Same conventional KM group; floor at the rounding lower edge."""
    h = Fraction(printed_tenth_percent,1000)
    lower = h - Fraction(last_unit_tenth_percent,2000)
    return floor(n * (1-lower))


caps = {
    "2025_before_psm_n457_n199": [max_events_km(457,993),max_events_km(199,969)],
    "2025_after_psm_n187_n187": [max_events_km(187,989),max_events_km(187,967)],
    "2026_after_psm_n374_n374": [max_events_km(374,990),max_events_km(374,971)],
    "2026_matched_gt20mm_best_possible_group_n48": max_events_km(48,1000,10),
}
assert caps == {"2025_before_psm_n457_n199":[3,6],"2025_after_psm_n187_n187":[2,6],
                "2026_after_psm_n374_n374":[3,11],
                "2026_matched_gt20mm_best_possible_group_n48":0}
assert 32+35 == 67 and 56+30 == 86

result = {
    "2025_chinese_primary_wald": {
        "CSS":css,"OS_control_p_and_interval_midpoint":os,
        "synthetic_rounding_compatible_full_control_beta_wald":controls,
        "css_t2_same_interval_as_group_indicator":True,
        "css_t2_same_wald_and_p_as_sex_indicator":True,
        "before_psm_groups":[457,199],"after_psm_groups":[187,187],
        "five_year_css_percent_before_psm":[99.3,96.9],
        "five_year_css_percent_after_psm":[98.9,96.7],
    },
    "2026_primary": {
        "cohort_a_n":n_a,"cohort_a_metastases":met_a,
        "available_depth_n":n_seen,"available_depth_metastases":met_seen,
        "outside_available_depth_n":n_rest,"outside_available_depth_metastases":met_rest,
        "metastasis_rate_outside_available_depth":float(Fraction(met_rest,n_rest)),
        "metastasis_rate_with_available_depth":float(Fraction(met_seen,n_seen)),
        "fraction_of_total_metastases_outside_depth_pool":float(frac_excluded_events),
        "fraction_of_all_outside_depth_pool":float(fraction_excluded_all),
        "odds_ratio_outside_vs_inside_available_depth_pool":float(odds_missing_vs_seen),
        "risk_ratio_outside_vs_inside_available_depth_pool":float(risk_missing_vs_seen),
        "fisher_prob_ordering_p_depth_availability_vs_metastases":fisher(met_rest,no_rest,met_seen,no_seen),
        "depth_group_crude_or_complete_depth_records":float(crude_depth_or),
        "size_group_control_n":size_n,"size_group_control_metastases":size_met,
        "metastasis_type_control_counts":[151,27,20],
        "cohort_b_n":1496,"unmatched_groups":[1122,374],"matched_groups":[374,374],
        "matched_css_percent_and_p":[99.0,97.1,.031],
        "matched_os_percent_and_p":[84.6,87.4,.37],
        "matched_11_to_20_mm_n_css_percent_and_log_rank_p":[220,97.4,98.1,.694],
        "matched_over_20_mm_n_results_discussion":[48,47],
        "discussion_referenced_wang_n_vs_sum":[64,32+35],
        "discussion_referenced_mirzaie_n_vs_sum":[86,56+30],
    },
    "conditional_km_five_year_css_max_events":caps,
}
print(json.dumps(result,indent=2,sort_keys=True))
