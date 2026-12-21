#!/usr/bin/env python3
"""Replay printed group aggregates and conventional-display checks; no inputs/network."""
from decimal import Decimal as D
from json import dumps
from math import erfc, exp, log10, sqrt
from statistics import NormalDist

def bounds(x, places):
    half = D("0.5").scaleb(-places)
    return (x - half, x + half)

def weighted_bounds(counts, means, places):
    vals = [bounds(m, p) for m, p in zip(means, places)]
    n = sum(counts)
    return tuple(sum(k*b[i] for k, b in zip(counts, vals))/n for i in (0, 1))

def intersect(*ranges):
    lo = max(a[0] for a in ranges)
    hi = min(a[1] for a in ranges)
    return (lo, hi) if lo < hi else None

def center(counts, means):
    return sum(k*m for k, m in zip(counts, means))/sum(counts)

def display(vals, digits=9):
    return [float(round(x, digits)) for x in vals]

sex_n = (11, 6)
hist_n = (12, 4, 1)
sex_print = (D("6.3"), D("18.0"))
hist_print = (D("5.8"), D("9.3"), D("24"))
overall_print = D("8.2")
whole = bounds(overall_print, 1)
sex_compatible = []
hist_compatible = []
joint = []
for male in range(1, 12):
    for female in range(1, 7):
        sp = (male, female)
        x = intersect(whole, weighted_bounds(sp, sex_print, (1, 1)))
        if x:
            sex_compatible.append(sp)
for nos in range(1, 13):
    for acc in range(1, 5):
        hp = (nos, acc, 1)
        y = intersect(whole, weighted_bounds(hp, hist_print, (1, 1, 0)))
        if y:
            hist_compatible.append(hp)
for sp in sex_compatible:
    for hp in hist_compatible:
        if sum(sp) == sum(hp):
            x = intersect(whole, weighted_bounds(sp, sex_print, (1, 1)),
                          weighted_bounds(hp, hist_print, (1, 1, 0)))
            if x:
                joint.append({"effective_n": sum(sp), "male_female": sp,
                              "nos_acc_mec": hp, "mean_months_display_interval": display(x)})
assert sex_compatible == [(5, 1), (10, 2)]
assert len(joint) == 1 and joint[0]["nos_acc_mec"] == (8, 3, 1)
assert center(sex_n, (D("61.3"), D("56.2"))) == D("59.5")
assert not intersect(whole, weighted_bounds(sex_n, sex_print, (1, 1)))
assert not intersect(whole, weighted_bounds(hist_n, hist_print, (1, 1, 0)))

norm = NormalDist()
beta = -12.378
p = .988
nearest_half = .0005
beta_abs_min = abs(beta) - nearest_half
z = norm.inv_cdf(1 - p / 2)
zmax = norm.inv_cdf(1 - (p - nearest_half) / 2)
zmin = norm.inv_cdf(1 - (p + nearest_half) / 2)
critical = norm.inv_cdf(.975)
min_se = beta_abs_min / zmax
min_log_upper = -beta_abs_min + critical * min_se
assert min_se > 790 and min_log_upper > 1500
assert round(exp(beta),3) == 0 and round(z*z,3) == 0
scc_wald = 1.092
scc_p = erfc(sqrt(scc_wald / 2))
assert round(scc_p,3) == .296
print(dumps({"crain_afip": {
    "patients_in_publication": sum(sex_n),
    "age_range_years": [33, 82],
    "age_mean_rebuilt_from_sex_display": float(center(sex_n, (D("61.3"), D("56.2")))),
    "observed_overall_symptom_mean_months": float(overall_print),
    "sex_totals_male_female": sex_n, "diagnosis_totals_nos_acc_mec": hist_n,
    "full_demographic_weight_mean_months": float(center(sex_n, sex_print)),
    "full_histology_weight_mean_months": float(center(hist_n, hist_print)),
    "demographic_full_mean_months_rounding_envelope": display(weighted_bounds(sex_n, sex_print, (1, 1))),
    "histology_full_mean_months_rounding_envelope": display(weighted_bounds(hist_n, hist_print, (1, 1, 0))),
    "separate_sex_options": sex_compatible, "joint_margin_options": joint},
    "xijing_categorical_cox_table_only": {
       "printed_beta": beta, "printed_wald": 0.000, "printed_p": p, "printed_hr": 0.000,
       "printed_ci": [0.000, 0.000], "exp_beta": exp(beta), "wald_from_printed_p": z*z,
       "z_range_from_printed_p": [zmin,zmax],
       "min_standard_error_considering_printed_precision": min_se,
       "min_natural_log_upper_wald_95": min_log_upper,
       "min_log10_upper_wald_95": min_log_upper*log10(exp(1)),
       "scc_control_printed_wald": scc_wald, "scc_control_p": scc_p}}, indent=2))
