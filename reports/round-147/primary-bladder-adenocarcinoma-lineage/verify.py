"""R147. Recompute only published aggregate inputs. No external inputs."""
from fractions import Fraction as F
from math import comb, erfc, log, sqrt
from statistics import NormalDist
import json


def rounded_pct_window(value, places=1):
    center = F(value) / 100
    half = F(1, 2 * 100 * 10**places)
    return center - half, center + half


def km_stage(start, value):
    """Remaining-risk/exact-survival pairs under all event and censor placements."""
    lo, hi = rounded_pct_window(value)
    todo = list(start)
    seen = set(start)
    while todo:
        risk, survival = todo.pop()
        if risk:
            branches = ((risk - 1, survival), (risk - 1, survival * F(risk - 1, risk)))
            for next_risk, next_survival in branches:
                item = (next_risk, next_survival)
                if next_survival >= lo and item not in seen:
                    seen.add(item)
                    todo.append(item)
    return {(risk, s) for risk, s in seen if lo <= s < hi}


def km_counts(n, milestones):
    states = {(n, F(1))}
    counts = []
    for m in milestones:
        states = km_stage(states, m)
        counts.append(len(states))
    return counts


def duration_bounds(n, floor, ceiling, include_one_year_and_two_years):
    # Four survivors through 60 months; the reported maximum is at least ceiling.
    low_sum = ceiling + 3 * 60
    if include_one_year_and_two_years:
        low_sum += (6 - 4) * 24 + (10 - 6) * 12 + (n - 10) * floor
    else:
        low_sum += (n - 4) * floor
    return float(low_sum), float(low_sum / n)


def percentages(ks, ns):
    return [round(100 * k / n, 9) for k, n in zip(ks, ns)]


def pearson_2_by_2(a, b, c, d):
    n = a + b + c + d
    chisq = F(n * (a * d - b * c)**2, (a + b) * (c + d) * (a + c) * (b + d))
    return {"chi_square": float(chisq), "df": 1, "p": erfc(sqrt(float(chisq) / 2))}


def fisher_2s(a, b, c, d):
    n, r, c1 = a + b + c + d, a + b, a + c
    observed_mass_numerator = comb(c1, a) * comb(n - c1, r - a)
    mass_numerators = (comb(c1, v) * comb(n - c1, r - v)
                       for v in range(max(0, r - n + c1), min(r, c1) + 1))
    return float(F(sum(x for x in mass_numerators if x <= observed_mass_numerator), comb(n, r)))


def wald_width_sensitivity(hr, lower, upper):
    z = NormalDist().inv_cdf(.975)
    h = .005
    ci_center = [sqrt((lower - h) * (upper - h)), sqrt((lower + h) * (upper + h))]
    hr_round = [hr - h, hr + h]
    se_lo = log((upper - h) / (lower + h)) / (2 * z)
    se_hi = log((upper + h) / (lower - h)) / (2 * z)
    p_lo = erfc(log(hr_round[1]) / se_lo / sqrt(2.0))
    p_hi = erfc(log(hr_round[0]) / se_hi / sqrt(2.0))
    return {"CI_center": sqrt(lower * upper), "CI_center_rounding_bounds": ci_center,
            "HR_rounding_window": hr_round, "CI_center_overlaps_HR_window":
            max(hr_round[0], ci_center[0]) <= min(hr_round[1], ci_center[1]),
            "wald_p_conservative_bounds_from_CI_width_and_HR": [p_lo, p_hi]}


published_pct = ("58.8", "40.0", "33.3")
km_sweep = {n: km_counts(n, published_pct[:2])[-1] for n in range(1, 24)}
yu_t1 = {"radiation": [1081, 145], "chemotherapy": [976, 250]}
yu_t2 = {"radiation": [145, 1081], "chemotherapy": [250, 976]}
yu_t3 = {"radiation": [145, 1081], "chemotherapy": [250, 976]}
reversal_matches = sum(k == t1row[::-1][i] for tab in (yu_t2, yu_t3) for label, t1row in yu_t1.items()
                       for i, k in enumerate(tab[label]))
poor = [10, 31, 13]
groups = [30, 40, 36]
mucinous = (59, 177 - 59, 607, 2687 - 607)
out = {
    "liu_2015": {
        "published_n_by_origin": {"non_urachal": 12, "urachal": 6}, "followup_n": 17,
        "published_mean_months": 17.5, "published_range_months": [5, 68],
        "published_percent_per_integer_ratios": percentages([10, 6, 4], [17, 15, 12]),
        "as_literal_survivor_counts": {
            "if_month_range_exact_total_and_mean_lb_at_5y": duration_bounds(17, F(5), F(68), False),
            "if_month_range_exact_total_and_mean_lb_all_3": duration_bounds(17, F(5), F(68), True),
            "if_range_rounded_total_and_mean_lb_at_5y": duration_bounds(17, F("4.5"), F("67.5"), False),
            "if_range_rounded_total_and_mean_lb_all_3": duration_bounds(17, F("4.5"), F("67.5"), True),
        },
        "as_KM_same_risk_cohort": {
            "1y_then_2y_compatible_states_by_start_n": km_sweep,
            "independent_KM_state_counts_at_n17": {v: km_counts(17, [v])[0] for v in published_pct},
            "1y_then_5y_n17_compatible_states": km_counts(17, ("58.8", "33.3"))[-1],
            "2y_then_5y_n17_compatible_positive_control": km_counts(17, ("40.0", "33.3"))[-1],
            "synthetic_1y_58_8_then_2y_39_7_n17_compatible_positive_control":
                km_counts(17, ("58.8", "39.7"))[-1],
        },
    },
    "yu_2020": {
        "training_n": 1226, "total_n": 1635, "validation_n_same_SEER_branch": 409,
        "label_order": ["no_or_unknown", "yes"],
        "table1": yu_t1, "table2": yu_t2, "table3": yu_t3,
        "positions_matching_reversed_table1_counts": reversal_matches,
        "total_compared_positions": 8,
        "table3_female": {"HR": 1.17, "CI": [.89, 1.82], "p": .0905,
                          "Wald_sensitivity": wald_width_sensitivity(1.17, .89, 1.82)},
        "table3_non_urachal": {"HR": 1.27, "CI": [.89, 1.82], "p": .1839,
                               "Wald_sensitivity": wald_width_sensitivity(1.27, .89, 1.82)},
        "multivariable_signet_ring_p": {"text": ".0009", "table3": "<.0001"},
        "cited_Wright_5y_48_35_labels": {"Wright_Figure_1_and_Results": "OS", "Yu_Discussion": "CSS"},
    },
    "wang_2022": {
        "group_order": ["urachal", "primary_BAC_non_urachal", "urothelial_glandular"],
        "group_totals": groups, "poor_differentiation_counts": poor,
        "poor_differentiation_percent_composition_sum54": percentages(poor, [sum(poor)] * 3),
        "poor_differentiation_percent_by_group": percentages(poor, groups),
        "urachal_N0_pct_from_n28_of_n30": percentages([28], [30])[0],
    },
    "zhang_2025_public_abstract": {
        "mucinous_test_specific_to_2_by_2": pearson_2_by_2(*mucinous),
        "mucinous_fisher_probability_order_two_sided": fisher_2s(*mucinous),
        "localized_2_by_2_positive_control": pearson_2_by_2(108, 177 - 108, 521, 2687 - 521),
    },
}
assert reversal_matches == 8
assert out["liu_2015"]["as_literal_survivor_counts"]["if_range_rounded_total_and_mean_lb_at_5y"][1] > 17.55
assert {n for n, count in km_sweep.items() if count > 0} == {23}
assert out["liu_2015"]["as_KM_same_risk_cohort"]["2y_then_5y_n17_compatible_positive_control"] > 0
assert out["liu_2015"]["as_KM_same_risk_cohort"]["synthetic_1y_58_8_then_2y_39_7_n17_compatible_positive_control"] > 0
assert not out["yu_2020"]["table3_female"]["Wald_sensitivity"]["CI_center_overlaps_HR_window"]
assert out["yu_2020"]["table3_non_urachal"]["Wald_sensitivity"]["CI_center_overlaps_HR_window"]
assert out["zhang_2025_public_abstract"]["mucinous_test_specific_to_2_by_2"]["p"] > .001
assert out["zhang_2025_public_abstract"]["localized_2_by_2_positive_control"]["p"] < .001
print(json.dumps(out, ensure_ascii=False, sort_keys=True, indent=2))
