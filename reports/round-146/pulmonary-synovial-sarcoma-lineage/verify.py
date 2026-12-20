"""R146: public aggregate text only, standard-library and offline."""
from fractions import Fraction as F
from math import erfc, sqrt
import json


def pct_window(number, digits=1):
    center = F(number)
    half = F(1, 2 * 10**digits)
    return (center - half) / 100, (center + half) / 100


def in_window(value, limits):
    return limits[0] <= value < limits[1]


def one_endpoint(n, value):
    target = pct_window(value)
    layer = {(F(1), 0)}
    matches = set()
    for r in range(n, -1, -1):
        matches.update((r, s, deaths) for s, deaths in layer if in_window(s, target))
        if r:
            factor = F(r - 1, r)
            layer = layer | {(s * factor, d + 1) for s, d in layer if s * factor >= target[0]}
    return sorted({d for _, _, d in matches})


def same_start(n, os_p, dss_p):
    ow, dw = pct_window(os_p), pct_window(dss_p)
    layer = {(F(1), F(1))}
    simultaneous = set()
    for r in range(n, -1, -1):
        simultaneous.update((r, o, d) for o, d in layer if in_window(o, ow) and in_window(d, dw))
        if r:
            step = F(r - 1, r)
            layer = layer | {(o * step, d) for o, d in layer if o * step >= ow[0]} | {
                (o * step, d * step) for o, d in layer if o * step >= ow[0] and d * step >= dw[0]
            }
    return len(simultaneous)


def percentage(k, n):
    return round(float(100 * F(k, n)), 9)


def ratio_candidates(number, maximum):
    limits = pct_window(number)
    return [(k, n) for n in range(1, maximum + 1) for k in range(n + 1)
            if in_window(F(k, n), limits)]


def pearson22(table):
    total = sum(map(sum, table))
    columns = [sum(row[j] for row in table) for j in range(2)]
    statistic = F(0)
    for row in table:
        for j, cell in enumerate(row):
            mean = F(sum(row) * columns[j], total)
            statistic += (cell - mean)**2 / mean
    return [float(statistic), erfc(sqrt(float(statistic) / 2))]


def logrank_single_df(stat, decimals):
    center = F(stat)
    half = F(1, 2 * 10**decimals)
    return {
        "P": erfc(sqrt(float(center) / 2)),
        "P_with_rounding_bounds": [
            erfc(sqrt(float(center + half) / 2)), erfc(sqrt(float(center - half) / 2)),
        ],
    }


def wald_center(hr, lower, upper):
    h = F(1, 2000)
    estimate = F(hr)
    a, b = F(lower), F(upper)
    bounds = (sqrt(float((a - h) * (b - h))), sqrt(float((a + h) * (b + h))))
    printed = (float(estimate - h), float(estimate + h))
    return {"printed_HR_window": printed, "CI_geometric_center_bounds": bounds,
            "overlap": max(printed[0], bounds[0]) <= min(printed[1], bounds[1])}


out = {
    "wang_5y_common_start": {
        "n": 12, "printed_OS_pct": 60.2, "printed_DSS_pct": 69.3,
        "joint_final_state_count": same_start(12, "60.2", "69.3"),
        "OS_alone_possible_number_of_events": one_endpoint(12, "60.2"),
        "DSS_alone_possible_number_of_events": one_endpoint(12, "69.3"),
        "synthetic_nearby_joint_control": {
            "OS_pct": 60.6, "DSS_pct": 69.3,
            "any_joint_state": bool(same_start(12, "60.6", "69.3")),
        },
    },
    "wang_lung_and_mallen_head_neck": {
        "printed_pair_in_lung_prose_and_head_neck_prose": [52, 31.1],
        "lung_table_spindle_pct": percentage(44, 121),
        "lung_table_NOS_pct": percentage(66, 121),
        "lung_if_52_pct": percentage(52, 121),
        "head_neck_table_spindle_pct": percentage(52, 167),
        "lung_known_grade_n": sum([2, 5, 27, 17]),
        "lung_known_grade_pct": percentage(sum([2, 5, 27, 17]), 121),
        "lung_E2_pooled_sex_n": sum([57, 64, 3, 9]),
        "lung_E2_sex_two_column_pearson_chi2_and_p": pearson22([[57, 64], [3, 9]]),
        "lung_table3_DSS_surgery_Wald_center": wald_center(".243", ".138", ".399"),
        "lung_table3_OS_surgery_Wald_positive_control": wald_center(".261", ".156", ".438"),
    },
    "lan_west_china_thoracic_26": {
        "one_decimal_82_4_rounding_pairs_for_n_at_most_20": ratio_candidates("82.4", 20),
        "seven_of_twenty_aggregation_control_pct": percentage(7, 20),
        "sex_logrank_df1": logrank_single_df("1.25", 2),
        "age_logrank_df1_positive_control": logrank_single_df(".064", 3),
    },
    "seer_study_difference": {
        "wang_lung_n": 121, "chen_lung_n": 122,
        "Chen_minus_Wang_5y_OS_percentage_points": float(F("41.8") - F("29.2")),
    },
    "article_abstract_minimum_age_zh_and_en": {"zh": 9, "en": 6, "total_n": 42},
}
assert out["wang_5y_common_start"]["joint_final_state_count"] == 0
assert out["wang_5y_common_start"]["OS_alone_possible_number_of_events"] == [3, 4]
assert out["wang_5y_common_start"]["DSS_alone_possible_number_of_events"] == [3]
assert out["wang_5y_common_start"]["synthetic_nearby_joint_control"]["any_joint_state"]
assert out["lan_west_china_thoracic_26"]["one_decimal_82_4_rounding_pairs_for_n_at_most_20"] == [(14, 17)]
assert out["wang_lung_and_mallen_head_neck"]["lung_table3_OS_surgery_Wald_positive_control"]["overlap"]
assert not out["wang_lung_and_mallen_head_neck"]["lung_table3_DSS_surgery_Wald_center"]["overlap"]
print(json.dumps(out, ensure_ascii=False, sort_keys=True, indent=2))
