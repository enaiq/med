import json
from math import erfc, log, sqrt
from statistics import NormalDist

z = NormalDist().inv_cdf(0.975)


def wald(point, lower, upper):
    implied_se = log(upper / lower) / (2 * z)
    return {
        "printed_point": point,
        "printed_lower": lower,
        "printed_upper": upper,
        "geometric_center": round(sqrt(lower * upper), 8),
        "ci_implied_log_se": round(implied_se, 8),
        "p_from_printed_point_and_ci_width": round(
            erfc(abs(log(point)) / (implied_se * sqrt(2))), 8
        ),
    }


primary = wald(0.89, 0.49, 164)
control = wald(1.55, 0.77, 3.10)
low_center = sqrt(0.485 * 163.5)
high_center = sqrt(0.495 * 164.5)
point_interval = [0.885, 0.895]
assert low_center > point_interval[1]
control_center_l = sqrt(0.765 * 3.095)
control_center_u = sqrt(0.775 * 3.105)
assert control_center_l < 1.55 < control_center_u
assert round(control["p_from_printed_point_and_ci_width"], 2) == 0.22
assert 15 + 33 + 34 == 82
assert 70 >= 70 and not 70 > 70 and not 50 <= 70 <= 69
print(json.dumps({
    "same_row_univariate": {
        **primary,
        "printed_p": 0.71,
        "rounding_geometric_center_bounds": [round(low_center, 8), round(high_center, 8)],
        "printed_point_rounding_bounds": point_interval
    },
    "same_row_multivariate_control": {
        **control,
        "printed_p": 0.22,
        "rounding_geometric_center_bounds": [round(control_center_l, 8), round(control_center_u, 8)]
    },
    "printed_age_categories": {
        "baseline_table_n": 82,
        "baseline_age_counts": [15, 33, 34],
        "table_1_older_age": ">=70",
        "cox_results_prose_older_age": ">=70",
        "table_3_and_table_4_older_age": ">70",
        "age_70_enters_table_1_older_label": True,
        "age_70_enters_table_3_or_table_4_older_label": False
    }
}, indent=2))
