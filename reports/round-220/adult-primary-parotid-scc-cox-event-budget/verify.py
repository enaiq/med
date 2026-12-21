"""R220 interval comparison and conditional Cox event bounds, public aggregates only."""
import json
import math
from statistics import NormalDist

DSS = 27
LRC = 35
rows = [
    ("DSS_perineural_invasion", 2.113, 1.278, 7.645, .004, DSS),
    ("DSS_disease_stage", 5.956, 1.875, 17.324, None, None),
    ("LRC_intraparotid_node_metastasis", 2.347, 1.279, 5.612, .007, LRC),
    ("LRC_disease_stage", 4.122, 1.578, 16.142, None, None),
]
DELTA = .0005


def rt(x):
    return format(x, ".8f")


def result_row(hr, lo, hi, p, d):
    midpoint_lo = math.sqrt((lo - DELTA) * (hi - DELTA))
    midpoint_hi = math.sqrt((lo + DELTA) * (hi + DELTA))
    estimate_lo = hr - DELTA
    estimate_hi = hr + DELTA
    disjoint = estimate_hi < midpoint_lo or midpoint_hi < estimate_lo
    answer = {
        "published_point": hr,
        "published_limits": [lo, hi],
        "geometric_center": rt(math.sqrt(lo * hi)),
        "possible_center_range_with_rounding": [rt(midpoint_lo), rt(midpoint_hi)],
        "possible_point_range_with_rounding": [rt(estimate_lo), rt(estimate_hi)],
        "ordinary_log_symmetric_center_disjoint": disjoint,
    }
    assert disjoint
    if d is not None:
        se_min = 2/math.sqrt(d)
        log_hr_max = math.log(estimate_hi)
        zmax = log_hr_max / se_min
        pmin = math.erfc(zmax / math.sqrt(2))
        pmax_while_prints = p + DELTA
        z_need = NormalDist().inv_cdf(1 - pmax_while_prints/2)
        exact_d = (2*z_need/log_hr_max)**2
        assert pmin > pmax_while_prints
        answer.update(
            published_p=p,
            full_endpoint_events=d,
            minimum_model_based_SE=rt(se_min),
            largest_z_with_point_rounding=rt(zmax),
            smallest_two_sided_wald_p=rt(pmin),
            rounded_printed_p_upper_limit=rt(pmax_while_prints),
            minimum_events_for_rounded_p=math.ceil(exact_d)
        )
    return answer


result = {key: result_row(hr, lo, hi, p, d) for key, hr, lo, hi, p, d in rows}
assert result["DSS_perineural_invasion"]["minimum_events_for_rounded_p"] == 58
assert result["LRC_intraparotid_node_metastasis"]["minimum_events_for_rounded_p"] == 40
assert 10 + 14 + 11 == LRC
assert 43 + 10 == 10 + 22 + 13 + 8 == 53
assert math.floor(10 * (100 * 23/53))/10 == 43.3
assert round(100 * 23/53, 1) == 43.4
assert round(100 * 24/35, 1) == 68.6
out = {
    "cox": result,
    "intraparotid_node_rate": {
        "total": 53,
        "positive": 23,
        "published_print_percent": 43.3,
        "arithmetic_percent": rt(100*23/53),
        "nearest_one_decimal_percent": round(100*23/53, 1),
        "truncate_one_decimal_percent": math.floor(10*(100*23/53))/10
    },
    "positive_controls": {
        "sex_total": 43+10, "stage_total": 10+22+13+8,
        "recurrence_parts_total": 10+14+11,
        "within_two_years_recurrence_percent_of_recurrences": round(100*24/35,1)
    }
}
print(json.dumps(out, indent=2, sort_keys=True))
