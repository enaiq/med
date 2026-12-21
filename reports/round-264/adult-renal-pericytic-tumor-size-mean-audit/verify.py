from fractions import Fraction
import json


def q(x):
    return Fraction(str(x))


def bounds(n, lower, upper):
    assert n >= 2 and lower <= upper
    return (((n - 1) * lower + upper) / n,
            (lower + (n - 1) * upper) / n)


def value(x):
    return {"exact": str(x), "decimal": f"{float(x):.8f}"}


n = 3
minimum, maximum, reported_mean = map(q, ("1.6", "5.1", "4.1"))
half = q("0.05")
lo, hi = bounds(n, minimum, maximum)
wide_hi = bounds(n, minimum + half, maximum + half)[1]
mean_lo = reported_mean - half
assert hi == Fraction(59, 15)
assert wide_hi == Fraction(239, 60)
assert mean_lo - wide_hi == Fraction(1, 15)
control_lo, control_hi = bounds(4, q("3.0"), q("4.0"))
assert control_lo <= q("3.6") <= control_hi
print(json.dumps({
    "qingdao": {
        "adult_age_range_years": [21, 70],
        "eligible_public_group_n": n,
        "glomangiomyoma_n": 2,
        "unclassified_pericytic_tumor_n": 1,
        "renal_hilum_n": 2,
        "renal_parenchyma_n": 1,
        "printed_range_cm": ["1.6", "5.1"],
        "printed_mean_cm": "4.1",
        "unrounded_mean_limits_at_printed_endpoints_cm": [value(lo), value(hi)],
        "conservative_mean_upper_at_endpoint_rounding_cm": value(wide_hi),
        "smallest_mean_rounding_to_printed_mean_cm": value(mean_lo),
        "lower_bound_on_gap_between_printed_mean_band_and_range_based_upper_cm": value(mean_lo - wide_hi),
        "equal_weight_same_set_can_satisfy_all_printed_values": False
    },
    "four_center_adult_glomus_control": {
        "adult_age_range_years": [37, 66],
        "group_n": 4,
        "printed_range_cm": ["3.0", "4.0"],
        "printed_mean_cm": "3.6",
        "unrounded_mean_limits_at_printed_endpoints_cm": [value(control_lo), value(control_hi)],
        "printed_mean_is_compatible_with_range_and_n": True
    }
}, indent=2))
