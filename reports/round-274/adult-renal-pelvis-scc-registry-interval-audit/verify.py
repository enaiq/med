"""Check the printed Berz et al. aggregate counts and intervals."""
import json
from decimal import Decimal as D


def interval(point, lo, hi):
    p, a, b = map(D, (point, lo, hi))
    assert a <= b
    gap = max(a - p, p - b, D("0"))
    return {
        "point_pct": str(p),
        "limits_pct": [str(a), str(b)],
        "point_within_printed_interval": a <= p <= b,
        "gap_in_percentage_points": str(gap.quantize(D("0.1"))),
        "minimum_gap_allowing_nearest_tenth_rounding_pp": str(
            max(D("0"), gap - D("0.1")).quantize(D("0.1"))
        ),
    }


tcc_6 = interval("94.0", "59.8", "73.9")
scc_6 = interval("67.4", "59.8", "73.9")
scc_24 = interval("40.6", "32.7", "38.3")
scc_12 = interval("54.3", "46.4", "61.6")
assert tcc_6["limits_pct"] == scc_6["limits_pct"]
assert tcc_6["gap_in_percentage_points"] == "20.1"
assert scc_24["gap_in_percentage_points"] == "2.3"
assert scc_6["point_within_printed_interval"] and scc_12["point_within_printed_interval"]
pelvis, ureter = [11, 60, 50], [4, 51, 23]
assert sum(pelvis) == 121 and sum(ureter) == 78
cohort, tcc, other, abstract_scc = 13213, 12395, 619, 179
out = {
    "table2_upper_tract_time_rows_without_subsite_labels": {
        "tcc_six_month": tcc_6,
        "scc_six_month": scc_6,
        "scc_twelve_month_control": scc_12,
        "scc_twenty_four_month": scc_24,
        "tcc_and_scc_six_month_printed_ci_twins": tcc_6["limits_pct"] == scc_6["limits_pct"],
    },
    "table1_adult_age_bins_squamous": {
        "renal_pelvis_bin_counts": pelvis,
        "renal_pelvis_total": sum(pelvis),
        "ureter_bin_counts": ureter,
        "ureter_total": sum(ureter),
        "pooled_scc_total": sum(pelvis + ureter),
    },
    "abstract_and_body_printed_roles": {
        "abstract_end_year": 2003,
        "methods_end_year": 2004,
        "full_cohort_printed": cohort,
        "tcc_printed": tcc,
        "other_printed_in_abstract": other,
        "scc_printed_in_abstract": abstract_scc,
        "scc_if_exhaustive_common_categories": cohort - tcc - other,
        "abstract_printed_three_counts_total": tcc + other + abstract_scc,
    },
}
assert out["abstract_and_body_printed_roles"]["scc_if_exhaustive_common_categories"] == 199
print(json.dumps(out, indent=2))
