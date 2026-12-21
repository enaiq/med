"""Replay public aggregate labels and decimal arithmetic for round 197."""
from fractions import Fraction as F
import json


def shown_percent(k, n):
    return F(100*k, n)


def nearest_tenth(x):
    y = x * 10 + F(1, 2)
    return F(y.numerator // y.denominator, 10)


def truncated_tenth(x):
    y = x*10
    return F(y.numerator // y.denominator, 10)


def nearest_whole(x):
    y = x + F(1, 2)
    return y.numerator // y.denominator


# Source labels copied only as clinical aggregates.
mla_pfs, mla_os, eca_pfs = F("18.2"), F("70.6"), F(183)
context_value = F("70.6")
assert context_value == mla_os and context_value != eca_pfs
source_comparison = eca_pfs - mla_pfs
context_comparison = context_value - mla_pfs
assert source_comparison - context_comparison == F("112.4")

shanghai = shown_percent(8, 480)
printed = F("1.6")
alternative_denoms = [n for n in range(1, 1000)
                      if nearest_tenth(shown_percent(8, n)) == printed]
alternative_k = [k for k in range(481)
                 if nearest_tenth(shown_percent(k, 480)) == printed]
assert not alternative_k
assert alternative_denoms == list(range(485, 517))
assert nearest_tenth(shanghai) == F("1.7")
assert truncated_tenth(shanghai) == printed

n_design, n_stage, advanced = 11, 9, 7
low, high = advanced, advanced + (n_design-n_stage)
compatible_all = [k for k in range(12)
                  if nearest_whole(shown_percent(k, 11)) == 78]
assert not compatible_all
assert nearest_whole(shown_percent(advanced, n_stage)) == 78
assert nearest_tenth(shown_percent(7, 237)) == F(3)
assert nearest_whole(shown_percent(4, 7)) == 57

payload = {
    "source_citation_alignment": {
        "euscher_mla_analyzed": 23,
        "euscher_mla_followup_available": 21,
        "euscher_mla_pfs_month": float(mla_pfs),
        "euscher_mla_os_month": float(mla_os),
        "euscher_endometrioid_pfs_month": float(eca_pfs),
        "euscher_endometrioid_os_median": "not reached",
        "printed_context_simple_difference_month": float(context_comparison),
        "source_between_pfs_simple_difference_month": float(source_comparison),
        "difference_of_those_simple_differences_month": float(source_comparison-context_comparison)
    },
    "shanghai_eight_cases": {
        "sample_proportion_pct": float(shanghai),
        "ordinary_one_decimal_pct": float(nearest_tenth(shanghai)),
        "truncated_one_decimal_pct": float(truncated_tenth(shanghai)),
        "numerators_for_an_ordinary_1_6_pct_with_n_480": alternative_k,
        "min_max_denominators_for_an_ordinary_1_6_pct_with_k_8": [
            min(alternative_denoms), max(alternative_denoms)
        ]
    },
    "zhengzhou_advanced_stage": {
        "enrollment_n": n_design,
        "printed_fraction": [advanced, n_stage],
        "stage_analysis_pct": float(shown_percent(advanced, n_stage)),
        "whole_frame_possibility_if_other_two_stage_values_unknown_pct": [
            float(shown_percent(k, n_design)) for k in range(low, high+1)
        ],
        "whole_frame_numerators_rounding_to_78_pct": compatible_all
    },
    "kim_reference_positive_control": {
        "group_fraction": [7, 237],
        "advanced_stage_pct": float(shown_percent(4, 7)),
        "mla_with_followup_n": 6,
        "reported_mla_median_pfs_month": 8
    }
}
print(json.dumps(payload, ensure_ascii=False, indent=2))
