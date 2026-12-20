"""Offline reproduction of public LGFMS aggregate fields. Python 3 standard library."""
from fractions import Fraction as F
from math import erfc, log, sqrt
import json


def pct(k, n):
    return round(float(F(100*k, n)), 12)


def integer_denominators(k, printed_percent, max_n=2000):
    lo = F(printed_percent)-F(1,2)
    hi = F(printed_percent)+F(1,2)
    return [n for n in range(max(1,k), max_n+1) if lo <= F(100*k,n) < hi]


def bounds(items):
    return [min(items),max(items)] if items else []


def pearson_p_2x2(a,b,c,d):
    n = a+b+c+d
    x2 = float(F(n*(a*d-b*c)**2,(a+b)*(c+d)*(a+c)*(b+d)))
    return erfc(sqrt(x2/2))


n = 773
followup = 545
local = 143
states = [422,79,41,4]
assert sum(states) == 546 and states[0]+states[1] == 501
assert pct(local,followup) > 26 and pct(local,n) < 18.5
assert bounds(integer_denominators(143,19)) == [734,772]
assert bounds(integer_denominators(442,55)) == [797,811]
assert not integer_denominators(442,55,n)

tested_muc4, muc4_pos, muc4_neg = 428,243,8
muc4_numbered_states = muc4_pos + muc4_neg
assert muc4_numbered_states == 251
assert bounds(integer_denominators(muc4_pos,96)) == [252,254]

initial_n, initial_lgfms, initial_benign = 203,110,95
initial_rest_max = initial_n-initial_lgfms
assert initial_rest_max == 93 and initial_benign-initial_rest_max == 2
imaging_n, image_only, image_only_benign = 273,25,13
assert bounds(integer_denominators(image_only,14)) == [173,185]
assert pct(image_only_benign,image_only) == 52

margins_text = [280,113,19,362]
margins_table = [279,112,19]
margins_table_total_described = 423
assert sum(margins_text) == 774
assert sum(margins_table) == 410
p_margin_lrr = pearson_p_2x2(24,279-24,27,112-27)
assert p_margin_lrr < .001

hr = 1.68
lo_as_printed, hi_as_printed = 11.05,2.70
assert lo_as_printed > hi_as_printed and hr < hi_as_printed
lower_candidate = 1.05
cand_centre = sqrt(lower_candidate*hi_as_printed)
cand_se = (log(hi_as_printed)-log(lower_candidate))/(2*1.959963984540054)
cand_p = erfc(abs(log(hr)/cand_se)/sqrt(2))

out = {
    "printed_hr_interval": {
        "HR": hr, "95_percent_interval_as_printed": [lo_as_printed,hi_as_printed],
        "p_as_printed": .03,
        "lower_greater_than_upper": lo_as_printed > hi_as_printed,
        "log_symmetric_lower_implied_by_HR_and_upper": round(hr*hr/hi_as_printed,12),
        "candidate_1_05_geometric_centre": round(cand_centre,12),
        "candidate_1_05_wald_se": round(cand_se,12),
        "candidate_1_05_two_sided_p": round(cand_p,12),
    },
    "followup_and_local_recurrence": {
        "nominal_n": n, "followup_n": followup,
        "four_printed_status_counts": states,
        "sum_of_status_counts": sum(states),
        "alive_categories_sum_positive_control": sum(states[:2]),
        "alive_501_per_545_percent": pct(501,followup),
        "lung_metastasis_62_per_545_percent": pct(62,followup),
        "local_recurrence_count_and_table_denominator": [local,followup],
        "local_recurrence_printed_percent": 19,
        "computed_local_recurrence_per_545_percent": pct(local,followup),
        "computed_local_recurrence_per_773_percent": pct(local,n),
        "nested_n_range_for_rounding_143_to_19_percent": bounds(integer_denominators(143,19,n)),
        "NED_count_positions": [422,442],
        "NED_counts_over_nominal_n_percent": [pct(v,n) for v in (422,442)],
        "n_range_for_rounding_442_to_55_percent": bounds(integer_denominators(442,55)),
    },
    "diagnostic_label_denominators": {
        "imaging_reported_n": imaging_n,
        "imaging_alone_count": image_only,
        "imaging_alone_printed_percent": 14,
        "imaging_alone_per_reported_imaging_percent": pct(image_only,imaging_n),
        "n_range_for_rounding_25_to_14_percent": bounds(integer_denominators(image_only,14)),
        "benign_label_within_25_positive_control": pct(image_only_benign,image_only),
        "CT_127_per_273_positive_control": pct(127,imaging_n),
        "MRI_109_per_273_positive_control": pct(109,imaging_n),
        "initial_diagnosis_n": initial_n,
        "initial_LGFMS_and_remaining_benign_counts": [initial_lgfms,initial_benign],
        "maximum_remaining_if_disjoint": initial_rest_max,
        "excess_if_disjoint": initial_benign-initial_rest_max,
    },
    "published_MUC4_labels": {
        "total_described_or_analysed": tested_muc4,
        "positive_negative_counts": [muc4_pos,muc4_neg],
        "numbered_positive_negative_total": muc4_numbered_states,
        "counts_not_assigned_by_the_two_printed_groups": tested_muc4-muc4_numbered_states,
        "positive_negative_percent_over_428": [pct(v,tested_muc4) for v in (muc4_pos,muc4_neg)],
        "positive_negative_percent_over_251": [
            pct(v,muc4_numbered_states) for v in (muc4_pos,muc4_neg)
        ],
        "n_range_for_rounding_243_to_96_percent": bounds(integer_denominators(muc4_pos,96)),
        "separate_Chinese_pediatric_report_positive_over_tested": [4,4],
    },
    "published_margin_classification": {
        "text_R0_R1_R2_unknown": margins_text,
        "text_sum": sum(margins_text),
        "nominal_n": n,
        "table_R0_R1_R2": margins_table,
        "table_number_described": margins_table_total_described,
        "table_count_outside_these_three_listed_classes": margins_table_total_described-sum(margins_table),
        "table_local_recurrence_R0_R1_percent_positive_control": [pct(24,279),pct(27,112)],
        "table_Pearson_two_sided_p_using_R0_279_R1_112": round(p_margin_lrr,12),
    },
}
print(json.dumps(out, ensure_ascii=False, indent=2))
