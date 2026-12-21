"""R196: offline checks of published cohort aggregates, without patient rows."""
import json
from fractions import Fraction as F
from math import comb, exp


def percent(k, n):
    return float(100 * F(k, n))


def one_decimal_integer_pairs(printed_tenths, max_n, numerator=None):
    low, high = F(2 * printed_tenths - 1, 20), F(2 * printed_tenths + 1, 20)
    return [[k, n] for n in range(1, max_n + 1) for k in range(n + 1)
            if (numerator is None or numerator == k) and low <= 100*F(k, n) < high]


def test_2_by_3(event, groups):
    n, d = sum(groups), sum(event)
    denom = comb(n, d)

    def weight(xs):
        p = 1
        for col, x in zip(groups, xs):
            p *= comb(col, x)
        return p

    obs = weight(event)
    extreme = 0
    for x in range(min(d, groups[0]) + 1):
        for y in range(min(d-x, groups[1]) + 1):
            z = d-x-y
            if z <= groups[2]:
                w = weight((x, y, z))
                if w <= obs:
                    extreme += w
    chi_sq = F(0)
    for grp, x in zip(groups, event):
        mean = F(grp*d, n)
        chi_sq += (x-mean)**2 * (1/mean + 1/(grp-mean))
    return float(F(extreme, denom)), float(chi_sq), exp(-float(chi_sq)/2)


m_hi = F(833, 20)              # highest possible 41.6-month value under .1 precision
s60_low = F(117, 2)            # lowest possible five-year 59% under integer precision
gap_pp = s60_low - 50
assert m_hi < 60 and gap_pp == F(17, 2)
loss_candidates = one_decimal_integer_pairs(147, 47)
assert loss_candidates == [[5, 34]]
assert 47-8 == 39
assert 33+6 == 39
assert percent(14, 39) > 35.85 and percent(14, 39) < 35.95

group_counts = (19, 17, 10)
events = (0, 5, 2)
nonevents = (19, 12, 8)
assert tuple(x+y for x,y in zip(events, nonevents)) == group_counts
assert sum(group_counts) == 46
assert not one_decimal_integer_pairs(107, 46, numerator=5)
exact_p, pearson, pearson_p = test_2_by_3(events, group_counts)
assert round(exact_p, 3) == .028
assert round(pearson_p, 3) == .044
assert 77.02 > 60 and 53.4 > 50
assert 44.63 < 60 and 35.4 < 50

output = {
    "li_47": {
        "followup_median_month": 24,
        "reported_os_median_month": 41.6,
        "reported_os_12_36_60_months_pct": [93, 77, 59],
        "reported_os_median_max_from_rounding": float(m_hi),
        "reported_60_month_os_min_pct_from_rounding": float(s60_low),
        "same_survival_function_minimum_separation_percentage_points": float(gap_pp),
        "lost_8_of_47_pct": percent(8, 47),
        "parenthetical_4_of_47_pct": percent(4, 47),
        "possible_14_7_percent_whole_count_pairs_with_n_le_47": loss_candidates,
        "47_minus_8": 47-8,
        "table4_ipi_strata_sum": 33+6,
        "recurrent_14_of_39_pct": percent(14,39),
        "table4_ipi_p_value": .087,
        "study_nominal_alpha": .05
    },
    "zhengzhou_46": {
        "table5_total": sum(group_counts),
        "reported_pscore_middle_event_pct": 10.7,
        "middle_event_5_of_46_pct": percent(5,46),
        "pair_with_n_le_46_and_k_5_rounding_to_10_7": one_decimal_integer_pairs(107,46,numerator=5),
        "neighbor_percent_controls_19_12_2_8_of_46": [percent(k,46) for k in (19,12,2,8)],
        "table5_fixed_margins_two_sided_probability_order_p": exact_p,
        "table5_pearson_chi_squared_df2": pearson,
        "table5_uncorrected_pearson_p": pearson_p
    },
    "bmc_km_positive_control": {
        "os_median_month": 77.02, "os_60_month_pct": 53.4,
        "pfs_median_month": 44.63, "pfs_60_month_pct": 35.4
    }
}
print(json.dumps(output, ensure_ascii=False, indent=2))
