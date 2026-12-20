"""Reproduce public aggregate constraints. No patient data or network; Python 3."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as F
from math import comb
import json


def rounded(x, digits):
    return round(float(x), digits)


def fisher_probability_ordering(a, b, c, d):
    n = a + b + c + d
    positives = a + c
    n_a = a + b
    denominator = comb(n, n_a)
    numerators = {
        x: comb(positives, x) * comb(n - positives, n_a - x)
        for x in range(max(0, n_a-(n-positives)), min(n_a, positives)+1)
    }
    return F(sum(v for v in numerators.values() if v <= numerators[a]), denominator)


def paired_exact_p(plus, minus):
    n = plus + minus
    return min(F(1), F(2 * sum(comb(n, k) for k in range(min(plus, minus) + 1)), 2**n))


cohort_n = 18
ct_n, ct_ok = 15, 12
us_n, us_ok = 5, 1
ct_missed, us_missed = ct_n - ct_ok, us_n - us_ok
overlap_range = [max(0, ct_n + us_n - cohort_n), min(ct_n, us_n)]
results = []
for m in range(overlap_range[0], overlap_range[1] + 1):
    # Four cell counts used for feasibility, never actual or reported patient pairs.
    possibilities = set()
    for c_ok in range(max(0, m - ct_missed), min(m, ct_ok) + 1):
        for u_ok in range(max(0, m - us_missed), min(m, us_ok) + 1):
            for both_ok in range(max(0, c_ok + u_ok - m), min(c_ok, u_ok) + 1):
                plus = c_ok - both_ok
                minus = u_ok - both_ok
                possibilities.add((plus - minus, paired_exact_p(plus, minus)))
    results.append({
        "n_in_both": m,
        "ct_minus_ultrasound_diagnoses": [
            min(x[0] for x in possibilities), max(x[0] for x in possibilities)
        ],
        "min_two_sided_exact_mcnemar_p": rounded(min(x[1] for x in possibilities), 12),
    })
paired_p_floor = min(r["min_two_sided_exact_mcnemar_p"] for r in results)
assert overlap_range == [2, 5]
assert [r["ct_minus_ultrasound_diagnoses"] for r in results] == [
    [-1, 2], [-1, 3], [0, 4], [1, 4]
]
assert paired_p_floor == .125

# Completion bounds treat every unperformed test as a potential 0 or 1 result.
ct_hyp = (ct_ok, ct_ok + cohort_n - ct_n)
us_hyp = (us_ok, us_ok + cohort_n - us_n)
diff_hyp = (ct_hyp[0] - us_hyp[1], ct_hyp[1] - us_hyp[0])
assert diff_hyp == (-2, 14)
fisher_wrong_design = fisher_probability_ordering(ct_ok, ct_missed, us_ok, us_missed)
assert fisher_wrong_design == F(7, 228)

miao_n, miao_benign, miao_malignant = 687, 34, 12
miao_pct = F(100 * miao_benign, miao_n)
miao_interval = [F("4.95") * miao_n / 100, F("5.05") * miao_n / 100]
miao_possible_counts = [k for k in range(miao_n + 1)
                        if miao_interval[0] <= k < miao_interval[1]]
ordinary = Decimal(miao_pct.numerator) / Decimal(miao_pct.denominator)
def half_up(x, pattern):
    return x.quantize(Decimal(pattern), rounding=ROUND_HALF_UP)

assert not miao_possible_counts and 173 + 44 + 470 == miao_n
assert 592 + 95 == miao_n and half_up(ordinary, "1") == Decimal("5")
assert half_up(ordinary, ".1") == Decimal("4.9")
assert half_up(half_up(ordinary, ".01"), ".1") == Decimal("5.0")

out = {
    "qingdao_imaging": {
        "reported_cohort_n": cohort_n,
        "enhanced_ct_certain_diagnosis_and_tested": [ct_ok, ct_n],
        "ultrasound_certain_diagnosis_and_tested": [us_ok, us_n],
        "enhanced_ct_and_ultrasound_crude_percent": [
            rounded(F(100 * ct_ok, ct_n), 9), rounded(F(100 * us_ok, us_n), 9)
        ],
        "compatible_overlap_range": overlap_range,
        "per_overlap": results,
        "minimum_two_sided_exact_mcnemar_p": paired_p_floor,
        "independent_fisher_p_inapplicable_as_unpaired_design_diagnostic": rounded(
            fisher_wrong_design, 12
        ),
        "full_cohort_hypothetical_result_count_bounds_ct_and_ultrasound": [
            list(ct_hyp), list(us_hyp)
        ],
        "full_cohort_hypothetical_ct_minus_us_percent_point_bounds": [
            rounded(F(100 * d, cohort_n), 9) for d in diff_hyp
        ],
    },
    "miao_687_rating_context": {
        "all_retroperitoneal_tumors": miao_n,
        "primary_and_secondary": [592, 95],
        "benign_and_malignant_teratoma_counts": [miao_benign, miao_malignant],
        "printed_benign_teratoma_percent_all_chinese": "5%",
        "printed_benign_teratoma_percent_all_english": "5.0%",
        "computed_benign_teratoma_percent": rounded(miao_pct, 12),
        "numerator_half_open_interval_for_direct_5_0_rounding": [
            rounded(v, 9) for v in miao_interval
        ],
        "compatible_integer_numerators_for_direct_5_0_rounding": miao_possible_counts,
        "direct_half_up_at_integer_percent": str(half_up(ordinary, "1")),
        "direct_half_up_at_one_decimal_percent": str(half_up(ordinary, ".1")),
        "two_step_nearest_via_two_decimals": str(half_up(half_up(ordinary, ".01"), ".1")),
    },
    "citation_4_percent_labels": {
        "qingdao_numerator": "adult retroperitoneal teratomas",
        "qingdao_denominator": "all teratomas",
        "sasi_review_numerator": "retroperitoneal teratomas without an adult restriction",
        "sasi_review_denominator": "all primary teratomas",
        "printed_percentage_both": 4,
    },
}
print(json.dumps(out, indent=2, ensure_ascii=False))
