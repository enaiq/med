#!/usr/bin/env python3
"""Conditional boundary audit from Huang 2018 Tables S2 and S3."""
from fractions import Fraction as F
from math import ceil, sqrt
import json

DATA = {
    "NC": {
        "S2_mid_n": 285, "education_mean_mid": F("10.1"), "education_sd_mid": F("1.9"),
        "shift_to_low_n": 20, "full_n": 520, "reconstructed_TN": [72, 220, 105]
    },
    "MCI": {
        "S2_mid_n": 379, "education_mean_mid": F("10.2"), "education_sd_mid": F("1.7"),
        "shift_to_low_n": 11, "full_n": 663, "reconstructed_TP": [85, 286, 169]
    }
}


def histogram_witness(n, k, m, s):
    """One mathematical witness, not a reconstruction of any individual record."""
    summation = round(n*m)
    sq_target = round((n-1)*s*s + F(summation*summation, n))
    for ss in sorted(range(sq_target-20, sq_target+21), key=lambda x: abs(x-sq_target)):
        # total_count, weighted_sum and weighted_square_sum give a linear system
        # for counts at years 10, 11 and 12 once years 7, 8 and 9 are chosen.
        for n8 in range(n-k+1):
            for n9 in range(n-k-n8+1):
                rest = n-k-n8-n9
                education = summation-7*k-8*n8-9*n9
                squares = ss-49*k-64*n8-81*n9
                a = education-10*rest  # n11 + 2*n12
                b = squares-100*rest  # 21*n11 + 44*n12
                if (b-21*a) % 2: continue
                n12 = (b-21*a)//2
                n11 = a-2*n12
                n10 = rest-n11-n12
                if min(n10,n11,n12) < 0: continue
                sample_sd = sqrt((ss-F(summation*summation,n))/(n-1))
                if abs(sample_sd-float(s)) <= 0.05:
                    return {
                        "counts_by_integer_year_7_to_12": [k,n8,n9,n10,n11,n12],
                        "example_mean": round(summation/n,6), "example_sample_sd": round(sample_sd,6)
                    }
    raise AssertionError("No constructive witness in prespecified search")


rows = {}
for name, d in DATA.items():
    n,k = d["S2_mid_n"], d["shift_to_low_n"]
    m,s = d["education_mean_mid"],d["education_sd_mid"]
    m_high, s_low = m+F(1,20), s-F(1,20)
    h = (m_high-9)*(12-m_high)
    upper_sd_if_at_most_k_have_7_or_8 = sqrt((n*h+10*k)/(n-1))
    minimum_seven_or_eight = ceil(((n-1)*s_low*s_low-n*h)/10)
    assert m_high < F("10.5")
    assert upper_sd_if_at_most_k_have_7_or_8 < s_low
    assert minimum_seven_or_eight > k
    row = {
        "S2_mid_n": n, "S2_mid_education_mean": float(m), "S2_mid_education_sd": float(s),
        "required_shift_to_low_n": k, "S2_mid_education_sd_rounding_lower_bound": float(s_low),
        "minimum_people_with_seven_or_eight_school_years": minimum_seven_or_eight,
        "maximum_possible_sd_if_at_most_required_shift_have_seven_or_eight_school_years": (
            round(upper_sd_if_at_most_k_have_7_or_8, 6)
        ),
        "seven_year_boundary_witness_not_actual_participants": histogram_witness(n,k,m,s),
    }
    full_n=d["full_n"]
    if name=="NC":
        tn=sum(d["reconstructed_TN"])
        row.update({"reconstructed_true_negative":tn,"reconstructed_specificity_pct":round(100*tn/full_n,6),
                    "possible_true_negativeRange_if_reassigned_to_original_threshold":[tn-k,tn],
                    "possible_specificity_pct_if_reassigned_to_original_threshold":[round(100*(tn-k)/full_n,6),round(100*tn/full_n,6)]})
    else:
        tp=sum(d["reconstructed_TP"])
        row.update({"reconstructed_true_positive":tp,"reconstructed_sensitivity_pct":round(100*tp/full_n,6),
                    "possible_true_positiveRange_if_reassigned_to_original_threshold":[tp,tp+k],
                    "possible_sensitivity_pct_if_reassigned_to_original_threshold":[round(100*tp/full_n,6),round(100*(tp+k)/full_n,6)]})
    rows[name]=row

print(json.dumps(rows,indent=2,ensure_ascii=False))
