#!/usr/bin/env python3
"""Replay round 190 checks from published aggregate fields."""
import json
import math
from statistics import NormalDist

z95 = NormalDist().inv_cdf(0.975)


def km_reachable(n):
    # Unique fractions from cohort size n, exact arithmetic. At any stage an
    # event or censor removes one from the common risk set. Include no events.
    from fractions import Fraction

    event_or_censor = {Fraction(1)}
    for r in range(n, 0, -1):
        if r > 1:
            event_or_censor |= {s * Fraction(r - 1, r) for s in event_or_censor}
        else:
            event_or_censor.add(Fraction(0))
    return event_or_censor


def km_hit(n, printed_percent):
    from fractions import Fraction

    midpoint = Fraction(str(printed_percent)) / 100
    half = Fraction(1, 2000)
    return sum(midpoint - half <= s < midpoint + half for s in km_reachable(n))


def cox_width(hi, lo):
    return math.log((hi + 0.0005) / (lo - 0.0005)) / (2 * z95)


def size_cap(n, lo, upper, split, mean):
    # Half in each stratum; low-stratum mean >= 2*mean-upper.
    # Secant bound from x^2 convex on each stratum. On [5.75,5.85]
    # the derivative of the final variance bound lo+split-2*mean is <0.
    assert lo <= 2 * mean - upper <= split
    assert lo + split - 2 * mean < 0
    low_mean = 2 * mean - upper
    popvar = ((lo + split) * low_mean - lo * split + upper**2) / 2 - mean**2
    return [math.sqrt(popvar), math.sqrt(popvar * n / (n - 1))]


def main():
    containment = {
        "location": (1.62, 0.873, 1.215),
        "size": (1.86, 0.475, 1.272),
        "epithelial_type": (1.56, 0.779, 1.319),
    }
    gaps = {k: h - 0.005 - (hi + 0.0005) for k, (h, _, hi) in containment.items()}
    assert all(v > 0 for v in gaps.values())
    intervals = {"gender": (0.612, 1.358), "location": (0.873, 1.215)}
    widths = {k: cox_width(hi, lo) for k, (lo, hi) in intervals.items()}
    min_se_60 = 2 / math.sqrt(60)
    info_event_lower_limits = {k: math.ceil(4 / v**2) for k, v in widths.items()}
    assert all(v < min_se_60 for v in widths.values())
    assert km_hit(6, 12.5) == 0 and km_hit(8, 12.5) > 0

    min_s = .2505
    min_var_num = min_s * (1 - min_s)
    se_greenwood_min = math.sqrt(min_var_num / 309)
    km_wald_half_width_min = z95 * se_greenwood_min
    max_half_ci = (.2665 - .2355) / 2
    min_n_for_wald_width = math.ceil(min_var_num * (z95 / max_half_ci)**2)
    assert min_n_for_wald_width > 309
    nsclc_wald_half_width_min = z95 * math.sqrt(.1795 * (1 - .1795) / 320510)

    def wald_p(hr, lo, hi):
        return math.erfc(abs(math.log(hr)) * math.sqrt(2) * z95 / math.log(hi / lo))

    single = (1.523, 1.110, 2.089)
    p_min = wald_p(single[0] + .0005, single[1] + .0005, single[2] - .0005)
    p_max = wald_p(single[0] - .0005, single[1] - .0005, single[2] + .0005)
    assert p_max < .085
    ctrl = wald_p(1.237, 1.008, 1.519)

    result = {
        "ji_cox_minimum_nonoverlap_after_rounding": gaps,
        "ji_cox_maximum_log_se_after_rounding": widths,
        "ji_cox_minimum_log_se_with_60_events": min_se_60,
        "ji_cox_minimum_binary_events_required": info_event_lower_limits,
        "ji_six_person_km": {
            "minimum_positive_percent": 100 / 6,
            "rounded_12_5_compatible_values": km_hit(6, 12.5),
            "eight_person_rounded_12_5_compatible_values_control": km_hit(8, 12.5),
        },
        "ji_sample_and_population_sd_caps_cm": {
            "printed_pop_then_sample": size_cap(60, 1, 9.5, 5, 5.8),
            "rounded_pop_then_sample": size_cap(60, .5, 9.55, 5, 5.75),
            "rounded_and_cutoff_5_5_pop_then_sample": size_cap(60, .5, 9.55, 5.5, 5.75),
            "rounding_lower_edge_sd": 4.45,
        },
        "ji_surgery_source_percentages": [6000 / 20000, 6000 / 15249],
        "yin_309_greenwood_95pct_wald": {
            "min_se_percentage_points": se_greenwood_min * 100,
            "min_half_width_percentage_points": km_wald_half_width_min * 100,
            "printed_max_half_width_percentage_points": max_half_ci * 100,
            "necessary_n_for_published_width": min_n_for_wald_width,
            "nsclc_min_half_width_comparator_percentage_points": nsclc_wald_half_width_min * 100,
        },
        "chen_calculated_whole_cohort_percentages": {
            "surgery_yes": 23300 / 461,
            "surgery_no": 22800 / 461,
            "treatment_row_176": 17600 / 461,
            "radiation_row_158": 15800 / 461,
        },
        "chen_single_univariable_log_wald_p": {
            "point": wald_p(*single), "rounded_low": p_min, "rounded_high": p_max,
            "comparison_age_row": ctrl,
        },
    }
    print(json.dumps(result, sort_keys=True, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
