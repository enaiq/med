#!/usr/bin/env python3
"""Exact public aggregate arithmetic only, Python 3 standard library."""
from fractions import Fraction as Q
import json


def pct(x, n):
    return round(100 * x / n, 8)


def in_tenth_pct_range(x, n, displayed):
    return (2 * displayed - 1) * n <= 2000 * x < (2 * displayed + 1) * n


def solutions(displayed, max_n):
    return {n: x for n in range(1, max_n + 1)
            for x in range(n + 1) if in_tenth_pct_range(x, n, displayed)}


def q_pair(v):
    return [v.numerator, v.denominator]


def run():
    rao_n, misra_n = 107, 86
    targets = [872, 593, 186]
    valid = [solutions(t, rao_n) for t in targets]
    common = sorted(set.intersection(*(set(a) for a in valid)))
    cmp = [min(range(rao_n + 1), key=lambda x: abs(Q(1000*x, rao_n) - t))
           for t in targets]
    intervals = [[Q((2*t-1)*rao_n, 2000), Q((2*t+1)*rao_n, 2000)]
                 for t in targets]
    death_x, death_t = 30, 290
    death_lo, death_hi = Q(2000*death_x, 2*death_t+1), Q(2000*death_x, 2*death_t-1)
    death_n = [n for n in range(int(death_lo)+1, int(death_hi)+1)
               if in_tenth_pct_range(death_x, n, death_t)]
    categories = [12, 56, 21, 2, 2, 4, 2]
    assert common == [86] and [a[86] for a in valid] == [75, 51, 16]
    assert all(rao_n not in a for a in valid) and death_n == []
    assert in_tenth_pct_range(56, 107, 523) and in_tenth_pct_range(93, 107, 869)
    assert in_tenth_pct_range(51, misra_n, 593) and in_tenth_pct_range(42, 71, 592)
    return {
        "Rao_107_death": {
            "published_percent": 29.0,
            "published_numerator": death_x,
            "recalculated_percent_of_107": pct(death_x, rao_n),
            "denominator_exact_interval_open_left": [q_pair(death_lo), q_pair(death_hi)],
            "denominator_interval_decimals": [round(float(x), 8) for x in (death_lo, death_hi)],
            "compatible_integer_denominators": death_n,
        },
        "citation_rates": {
            "published_percentages": [t/10 for t in targets],
            "denominator_bound_inclusive": [1, rao_n],
            "separate_compatible_denominators": [sorted(c) for c in valid],
            "compatible_numerator_intervals_at_107_half_open": [
                [float(v) for v in row] for row in intervals],
            "compatible_numerator_counts_at_107": [
                int(rao_n in c) for c in valid],
            "unique_common_n": common[0],
            "compatible_inferred_numerators_not_unprinted_source_counts": [
                c[common[0]] for c in valid],
            "recalculated_at_common_n": [pct(c[86], 86) for c in valid],
            "nearest_integers_at_107": cmp,
            "recalculated_of_107": [pct(c, 107) for c in cmp],
        },
        "source_positive_controls": {
            "Rao_surgery_radiation_56_of_107": pct(56, rao_n),
            "Rao_male_93_of_107": pct(93, rao_n),
            "Rao_seven_explicit_treatment_categories_sum": sum(categories),
            "Rao_surgery_label_six_categories_sum": sum(categories[:6]),
            "Rao_surgery_label_share_if_disjoint_percent": pct(sum(categories[:6]), rao_n),
            "Misra_combined_category_51_of_86_via_2017_citing_article": pct(51, misra_n),
            "Misra_alive_42_of_71_with_outcomes": pct(42, 71),
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), ensure_ascii=False, sort_keys=True, indent=2))
