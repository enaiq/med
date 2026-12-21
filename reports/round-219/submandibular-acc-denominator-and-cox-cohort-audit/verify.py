"""R219 arithmetic on published aggregate counts only."""
import json
from fractions import Fraction
from decimal import Decimal, localcontext


def numeric(v, places=8):
    with localcontext() as c:
        c.prec = 32
        return str((Decimal(v.numerator)/v.denominator).quantize(Decimal(10)**-places))


occult_lo, occult_hi = Fraction(1705, 100), Fraction(1715, 100)
occult_grid = [
    [p, n] for n in range(1, 39) for p in range(n + 1)
    if occult_lo <= Fraction(100 * p, n) < occult_hi
]
assert occult_grid == [[6, 35]]


def scanned_pair(p, n, published, max_denominator):
    exact_pct = Fraction(100 * p, n)
    low, high = Fraction(published * 2 - 1, 2), Fraction(published * 2 + 1, 2)
    assert exact_pct < low < high
    compatible = [d for d in range(p, max_denominator + 1) if low <= Fraction(100 * p, d) < high]
    return dict(numerator=p, published_denominator=n, published_percent=published,
                direct_percent=numeric(exact_pct),
                difference_to_interval_lower_pp=numeric(low - exact_pct),
                nearest_integer_compatible_denominators_retaining_numerator=compatible)


parotid = scanned_pair(8, 17, 62, 30)
submandibular = scanned_pair(19, 27, 73, 46)
assert parotid["nearest_integer_compatible_denominators_retaining_numerator"] == [13]
assert submandibular["nearest_integer_compatible_denominators_retaining_numerator"] == [26]
assert 931 - 42 == 477 + 412 == 889
assert 899 - 889 == 10
result = {
    "zhejiang_occult_nodes": {
        "published_pct": 17.1,
        "possible_integer_pairs_with_denominator_at_most_38": occult_grid,
        "compatible_pct": numeric(Fraction(600, 35)),
        "fixed_full_38_adjacent_percentages": [numeric(Fraction(600, 38)), numeric(Fraction(700, 38))],
    },
    "zhejiang_positive_controls": {
        "malignant_parent_136_over_580": numeric(Fraction(13600, 580)),
        "ACC_45_over_136": numeric(Fraction(4500, 136)),
        "recurrence_10_over_38": numeric(Fraction(1000, 38))
    },
    "tongren_printed_percent_count_pairs": {"parotid": parotid, "submandibular": submandibular},
    "tongren_SEER": {
        "completeness_screen_n": 931 - 42,
        "table_1_site_sum": 477 + 412,
        "printed_cox_explanatory_n": 899,
        "difference": 899 - (477 + 412)
    }
}
print(json.dumps(result, indent=2, sort_keys=True))
