"""Recompute R216 bounds using published aggregates and exact fractions only."""
import json
from fractions import Fraction
from decimal import Decimal, localcontext


def text(q, places=8):
    with localcontext() as ctx:
        ctx.prec = 40
        return str((Decimal(q.numerator) / q.denominator).quantize(Decimal(10) ** -places))


# On the common clock at 60 months at least one of the seven
# remains under observation if the published range extends to 121.
n = 7
horizon = 60
max_followup = 121
zero_deaths = 0
half_percent_point = Fraction(1, 200)
quoted_os = Fraction(86, 100)
lo, hi = quoted_os - half_percent_point, quoted_os + half_percent_point

# Enumerate mathematical risk-set states, not patient data or reconstructed
# observations. Tied failures with censoring after events give the same
# product as their successive factors with no intervening censors.
todo = [(n, 0, 0, Fraction(1))]
states = set()
while todo:
    risk, events, first_failure_risk, s = todo.pop()
    record = (risk, events, first_failure_risk, s)
    if record in states:
        continue
    states.add(record)
    if risk > 1:
        todo.append((risk - 1, events, first_failure_risk, s))
        todo.append((risk - 1, events + 1, first_failure_risk or risk,
                     s * Fraction(risk - 1, risk)))

matching = sorted({(e, f, s) for _, e, f, s in states if lo <= s < hi})
with_zero = sorted({s for _, e, _, s in states if e == zero_deaths})
assert matching == [(1, 7, Fraction(6, 7))]
assert with_zero == [Fraction(1)]
assert max_followup > horizon
assert max(s for _, e, _, s in states if e >= 2) == Fraction(5, 7)
assert max(s for _, e, f, s in states if e == 1 and f <= 6) == Fraction(5, 6)

first_reasons = [60, 34, 7]
before_quality = 124 - sum(first_reasons)
after_quality = before_quality - 5
included = 23
assert sum(first_reasons) == 101
assert before_quality == 6 + 17 == included
assert after_quality == 18

result = {
    "citation": {
        "clock_months": horizon,
        "source_n": n,
        "source_deaths_in_followup": zero_deaths,
        "source_followup_months": {"median": 36, "min": 4, "max": max_followup},
        "zero_death_standard_KM_percent": [text(s * 100) for s in with_zero],
        "quoted_percent": 86,
        "100_minus_quoted_percent_points": 14,
        "difference_infimum_with_rounding_percentage_points": text((1 - hi) * 100),
        "standard_KM_86_rounding_matches": [
            {"deaths": e, "first_failure_risk_set": f, "KM_percent": text(s * 100)}
            for e, f, s in matching
        ],
        "two_plus_deaths_upper_percent": text(Fraction(5, 7) * 100),
        "one_death_with_risk_at_most_six_upper_percent": text(Fraction(5, 6) * 100),
        "parotid_mass_parent_and_subsets": {"total": 1268, "BCA": 81, "BCAC": 7, "BCA_plus_BCAC": 81 + 7},
    },
    "screening": {
        "full_text_assessed": 124,
        "separate_first_exclusion_reasons": first_reasons,
        "first_excluded_sum": sum(first_reasons),
        "additional_quality_excluded": 5,
        "remaining_after_first": before_quality,
        "remaining_after_both_if_disjoint": after_quality,
        "published_included": included,
        "difference": included - after_quality,
        "included_design_types_sum": 6 + 17,
    },
    "bilingual_same_group_sizes": {"Warthin": 52, "basal_cell_labeled": 27},
}
print(json.dumps(result, indent=2, sort_keys=True))
