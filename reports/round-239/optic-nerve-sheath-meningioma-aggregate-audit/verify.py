"""Reproduce the printed aggregate comparisons with Python 3 standard library."""
import json
from decimal import Decimal, ROUND_HALF_UP, ROUND_DOWN, localcontext


def rate(num, den):
    return Decimal(100)*Decimal(num)/Decimal(den)


def printed(num, den, precision, rounding=ROUND_HALF_UP):
    return format(rate(num, den).quantize(Decimal(precision), rounding=rounding), "f")


def counts(limit, target, precision, rounding=ROUND_HALF_UP):
    return [[j, n] for n in range(1, limit+1)
            for j in range(n+1) if printed(j, n, precision, rounding) == target]


def result():
    with localcontext() as ctx:
        ctx.prec = 40
        t = {
            "printed_total": 21, "male": 6, "female": 25,
            "printed_age_bounds_years": [12, 60],
            "sex_count_sum": 6+25, "sex_count_excess": 6+25-21,
            "subtype_counts": [15, 6], "subtype_count_sum": 15+6
        }
        d = {
            "printed_total": 23, "printed_group_counts": [16, 7],
            "group_count_sum": 16+7,
            "printed_female_percent": "86.94",
            "nearest_count_at_n23": min(range(24), key=lambda n: abs(rate(n, 23)-Decimal("86.94"))),
            "percent_20_over_23": printed(20, 23, "0.00000001"),
            "half_up_percent_20_over_23": printed(20, 23, "0.01"),
            "truncated_percent_20_over_23": printed(20, 23, "0.01", ROUND_DOWN),
            "half_up_candidates_through_n23": counts(23, "86.94", "0.01"),
            "truncation_candidates_through_n23": counts(23, "86.94", "0.01", ROUND_DOWN),
            "same_cohort_visual_categories_printed_percent": ["65.22", "30.43", "4.35"],
            "same_cohort_visual_categories_counts_at_n23": [
                [j for j in range(24) if printed(j, 23, "0.01") == p]
                for p in ("65.22", "30.43", "4.35")
            ]
        }
        hk = {
            "reported_adult_total": 24, "age_bounds_years": [24, 80],
            "mean_age_years": 51, "printed_female_percent": "83",
            "female_candidates_at_n24_half_up": [
                j for j in range(25) if printed(j, 24, "1") == "83"
            ]
        }
        assert t["sex_count_sum"] == 31 and t["subtype_count_sum"] == 21
        assert d["nearest_count_at_n23"] == 20 and d["group_count_sum"] == 23
        assert d["half_up_percent_20_over_23"] == "86.96"
        assert d["truncated_percent_20_over_23"] == "86.95"
        assert not d["half_up_candidates_through_n23"] and not d["truncation_candidates_through_n23"]
        assert d["same_cohort_visual_categories_counts_at_n23"] == [[15], [7], [1]]
        assert hk["female_candidates_at_n24_half_up"] == [20]
        return {"tongren_public_author_abstract": t, "wenzhou_journal_text": d,
                "hong_kong_adult_conference_check": hk}


if __name__ == "__main__":
    print(json.dumps(result(), indent=2, sort_keys=True))
