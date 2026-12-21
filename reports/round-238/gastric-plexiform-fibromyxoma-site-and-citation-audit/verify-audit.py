#!/usr/bin/env python3
"""Reproduce the published aggregate arithmetic. No packages or network needed."""
import json
from pathlib import Path

def tenths_percent(numer, denom):
    return (2000 * numer + denom) // (2 * denom)

def fmt(p):
    return f"{p // 10}.{p % 10}%"

def solve(x):
    review = x["review"]
    rows = review["locations"]
    total, n = review["reported_total"], review["location_n"]
    ordered = [c for _, c, _ in rows]
    implied = [
        k for k in range(max(ordered), total + 1)
        if all(tenths_percent(c, k) == printed for _, c, printed in rows)
    ]
    assert implied == [n]
    published_coverage = sum(ordered)
    assert (total, n, published_coverage) == (139, 138, 137)
    pc = [tenths_percent(c, review["ulcer_n"]) for c in review["ulcer_count"]]
    assert sum(review["ulcer_count"]) == review["ulcer_n"]
    assert pc == review["ulcer_print_tenths_percent"]
    adult_comparison = []
    for c in x["adult_cohorts"]:
        site_n = sum(c["site_counts"].values())
        assert site_n == c["n"] and c["age"][0] >= 18
        adult_comparison.append({
            "name": c["name"], "site_total": site_n, "n": c["n"], "age_years": c["age"]
        })
    ref = x["bibliography"]
    z = ref["zheng_visible_reference_numbers"]
    matched = ref["zheng_same_work_numbers"]
    assert len(set(z)) == 9 and set(matched).issubset(z) and len(set(matched)) == 2
    control = ref["ren_same_printed_page_span_different_ids"]
    assert len({r["pages_printed"] for r in control}) == 1
    assert len({r["doi"] for r in control}) == len({r["pmid"] for r in control}) == 2
    return {
        "location": {
            "review_total": total, "printed_location_n": n,
            "site_count_sum": published_coverage,
            "printed_location_n_minus_category_sum": n - published_coverage,
            "whole_review_n_minus_printed_location_n": total - n,
            "unique_common_denominator_at_one_decimal": implied,
            "gastric_site_sum": sum(ordered[:4]),
            "additional_site_category_sum": sum(ordered[4:]),
            "printed_tenths_percent_sum": sum(p for _, _, p in rows),
            "rows": [[site, c, fmt(tenths_percent(c, n))] for site, c, _ in rows],
            "first_site_rounding_by_candidate_denominator": {
                str(k): fmt(tenths_percent(ordered[0], k)) for k in (137, 138, 139)
            }
        },
        "same_review_arithmetic_control": {
            "ulcer_status_n": review["ulcer_n"], "recovered_rates": [fmt(a) for a in pc]
        },
        "separate_adult_cohort_controls": adult_comparison,
        "bibliographic_identity": {
            "numbered_refs": len(z), "references_after_merging_the_exact_pair": len(z) - 1,
            "merged_reference_numbers": matched,
            "merged_doi": ref["zheng_same_work_doi"],
            "control_combined_span_one_distinct_article_identifiers_two": control
        }
    }

if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    print(json.dumps(solve(data), ensure_ascii=False, indent=2))
