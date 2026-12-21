#!/usr/bin/env python3
"""Offline arithmetic verification of published aggregate text."""
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json

p = Path(__file__).with_name("aggregate-inputs.json")
z = json.loads(p.read_text(encoding="utf-8"))
D = Decimal

def pct(k, n):
    return D(k) * 100 / D(n)

def show(d, p):
    return format(d.quantize(D(10) ** -p, rounding=ROUND_HALF_UP), "f")

def candidates(n, printed):
    places = len(printed.split(".")[-1])
    return [k for k in range(n + 1) if show(pct(k, n), places) == printed]

a = z["original_review_abstract"]
d = z["domestic_2025_section6"]
b = z["domestic_2024_abstract"]
N = a["total_reported"]
fr_mult = candidates(N, a["multiloculate_percent"])
fr_uni = candidates(N, a["unifocal_percent"])
assert fr_mult == [74] and fr_uni == [87]
assert d["described_review_size"] == N and d["described_multi_cyst_percent"] == a["multiloculate_percent"]

L, U = fr_mult[0], fr_uni[0]
min_both = max(0, L + U - N)
max_both = min(L, U)
compatible_cross_tabs = [
    {"unifocal_and_multiloculate": k,
     "unifocal_only_of_these_two_labels": U-k,
     "multiloculate_only_of_these_two_labels": L-k,
     "neither_label": N-U-L+k}
    for k in range(min_both, max_both + 1)
]
assert all(sum(t.values()) == N and min(t.values()) >= 0 for t in compatible_cross_tabs)

n_local = b["total_adults"]
p_local = b["multi_cyst_patients"]
assert p_local + b["single_cyst_patients"] == n_local
assert d["self_cited_domestic_population"] == n_local and d["self_cited_domestic_multiple"] == p_local
assert a["search_end_month"] < b["enrollment_end_month"]
out = {
    "printed_role_change": {"review_word": "multiloculate",
        "review_printed_percent": a["multiloculate_percent"], "chinese_printed_word": d["described_label"],
        "chinese_printed_percent": d["described_multi_cyst_percent"]},
    "same_denominator_121_only": {
        "unifocal_candidates": fr_uni, "multiloculate_candidates": fr_mult,
        "unifocal_percent_from_count": show(pct(U,N),9),
        "multiloculate_percent_from_count": show(pct(L,N),9),
        "intersection_count_bounds": [min_both, max_both],
        "feasible_cross_tabulations": len(compatible_cross_tabs),
        "if_unifocal_and_multifocal_exhaust": {
            "multifocal_count_complement": N-U,
            "multifocal_percent_from_complement": show(pct(N-U,N),9),
            "between_counts_percentage_point_gap": show(pct(L-(N-U),N),9),
            "printed_rounded_percentage_point_gap": show(D(a["multiloculate_percent"]) - D(show(pct(N-U,N),1)),1)
        }
    },
    "domestic_independent_published_series": {"adult_age_range_years": b["age_range_years"],
        "total": n_local, "classified_multiple": p_local, "classified_single": b["single_cyst_patients"],
        "multiple_percent": show(pct(p_local,n_local),1),
        "matches_same_count_in_2025_narrative": True,
        "local_enrollment_end_after_2023_review_search_end": True}
}
print(json.dumps(out, ensure_ascii=False, indent=2))
