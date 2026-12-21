#!/usr/bin/env python3
"""Reproduce ordinary arithmetic from printed aggregate counts."""
from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path

a = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
w = a["wang"]
t = a["zheng"]["tiers"]

def display(n, d):
    return str((100 * Decimal(n) / Decimal(d)).quantize(
        Decimal("0.1"), rounding=ROUND_HALF_UP))

rendered = [display(row["n"], w["total"]) for row in w["rows"]]
printed = [row["pct"] for row in w["rows"]]
s_detail = [sum(g["detail_n"]) for g in t]
e_detail = [sum(g["detail_events"]) for g in t]
m = t[1]
o = {"round": a["round"],
     "wang": {
         "rows_n_total": sum(g["n"] for g in w["rows"]),
         "printed_proportions": printed,
         "printed_sum_pct": str(sum(Decimal(p) for p in printed)),
         "recomputed_proportions": rendered,
         "recomputed_sum_pct_at_display_precision": str(sum(Decimal(p) for p in rendered)),
         "rowwise_match": [p == q for p, q in zip(printed, rendered)],
         "sex_count_sums": [sum(g["sex"][i] for g in w["rows"]) for i in range(2)],
         "age_count_sums": [sum(g["age"][i] for g in w["rows"]) for i in range(2)],
     },
     "zheng": {
         "detail_counts_by_tier": s_detail,
         "printed_counts_by_tier": [g["printed_n"] for g in t],
         "detail_events_by_tier": e_detail,
         "printed_events_by_tier": [g["printed_events"] for g in t],
         "detail_n_total": sum(s_detail),
         "printed_tier_n_total": sum(g["printed_n"] for g in t),
         "total_events": sum(e_detail),
         "intermediate_rate_from_printed_tier_count": display(m["printed_events"], m["printed_n"]),
         "intermediate_rate_from_summing_detail_rows": display(e_detail[1], s_detail[1]),
     }}
print(json.dumps(o, ensure_ascii=False, indent=2, sort_keys=True))
