#!/usr/bin/env python3
"""Check the reported time-window bound and ordered interval text."""
import json
from datetime import date
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
start = date.fromisoformat(d["conservative_earliest_diagnosis"])
last = date.fromisoformat(d["last_followup"])
anniv = start.replace(year=start.year + 25)
max_days = (last - start).days
max_years = Decimal(max_days) / Decimal(d["duration_unit_days_per_mean_gregorian_year"])
intervals = []
for row in d["printed_intervals"]:
    p, a, b = (Decimal(row[k]) for k in ("point", "first", "second"))
    intervals.append({**row, "printed_ascending": a <= b, "contains_point_if_numerically_ordered": min(a, b) <= p <= max(a, b)})
print(json.dumps({
    "adult_group_n": d["adult_group_n"],
    "maximum_days_under_same_clock": max_days,
    "maximum_calendar_months_under_same_clock": (last.year - start.year) * 12 + last.month - start.month,
    "maximum_years_decimal": str(max_years.quantize(Decimal("0.000001"))),
    "maximum_years_nearest_tenth": str(max_years.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)),
    "maximum_years_nearest_integer": str(max_years.quantize(Decimal("1"), rounding=ROUND_HALF_UP)),
    "earliest_25th_anniversary": anniv.isoformat(),
    "anniversary_after_last_followup_days": (anniv - last).days,
    "interval_checks": intervals,
}, ensure_ascii=False, indent=2, sort_keys=True))
