#!/usr/bin/env python3
"""Audit the two groups' printed survival time points without any person-level data."""
from pathlib import Path
from fractions import Fraction
import json

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
g = d["groups"]
a = g["adult_relapsed_or_refractory"]
b = g["mixed_newly_diagnosed"]
assert a["published_n"] + b["published_n"] == d["article"]["total_published_n"]
assert a["age_range_years"][0] >= 18 > b["age_range_years"][0]

def nearest_band_percent(s):
    places = len(s.partition('.')[2])
    tol = Fraction(1, 2 * 10**places)
    x = Fraction(s)
    return x - tol, x + tol

al, au = nearest_band_percent(a["one_year_PFS_percent"])
cl, cu = nearest_band_percent(a["two_year_PFS_percent"])
bl, bu = nearest_band_percent(b["one_year_PFS_percent"])
dl, du = nearest_band_percent(b["two_year_PFS_percent"])
n = a["published_n"]
max_event = au * Fraction(n - 1, n)
assert max_event < cl <= cu < al
assert dl > bu
for group in g.values():
    assert Fraction(group["two_year_OS_percent"]) <= Fraction(group["one_year_OS_percent"])
out = {"doi": d["article"]["doi"], "rates_in_percentage_units": True,
       "adult_group": {"one_year_display_band": [float(al),float(au)],
                       "two_year_display_band": [float(cl),float(cu)],
                       "any_drop_two_year_upper_bound": float(max_event),
                       "flat_two_year_lower_bound": float(al)},
       "mixed_group": {"one_year_display_band": [float(bl),float(bu)],
                       "two_year_display_band": [float(dl),float(du)],
                       "minimum_increase_even_with_rounding": float(dl - bu)}}
print(json.dumps(out, sort_keys=True, indent=2, ensure_ascii=False))
