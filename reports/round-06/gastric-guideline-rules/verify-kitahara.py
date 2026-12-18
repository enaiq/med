#!/usr/bin/env python3
"""Replay aggregate categories from Kitahara et al. (1999), Table 1."""
import json
from decimal import Decimal,ROUND_HALF_UP
from pathlib import Path
s=json.loads(Path(__file__).with_name("kitahara-results.json").read_text())
# Columns correspond to ratio <=3, (3,7], >7.
a=s["published_diagnosed_cases_by_threshold_group"]["PGI_at_most_70"]
b=s["published_diagnosed_cases_by_threshold_group"]["PGI_above_70"]
counts={"CN2022":a[0],"CN2018":sum(a[:2]),"EN2022":sum(a)+b[0],"EN2018":sum(a)+sum(b[:2])}
assert all(s["case_counts_screen_positive"][key]==v for key,v in counts.items())
assert sum(a)+sum(b)==13
n=s["n_total"]-13
def candidates(percent):
    return [k for k in range(n+1) if (100*Decimal(k)/n).quantize(Decimal(".1"),rounding=ROUND_HALF_UP)==Decimal(percent)]
x,y=candidates("73.5"),candidates("62.4")
assert x==s["possible_TN_from_display_rounding"]["original_AND70_3_strict"]
assert y==s["possible_TN_from_display_rounding"]["original_OR30_3_strict"]
bound=min(x)-max(y)
assert bound==s["minimum_more_false_positives_for_OR70_3_strict_than_AND70_3_strict"]
print(json.dumps({"four_rule_positive_counts":counts,"strict_rule_minimum_excess":bound},indent=2))
