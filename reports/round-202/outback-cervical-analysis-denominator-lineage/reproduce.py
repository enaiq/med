#!/usr/bin/env python3
"""Reproduce aggregate identities and a crude-rate denominator sensitivity offline."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from json import loads
from pathlib import Path

e = loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
from_source = e["roles"]
guide, early, terminal = [from_source[k] for k in ("guideline_2023_printed", "abstract_2021", "journal_2023")]
printed = guide["reported_arms"]
randomized = terminal["randomized_arms"]
itt = terminal["eligible_itt_arms"]

assert sum(printed) == 928
assert sum(printed) - guide["stated_total"] == 9
assert sum(randomized) == terminal["randomized"] == early["recruited"] == 926
assert sum(itt) == terminal["eligible_itt"] == early["primary_analysis"] == guide["stated_total"] == 919
assert early["primary_analysis_arms"] == itt
assert printed == [itt[0], randomized[0]]
assert guide["stated_total"] - printed[0] == itt[1]
assert [a-b for a,b in zip(randomized,itt)] == [2,5]
print("Printed / randomized / eligible:", printed, randomized, itt)
print("Printed overage:", sum(printed) - guide["stated_total"])

started = early["started_adjuvant"]
f = Fraction(100*started, itt[0])
assert (Decimal(f.numerator)/Decimal(f.denominator)).quantize(Decimal("1"), rounding=ROUND_HALF_UP) == early["percent_started_of_eligible_experiment"]
assert itt[0] - started == 102
print(f"Started in eligible experimental arm: {started}/{itt[0]} = {float(f):.8f}%; difference: {itt[0]-started}")

d = terminal["os_deaths_as_of_cutoff"][1]
actual, printed_alt = Fraction(100*d,itt[1]), Fraction(100*d,printed[1])
delta = printed_alt - actual
assert delta == Fraction(-100*d*(printed[1]-itt[1]), itt[1]*printed[1])
print(f"Crude control death fraction (not five-year KM): {d}/{itt[1]} = {float(actual):.8f}%")
print(f"With printed control denominator: {d}/{printed[1]} = {float(printed_alt):.8f}%, delta {float(delta):.8f} pp")

v=e["versions"]
assert v["conference_2021"]["five_year_OS_percent"] == v["journal_2023_abstract"]["five_year_OS_percent"] == v["chinese_review_2026_citing_2023"]["five_year_OS_percent"]
assert v["conference_2021"]["five_year_PFS_percent"] == [63,61]
assert v["chinese_review_2026_citing_2023"]["five_year_PFS_percent"] == [63,62]
assert v["conference_2021"]["OS_fixed_time_test_p"] == .91 and v["journal_2023_abstract"]["OS_reported_p"] == .81
print("PASS")
