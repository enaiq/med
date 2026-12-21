#!/usr/bin/env python3
"""Recompute TROPiCS-02 public aggregate counts and rounding, offline."""
import json
from fractions import Fraction
from pathlib import Path


def nearest_whole_percent(n, d):
    p = Fraction(100 * n, d)
    q, r = divmod(p.numerator, p.denominator)
    return q + (2 * r >= p.denominator)


def percent(n, d):
    return float(Fraction(100 * n, d))


doc = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
a = doc["clinical_aggregates"]
itt, low, zero = (a[k] for k in ("itt", "her2_low", "her2_ihc0"))
her, trop = (a[k] for k in ("her2_evaluable", "trop2_evaluable"))
cn, cn2 = (a[k] for k in ("china_tech_review", "china_new_drug"))
assert sum(itt["randomized"]) == itt["n"] == 543 < itt["screened"] == 776
assert [sum(x) for x in zip(low["n"], zero["n"])] == her["n_by_arm"] == [250, 250]
assert [sum(zero["n"]), sum(low["n"])] == her["n_subgroup"] == [217, 283]
assert sum(her["n_by_arm"]) == sum(her["n_subgroup"]) == her["n_total"] == 500
assert cn["n_on_recruitment_and_randomization"] == her["n_total"]
assert [m - n for m, n in zip(itt["randomized"], her["n_by_arm"])] == [22, 21]
assert cn["her2_low_label_pfs_median"] == cn2["pfs_median"] == itt["pfs_median"] != low["pfs_median"]
for label, row, totals in (("ITT", itt, itt["randomized"]), ("HER2-low", low, low["n"]),
                           ("HER2 IHC0", zero, zero["n"])):
    observed = [nearest_whole_percent(n, d) for n, d in zip(row["orr_n"], totals)]
    assert observed == row["orr_pct_display"]
    print(label, *(f"{n}/{d} = {percent(n,d):.6f}%" for n, d in zip(row["orr_n"], totals)))
assert cn["her2_low_context_orr_pct"] == low["orr_n"] != low["orr_pct_display"]
pct_a, pct_b = (Fraction(100*n, d) for n,d in zip(low["orr_n"], low["n"]))
actual_diff = pct_a - pct_b
printed_diff = cn["her2_low_context_orr_pct"][0] - cn["her2_low_context_orr_pct"][1]
print(f"HER2-labelled {her['n_total']}/{itt['n']} = {percent(her['n_total'],itt['n']):.6f}%")
print(f"ORR differences: {float(actual_diff):.6f} pp vs reported {printed_diff:.2f} pp;"
      f" divergence {float(printed_diff - actual_diff):.6f} pp")
assert sum(trop["n_by_arm"]) == trop["n_total"] == trop["score_lower_n"] + trop["score_higher_n"]
assert trop["n_total"] == 462 and trop["n_total"] != her["n_total"]
exp, hi = trop["expression_present_n"], trop["score_higher_n"]
assert [nearest_whole_percent(n, trop["n_total"]) for n in (exp, hi)] == cn2["print_percent_present_and_higher"]
print(f"Trop-2: {trop['n_total']}/{itt['n']} available ({percent(trop['n_total'],itt['n']):.6f}%),"
      f" {exp}/{trop['n_total']} observed ({percent(exp,trop['n_total']):.6f}%),"
      f" {hi}/{trop['n_total']} higher score ({percent(hi,trop['n_total']):.6f}%)")
s = doc["sources"]
interim = sum(s["lancet_os"]["os_events_by_arm"])
extended = s["asco_1003"]["os_events_total"]
assert interim == 390 and interim + sum(s["asco_1003"]["new_events_by_arm"]) == extended == 437
print("OS event counts at separate cuts:", interim, extended)
print("PASS")
