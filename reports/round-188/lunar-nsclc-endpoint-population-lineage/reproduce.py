#!/usr/bin/env python3
"""Recalculate numeric statements from published group totals; no external access."""
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction
import json
from pathlib import Path


def percent(n, d, places=1):
    return (D(n) * 100 / D(d)).quantize(D(1).scaleb(-places), rounding=ROUND_HALF_UP)


def denominator_window(numerator, percent_shown, places):
    """For a positive rounded percentage, integer denominator d is in (lower, upper]."""
    center = Fraction(percent_shown)
    half_step = Fraction(1, 2 * 10**places)
    lower = 100 * numerator / (center + half_step)
    upper = 100 * numerator / (center - half_step)
    return lower, upper


def integers_in_window(lower, upper):
    return list(range(lower.numerator // lower.denominator + 1,
                      upper.numerator // upper.denominator + 1))


def total_by_column(left, right):
    return [a + b for a, b in zip(left, right)]


def fmt(xs):
    return " / ".join(str(x) for x in xs)


d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
e = d["economics"]
pub = d["aggregates"]
lancet, asco, esmo, china, fda = (pub[k] for k in ("lancet", "asco", "esmo", "china_comment", "fda"))
assert e["arm_n"] == lancet["randomized"] == asco["randomized"] == china["randomized"]
assert sum(e["arm_n"]) == e["theoretical_total"] == fda["revised_target"] == 276
recomputed = [percent(n, e["theoretical_total"]) for n in e["arm_n"]]
printed = list(map(D, e["printed_percent"]))
assert sum(printed) == D("106.0")
assert recomputed == [D("49.6"), D("50.4")]
bounds = denominator_window(e["arm_n"][1], e["printed_percent"][1], 1)
assert integers_in_window(*bounds) == []
print("Pei printed total (%) =", sum(printed), "; recomputed =", fmt(recomputed))
print("139 and 56.4%% denominator window: (%.9f, %.9f]; integer candidates = %s" %
      (*map(float, bounds), integers_in_window(*bounds)))

assert asco["pfs_ci_95"][0] < 1 < asco["pfs_ci_95"][1]
assert asco["os_ci_95"][1] < 1 and lancet["os_ci_95"][1] < 1
assert sum(esmo["baseline_qol"]) == 270
assert [a - b for a, b in zip(lancet["randomized"], esmo["baseline_qol"])] == [3, 3]
assert sum(lancet["safety"]) == 267
assert sum(fda["randomized"]) == fda["revised_target"] + 15 == 291
assert sum(fda["entered_treatment_by_randomized_arm"]) == sum(fda["safety_as_treated"]) == 282
assert total_by_column(china["ici"], china["docetaxel"]) == china["randomized"]
assert total_by_column(fda["ici"], fda["docetaxel"]) == fda["randomized"]
print("Lancet randomized and safety =", sum(lancet["randomized"]), sum(lancet["safety"]))
print("ASCO displayed PFS CI and OS CI =", asco["pfs_ci_95"], asco["os_ci_95"])
print("ESMO baseline QoL n =", fmt(esmo["baseline_qol"]))
print("FDA randomized, entered, as-treated =", *(sum(fda[x]) for x in
      ("randomized","entered_treatment_by_randomized_arm","safety_as_treated")))

t = fda["table_7"]
assert [n - c for n, c in zip(t["at_6_expected"], t["censored_to_6"])] == t["at_6_available"]
total_censored = total_by_column(t["censored_to_6"], t["censored_6_to_12"])
assert [n - c for n, c in zip(t["at_12_expected"], total_censored)] == t["at_12_available"]
tab_rates = [percent(n, g, 0) for n, g in zip(t["at_12_available"], t["at_12_expected"])]
assert list(map(int, tab_rates)) == t["at_12_table_percent"] != t["at_12_narrative_percent"]
print("FDA Table 7 12-month %:", fmt(percent(n, g, 4) for n, g in
      zip(t["at_12_available"], t["at_12_expected"])))

t = fda["table_8"]
fda_total = t["denominators"][-1]
assert fda_total == sum(t["denominators"][:2])
liver, brain = t["liver_metastasis_cells"], t["brain_metastasis_cells"]
assert sum(liver[:2]) == liver[-1]
assert percent(liver[-1], fda_total) == D(t["liver_metastasis_printed_total_percent"]) == D("15.5")
assert percent(liver[-1], fda_total, 0) != t["liver_metastasis_narrative_percent"]
assert sum(brain[:2]) != brain[-1]
assert percent(sum(brain[:2]), fda_total) == D("0.7")
assert percent(brain[-1], fda_total) == D(t["brain_metastasis_printed_total_percent"]) == D("1.4")
known = sum(t["tps_stratum_total_counts"])
assert known + t["tps_unknown"] == fda_total and known == 156
pct_tps_itt = [percent(n, fda_total) for n in t["tps_stratum_total_counts"]]
pct_tps_known = [percent(n, known) for n in t["tps_stratum_total_counts"]]
assert pct_tps_itt == list(map(D, t["tps_printed_percent"]))
assert pct_tps_known == [D("30.1"), D("51.3"), D("18.6")]
print("FDA Table 8 liver and brain, group sums:", sum(liver[:2]), sum(brain[:2]))
print("FDA Table 8 TPS %, ITT and known:", fmt(pct_tps_itt), ";", fmt(pct_tps_known))
