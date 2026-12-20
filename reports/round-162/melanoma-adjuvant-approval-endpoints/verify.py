#!/usr/bin/env python3
"""Reproduce documented clinical aggregate and calendar checks, offline."""
from datetime import date
from fractions import Fraction
from math import erfc, exp, hypot, log, sqrt
from pathlib import Path
from statistics import NormalDist
import json
import sys


def fmt(xs, places=2):
    return "/".join(f"{x:.{places}f}" for x in xs)


def prop_pct(n, total):
    return float(100 * Fraction(n, total))


def main(e):
    d = e["approval_dates"]
    t, k, j = (d[i] for i in ("cm238", "cm76k", "jho_cm238_row"))
    assert j["NCT"] == t["NCT"] != k["NCT"]
    assert j["n_per_arm"] == t["n_per_arm"] == [453, 453]
    assert k["n_per_arm"] == [526, 264]
    days = []
    for field in ("FDA", "EC"):
        assert j[field] == k[field] != t[field]
        days.append((date.fromisoformat(j[field]) - date.fromisoformat(t[field])).days)
    assert days == [2123, 1848]
    print(f"Approval crosswalk: 238 vs 76K randomized totals "
          f"{sum(t['n_per_arm'])}/{sum(k['n_per_arm'])}; US/EU date gaps {days[0]}/{days[1]} days")

    h = e["later_table"]
    ed = h["tcr_cm238"]
    f, n = h["cm238_4yr"], h["cm238_9yr"]
    assert ed["os_table_ci"] == f["os_ci"] and ed["os_body_ci"] == n["os_ci"]
    assert ed["os_table_ci"] != n["os_ci"] != n["melanoma_death_ci"]
    assert ed["followup_body_label_at_107"] == "median" and n["min_followup_months"] == 107
    assert f["os_ci_level_pct"] == 95 and n["os_ci_level_pct"] == 95.03
    stages = []
    for data in (h["cm238_early_stage_counts_per_arm"], f["stage_counts_per_arm"]):
        assert [sum(arm) for arm in zip(*data)] == [453, 453]
        per_stage = [sum(n) for n in data]
        assert (per_stage[0] + per_stage[3]) == 315
        max_pct = prop_pct(per_stage[0] + per_stage[3], 906)
        assert max_pct < ed["stage_pct"][0] - 0.5
        stages.append((per_stage, fmt([prop_pct(n, 906) for n in per_stage[:3]])))
    print(f"238 AJCC7 stages: first {stages[0][0]} ({stages[0][1]}%), "
          f"four-year {stages[1][0]} ({stages[1][1]}%); IIIB cap {max_pct:.2f}% < 36.5%")
    print(f"238 OS: TCR table/four-year {f['os_ci']} ({f['os_ci_level_pct']}%); "
          f"TCR body/nine-year {n['os_ci']} ({n['os_ci_level_pct']}%); "
          f"minimum follow-up={n['min_followup_months']} mo; four-year deaths={sum(f['death_counts'])}")

    w = e["c238_first"]
    p0, p1 = w["pdl1_under5"], w["pdl1_atleast5"]
    assert w["cn_higher_cmp"] == ">" != w["official_higher_cmp"]
    assert w["official_higher_cmp"] == ">="
    assert 5 >= 5 and not (5 > 5)
    assert [a+b+c for a,b,c in zip(p0["n"], p1["n"], w["pdl1_indeterminate_or_unreported_n"])] == w["randomized_itt_per_arm"]
    residual = [a-b-c for a,b,c in zip(w["rfs_event_counts"], p0["rfs_events"], p1["rfs_events"])]
    assert residual == [9, 6]
    ci_z = NormalDist().inv_cdf(.975)
    x0,l0,u0 = p0["hr_ci"]
    x1,l1,u1 = p1["hr_ci"]
    difference = log(x1/x0)
    se = hypot(log(u0/l0), log(u1/l1)) / (2*ci_z)
    ratio = exp(difference)
    l, u = exp(difference - ci_z*se), exp(difference + ci_z*se)
    probability = erfc(abs(difference) / (sqrt(2)*se))
    assert abs(probability - w["pmda_interaction_p"]) < .003
    print(f"238 PD-L1 RFS: <5% {p0['n']}; >=5% {p1['n']}; remainder n "
          f"{w['pdl1_indeterminate_or_unreported_n']}, residual events {residual}; "
          f"approx HR ratio={ratio:.6f} [{l:.6f},{u:.6f}] p={probability:.6f}")
    print("238 grade 3/4 AE any cause/related: " +
          " and ".join(fmt([prop_pct(k,n) for k,n in zip(w[key], w["treated_n"])],1) + "%"
                       for key in ("grade_3_or_4_all_cause_n","grade_3_or_4_related_n")))

    a = e["k054"]
    gaps = [n-m for n,m in zip(a["randomized_itt_per_arm"],a["treated_n"])]
    assert gaps == [5,3]
    first = [sum(y) for y in zip(*a["early_event_counts_by_category"])]
    late = a["later_rfs_total_by_arm"]
    assert first == a["early_rfs_total_by_arm"] == [135,216]
    added = [b-a for a,b in zip(first,late)]
    assert added == a["later_added_by_arm"] == [55,67]
    assert sum(first) + sum(added) == sum(late) == 473
    trigger_gap = a["os_trigger_death_n"] - a["dead_at_late_7yr"]
    assert trigger_gap == 94 and a["os_trigger_years_from_last_randomization"] == 10
    assert a["os_emitted_in_cited_7yr_report"] is False
    print(f"054: ITT {a['randomized_itt_per_arm']}; safety {a['treated_n']}; "
          f"RFS events {first} -> {late} (added {added}); "
          f"reported deaths {a['dead_at_late_7yr']}, distance to event-count trigger {trigger_gap}")


if __name__ == "__main__":
    if sys.argv[1:] == ["--stdin"]:
        main(json.load(sys.stdin))
    else:
        main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
