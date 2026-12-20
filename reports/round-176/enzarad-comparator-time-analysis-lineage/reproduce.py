#!/usr/bin/env python3
"""Offline unit, subgroup-membership and arithmetic checks on published totals."""
from decimal import Decimal as D, ROUND_HALF_UP
import json
from pathlib import Path


def percent(x, n, digits=".01"):
    return (100 * D(x) / D(n)).quantize(D(digits), rounding=ROUND_HALF_UP)


def main():
    d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    r, m = d["randomisation"], d["mfs_ci"]
    assert sum(r["n"]) == r["total"] == 802
    assert list(map(sum, zip(m["component_metastasis"], m["component_death_before_metastasis"]))) == m["event_people"]
    assert sum(m["event_people"]) == m["total_events"] == 207
    assert [sum(m[k]) for k in ("component_metastasis","component_death_before_metastasis")] == [96,111]
    assert d["comparator_labels"]["formal_design"] == d["comparator_labels"]["cn_recap"] != d["comparator_labels"]["jco_mfs_component_sentence"]
    print("MFS-CI: 46 + 52 = 98; 50 + 59 = 109; 96 metastasis + 111 deaths = 207")
    print(f"Share of composite events from deaths before recorded metastasis: {percent(111,207)}%")

    s = d["safety"]
    severe = [sum(v[2:]) for v in s["worst_grade_n"]]
    assert list(map(sum, s["worst_grade_n"])) == s["any_event_people"] == [395,391]
    assert severe == s["worst_grade_3_to_5_people"] == [185,185]
    assert s["population_n"] == [400,399]
    sw = [percent(x,n) for x,n in zip(severe,s["population_n"])]
    assert sw == [D("46.25"),D("46.37")]
    print(f"Each participant counted at worst CTCAE grade; {severe} of {s['population_n']}: {sw[0]}% and {sw[1]}%")

    g = d["pelvic"]
    plan, other = map(sum, (g["planned_by_arm"], g["not_planned_by_arm"]))
    a, b = g["planned_actual"], g["not_planned_actual"]
    assert plan + other == r["total"]
    assert [plan,other,a,b,plan-a,other-b] == [324,478,299,36,25,442]
    assert (a+b, plan-a+b) == (335,61)
    assert plan - g["cN1_with_plan"] == g["other_with_plan_as_printed"] == 236
    assert [percent(plan,802), percent(a+b,802)] == [D("40.40"),D("41.77")]
    print(f"Plan-by-actual 2x2: ({a}, {plan-a}); ({b}, {other-b}); actual totals {a+b}; discrepancies {plan-a+b}")

    v = d["design_versions"]
    assert v["early_primary"] != v["changed_primary"]
    assert v["published_version_4_date"] < v["analysis_event_cutoff"] < v["database_lock"]
    assert v["trigger_mfs_ci_event"] < m["total_events"]
    print(f"Protocol change {v['published_version_4_date']}; trigger {v['trigger_mfs_ci_event']}; final {m['total_events']}; lock {v['database_lock']}")


if __name__ == "__main__":
    main()
