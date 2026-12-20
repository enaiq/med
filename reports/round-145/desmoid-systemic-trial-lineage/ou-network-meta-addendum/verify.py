#!/usr/bin/env python3
"""Offline aggregate checks of the Ou desmoid meta-analysis reporting."""
import json
from itertools import product
from pathlib import Path
from sys import argv, stdin


def components(edges):
    groups = []
    for x, y in edges:
        g = {x, y}
        merge = [k for k in groups if g & k]
        for k in merge:
            g |= k
            groups.remove(k)
        groups.append(g)
    return sorted(tuple(sorted(g)) for g in groups)


def main(data):
    trials = data["trials"]
    total = data["ou_text_total"]
    n_randomized = sum(sum(v["randomized"]) for v in trials)
    n_safety = sum(sum(v["ou_table_2_arms"]) for v in trials)
    assert n_randomized == 301 and n_safety == 296 and total == 295
    assert all(v["ou_table_2_arms"] == v["safety"] for v in trials)
    print("study table randomized / arm table safety / prose", n_randomized, n_safety, total)
    choices = ("randomized", "safety", "response_analysis")
    matches = []
    for labels in product(*[[k for k in choices if k in t] for t in trials]):
        nums = tuple(sum(t[k]) for t, k in zip(trials, labels))
        if sum(nums) == total:
            matches.append(nums)
    assert sorted(matches) == [(84, 70, 141), (87, 66, 142)]
    print("conditional combinations for the prose total", sorted(matches))
    for t, expected_percent in zip(trials, (31, 36, 35)):
        k = sum(t["randomized_male"])
        n = sum(t["randomized"])
        assert round(100*k/n) == expected_percent
        printed = t["ou_table_1_male_percent"]
        assert printed in (k, expected_percent)
        print(t["id"], f"male count {k}/{n} -> {100*k/n:.6f}%; printed {printed}%")
    exp, ctrl = trials[1]["response"]
    observed = [100*k/n for k, n in (exp, ctrl)]
    p = data["ou_desmopaz_printed_orr_percent"]
    x = trials[1]
    assert round(observed[0]) == 37 and p[0] == exp[0] == 17
    assert p[1] == round(observed[1]) == 25
    assert x["ou_table_1_median_age"] not in [x["source_whole_median_age"], *x["source_arm_medians_age"]]
    print("DESMOPAZ printed / source ORR contrast (percentage points):",
          f"{p[0]-p[1]:.6f}", f"{observed[0]-observed[1]:.6f}")
    h = data["ou_pfs"]
    assert h["pazopanib_text_hr"] == h["defi_table_nirogacestat_vs_placebo_hr"]
    assert h["pazopanib_table_hr"] == "NM"
    assert h["defi_text_median_months"] == h["defi_primary_medians_months"][1]
    assert h["defi_primary_medians_months"] == h["defi_table_medians_months"]

    edges = [t["arms"] for t in trials]
    nodes = components(edges)
    shared = {"pazopanib": "vegf_tki", "sorafenib": "vegf_tki"}
    merged = components([[shared.get(x, x) for x in e] for e in edges])
    assert len(nodes) == 2 and len(merged) == 1
    print("components by agent", nodes)
    print("components after class pooling", merged)
    print("PASS")


if __name__ == "__main__":
    if len(argv) == 2 and argv[1] == "--stdin":
        main(json.load(stdin))
    else:
        main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
