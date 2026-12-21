#!/usr/bin/env python3
"""AUGMENT 刊载成人聚合数复算；标准库、离线。"""
import json
from decimal import Decimal
from pathlib import Path


def rounded_percent_candidates(n, p):
    """非负整数百分比：按通常 half-up 的半开区间。"""
    return [k for k in range(n + 1)
            if (2 * p - 1) * n <= 200 * k < (2 * p + 1) * n]


def pct(k, n):
    return 100 * Decimal(k) / Decimal(n)


def main():
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    old, young = [e["age_table"][key] for key in ("ge70", "lt70")]
    assert [sum(old[k][i] + young[k][i] for i in range(2))
            for k in ("n", "orr", "cr")] == [358, 234, 93]
    assert [old["n"][i] + young["n"][i] for i in range(2)] == [178, 180]
    for row in (old, young):
        assert [sum(row[h][i] for h in ("fl", "mzl")) for i in range(2)] == row["n"]
        for label in ("orr", "cr"):
            for n, count, p in zip(row["n"], row[label], row[label + "_printed_pct"]):
                assert count in rounded_percent_candidates(n, p)
                if row is old:
                    assert rounded_percent_candidates(n, p) == [count]
    for label in ("orr", "cr"):
        assert [old[label][i] + young[label][i] for i in range(2)] == e["itt"][label]
        for n, count, pct_print in zip(e["itt"]["n"], e["itt"][label], e["itt"][label + "_printed_pct"]):
            assert count in rounded_percent_candidates(n, pct_print)
    a, b = old["n"]
    p_control_zh = e["chinese_review"]["age_ge70_orr_pct"][1]
    assert rounded_percent_candidates(b, p_control_zh) == []
    assert rounded_percent_candidates(a, p_control_zh) == [old["cr"][0]]
    assert old["orr"][1] == p_control_zh
    assert old["orr_printed_pct"][1] - p_control_zh == 33
    assert [sum(old[k][i] + young[k][i] for i in range(2)) for k in ("fl", "mzl")] == [295, 63]
    o, c = old["orr"]
    cr1, cr2 = old["cr"]
    print(f"≥70 ORR: {o}/{a} = {pct(o,a):.6f}%; {c}/{b} = {pct(c,b):.6f}%")
    print(f"≥70 CR : {cr1}/{a} = {pct(cr1,a):.6f}%; {cr2}/{b} = {pct(cr2,b):.6f}%")
    print(f"≥70 control counts for a printed 26%: {rounded_percent_candidates(b, p_control_zh)}")
    print(f"≥70 displayed ORR gap: original {81-59:d} pp vs Chinese {81-26:d} pp")
    a0, b0 = map(Decimal, e["age_ge70_pfs"]["medians_months"])
    assert a0 - b0 == Decimal("10.6")
    total = 100 * (1 - Decimal(e["itt"]["irc_pfs_hr"]))
    fl = 100 * (1 - Decimal(e["fl"]["irc_pfs_hr"]))
    assert total == Decimal("54") and fl == Decimal("60")
    print(f"PFS relative-hazard arithmetic: ITT {total:.0f}%, FL {fl:.0f}%")
    print("PASS")


if __name__ == "__main__":
    main()
