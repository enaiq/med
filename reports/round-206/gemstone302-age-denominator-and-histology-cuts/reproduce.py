#!/usr/bin/env python3
"""GEMSTONE-302 已刊成人聚合计数复算，Python标准库。"""
import json
from decimal import Decimal
from pathlib import Path


def pct(num, den):
    return Decimal(num) * 100 / Decimal(den)


def denominators_for_tenth(num, target10):
    """百分数一位小数按 half-up，使用闭/开整数区间。"""
    first = max(1, num)
    last = (2000 * num) // (2 * target10 - 1)
    return [n for n in range(first, last + 1)
            if (2 * target10 - 1) * n <= 2000 * num < (2 * target10 + 1) * n]


def crosses_one(ci):
    return Decimal(ci[0]) < 1 < Decimal(ci[1])


def main():
    x = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    flow, age = x["trial_flow"], x["ema_age_baseline"]
    total = sum(flow["randomized_by_arm"])
    elderly = sum(age["ge65_by_arm"])
    assert total == flow["randomized"] == 479
    assert flow["screened"] - flow["ineligible"] == total
    assert elderly == age["ge65_total"] == x["aging_consensus"]["ge65_n"] == 186
    for j, n in enumerate(flow["randomized_by_arm"]):
        assert age["ge65_by_arm"][j] + age["lt65_by_arm"][j] == n
    assert format(pct(elderly,total), ".1f") == age["ge65_pct"]
    assert format(pct(elderly,flow["screened"]), ".1f") == x["aging_consensus"]["ge65_printed_pct"]
    candidates = denominators_for_tenth(elderly,220)
    assert candidates == [844,845,846,847]
    assert flow["screened"] in candidates and total not in candidates
    print(f"≥65 randomized: {elderly}/{total} = {pct(elderly,total):.6f}%")
    print(f"Mixed rate: {elderly}/{flow['screened']} = {pct(elderly,flow['screened']):.6f}%")
    print(f"Denominator candidates for 186 at 22.0%: {candidates}")
    h0,h1 = x["histology_os_interim"], x["histology_os_later"]
    assert crosses_one(h0["nonsquamous"]["ci"]) and not crosses_one(h0["squamous"]["ci"])
    assert all(Decimal(h1[s]["ci"][1]) < 1 for s in ("nonsquamous","squamous"))
    assert sum(h0[s]["n_by_arm"][0] for s in ("nonsquamous","squamous")) == flow["randomized_by_arm"][0]
    assert sum(h0[s]["n_by_arm"][1] for s in ("nonsquamous","squamous")) == flow["randomized_by_arm"][1]
    assert crosses_one(x["aging_consensus"]["os_ci"])
    print(f"Non-squamous nominal OS upper bounds: {h0['nonsquamous']['ci'][1]} / {h1['nonsquamous']['ci'][1]}")
    print("PASS")


if __name__ == "__main__":
    main()
