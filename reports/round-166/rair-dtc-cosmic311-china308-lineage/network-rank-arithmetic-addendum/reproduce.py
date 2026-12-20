#!/usr/bin/env python3
"""Offline exact decimal checks of published NMA counts and ranks."""
import json
import sys
from decimal import Decimal as D
from pathlib import Path


def nma_row(row):
    numeric = [D(x) for x in row if x is not None]
    k = len(numeric)
    total = sum(numeric)
    expected = D(50 * k)
    tolerance = D("0.005") * k
    return k, total, expected, total - expected, tolerance


def main(d):
    rank = d["pfs"]
    scores = {m: nma_row(r) for m, r in rank["rows"].items()}
    bad = []
    for m, (k, total, expected, delta, tolerance) in scores.items():
        print(f"PFS {m} mo: K={k}, sum={total}%, expected={expected}%, delta={delta}, tolerance={tolerance}")
        if abs(delta) > tolerance:
            bad.append(m)
    assert bad == ["9", "18"]
    for m, duplicate in [("9", "44.90"), ("18", "92.18")]:
        row = rank["rows"][m]
        names = [arm for arm, value in zip(rank["columns"], row) if value == duplicate]
        assert len(names) == 2
        k, total, expected, delta, tolerance = scores[m]
        print(f"{m} mo repeated {duplicate}%: {', '.join(names)}; conditional balance={expected-total+D(duplicate)}%")
    assert scores["18"][1] > D(400)
    assert D("92.18") - D("74.29") == D("17.89")
    os = d["os_scale_control"]
    observed = [D(x) for x in os["row"] if x is not None]
    assert abs(sum(observed) - D(len(observed)) / 2) <= D("0.005") * len(observed)
    assert (D(os["apatinib_text_pct"]) / 100).quantize(D(".01")) == D(os["row"][4])
    print("OS 18-month table interpreted as proportions, sum:", sum(observed))
    enroll = d["enrollment"]
    full = sum(a + b for _, a, b in enroll["rows"])
    assert full == enroll["published_total"]
    select = next(row for row in enroll["rows"] if row[0] == "NCT01321554")[1:]
    assert [sum(v) for v in enroll["select_printed_sex"]] == select
    assert [sum(v) for v in enroll["select_original_sex"]] == enroll["select_arms"]
    corrected = full - sum(select) + sum(enroll["select_arms"])
    assert (full, corrected, corrected - full) == (1760, 1805, 45)
    print(f"Baseline total from 9 rows: {full}; with only the SELECT denominator replaced: {corrected} (+{corrected - full})")


if __name__ == "__main__":
    if "--stdin" in sys.argv:
        main(json.load(sys.stdin))
    else:
        main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
