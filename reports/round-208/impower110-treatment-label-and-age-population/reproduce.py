#!/usr/bin/env python3
"""IMpower110 public aggregate denominator checks; stdlib, offline."""
import json
from decimal import Decimal
from pathlib import Path


def den_for(num, target10):
    """Nearest 0.1 percentage point, ties rounded upwards."""
    return [n for n in range(num, 1 + ((2000*num)//(2*target10-1)))
            if (2*target10-1)*n <= 2000*num < (2*target10+1)*n]


def pct(x, n):
    return Decimal(x) * Decimal(100) / Decimal(n)


def main():
    x = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    p = x["analysis_sets"]
    high = x["jto_high_age"]
    assert sum(p["randomized_by_arm"]) == 572
    assert 572 - p["not_in_wt_set"] == sum(p["any_wt_n"]) == 554
    assert sum(p["high_or_intermediate_wt_n"]) == 328
    assert sum(p["high_wt_n"]) == 205
    assert [sum(high[k][j] for k in ("lt65","65_74","ge75")) for j in range(2)] == [107,98]
    a, b = [sum(high[k]) for k in ("65_74","ge75")]
    assert [a,b] == x["chinese_table2"]["older_count_printed"] == x["chinese_control"]["older_count"]
    n = sum(p["high_wt_n"])
    p1,p2 = x["chinese_table2"]["older_pct_tenths"]
    assert den_for(a,p1) == [205]
    assert den_for(b,p2) == [205,206]
    assert set(den_for(a,p1)) & set(den_for(b,p2)) == {205}
    assert x["has_high_age"]["experimental"]["median_and_range"] == x["chinese_table2"]["median_and_range"]
    assert x["has_high_age"]["both_arms"]["median_and_range"] != x["chinese_table2"]["median_and_range"]
    assert x["chinese_table2"]["arm_printed"] == "Pembrolizumab"
    assert x["trial_comparison"][0] == x["chinese_control"]["arm_printed"] == "Atezolizumab"
    assert x["chinese_table2"]["os_hr_ci_printed"] == x["chinese_control"]["os_hr_ci"]
    print(f"65–74: {a}/{n} = {pct(a,n):.6f}%; >=75: {b}/{n} = {pct(b,n):.6f}%")
    print(f"Compatible denominators, jointly: {sorted(set(den_for(a,p1)) & set(den_for(b,p2)))}")
    print("Recorded labels (consensus / cited trial):",
          x["chinese_table2"]["arm_printed"], "/", x["trial_comparison"][0])
    print("PASS")


if __name__ == "__main__":
    main()
