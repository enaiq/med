#!/usr/bin/env python3
"""从公开汇总数字重算，不需要第三方模块。"""
import json
from math import isqrt, sqrt
from pathlib import Path

x = json.loads(Path(__file__).with_name("inputs.json").read_text())
group_n = x["tang_randomized_per_arm"]
grids = []
for row in x["tang_table2"]:
    for arm in ("active", "sham"):
        # 原刊均值和 SD 均印至两位小数；取整方向均有利于发表值。
        mu, sd, a, b = row[arm]
        mu_max = max(mu - .005, min(mu + .005, (a + b) / 2))
        upper = sqrt(group_n / (group_n - 1) * max(0, (b - mu_max) * (mu_max - a)))
        gap = sd - .005 - upper
        grids.append({"row": row["name"], "arm": arm, "sample_sd_upper": round(upper, 8),
                      "min_printed_sd": round(sd - .005, 8),
                      "gap_if_positive": round(max(0, gap), 8)})
violations = [g for g in grids if g["gap_if_positive"] > 0]
assert len(grids) == 32 and [(g["row"], g["arm"]) for g in violations] == [("NPI", "sham")]

# 若 NPI 总分未作连续变换：均值取整区间 8.865 <= sum/n < 8.875；
# 固定整数和 q 及 0 到 M 后，端点与最多一个内部值使平方和最大。
sums_by_n = [(n, q) for n in range(1, group_n + 1) for q in range(24 * n + 1)
             if 8865*n <= 1000*q < 8875*n]
assert sums_by_n == [(15, 133), (23, 204)]
integer_upper = {}
for cap in (24, 25, 26):
    values = []
    for n, q in sums_by_n:
        k, r = divmod(q, cap)
        vmax = (k*cap**2 + r**2 - q*q/n) / (n-1)
        values.append({"effective_n": n, "sum": q, "sample_sd_upper": round(sqrt(vmax), 8)})
    integer_upper[cap] = values
assert all(v["sample_sd_upper"] < 12.205 for cap in (24, 25) for v in integer_upper[cap])

# 正对照的精确矩可行性：仅一个数学构造，不是参与者数据。
# 23 个[0,26]整数，和96，区间两端实际出现。
from functools import lru_cache
@lru_cache(None)
def feasible(k, a, b, cap):
    if k == 0: return (a, b) == (0, 0)
    if not (0 <= a <= k*cap and a <= b <= cap*a and a*a <= k*b):
        return False
    return any(feasible(k-1, a-v, b-v*v, v)
               for v in range(min(cap, a, isqrt(b)), 0, -1)) or (a == b == 0)
active_sum = 96
squares = [q for q in range(1000, 1300)
           if 5.815 <= sqrt((q - active_sum**2/23)/22) < 5.825
           and feasible(21, active_sum-26, q-26**2, 26)]
assert squares
active_q = squares[0]

t3=x["tang_table3"]
p_post = [r["name"] for r in t3 if r["p_end"] < .05]
p_month3 = [r["name"] for r in t3 if r["p_month3"] < .05]
assert len(t3)==13 and p_post == ["MMSE", "MoCA", "Delayed recall"] and p_month3==[]
assert [r["test"] for r in t3 if r["name"] in {"Delayed recall","MoCA"}] == ["rank", "rank"]
wang=x["wang_radiology"]
assert wang["week3_cognition_n"] == group_n*2
assert wang["month3_cognition_n"] == group_n*2 - wang["month3_dropped_active"] - wang["month3_dropped_sham"]
assert wang["women_active"] == x["tang_women"][0] and wang["women_sham"] == x["tang_women"][1]
print(json.dumps({
    "tang_table2_n23_cells": len(grids), "tang_table2_n23_upper_bounds": grids,
    "tang_table2_n23_bound_crossings": violations,
    "sham_NPI_integer_bounds_by_possible_printed_max": integer_upper,
    "active_NPI_positive_control_moments": {
        "n": 23, "min": 0, "max": 26, "sum": active_sum, "sum_of_squares": active_q,
        "mean": round(active_sum/23,8), "sample_sd": round(sqrt((active_q-active_sum**2/23)/22),8)},
    "tang_table3_unadjusted_printed_rows_at_nominal_p_lt_0p05": {"end":p_post, "month3":p_month3},
    "radiology_cognition_and_imaging_counts":wang,
    "canada_separate_registered_and_published_counts":x["canada"]},ensure_ascii=False,indent=2))
