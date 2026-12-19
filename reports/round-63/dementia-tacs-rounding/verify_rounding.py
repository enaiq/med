#!/usr/bin/env python3
"""R63：整数NPI的常规舍入与截断合并核验。所有判别均以整数和有理数执行。"""
import json
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path

x = json.loads(Path(__file__).with_name("inputs.json").read_text())

def interval(s):
    # 对正数，两位最近舍入区间和向零截断区间的保守闭包。
    f = F(s)
    return f-F("0.005"), f+F("0.010")

@lru_cache(maxsize=None)
def feasible(k, total, squares, cap):
    """是否有恰好 k 个 0..cap 的整数，达到规定的两矩。"""
    if k == 0:
        return total == 0 and squares == 0
    if not (0 <= total <= k*cap and total <= squares <= cap*total
            and total*total <= k*squares and (squares-total)%2 == 0):
        return False
    if cap == 0:
        return total == 0 and squares == 0
    full, rest = divmod(total,cap)
    if squares > full*cap**2 + rest**2:
        return False
    # 令 v 为一个最大观测；余下 k-1 个不超过 v。
    return any(feasible(k-1,total-v,squares-v*v,v)
               for v in range((total+k-1)//k, min(cap,total,isqrt(squares))+1))

def enumerate_arm(arm, cap, n_from=2):
    assert arm["minimum"] == 0
    ml,mu=interval(arm["reported_mean"])
    sl,su=interval(arm["reported_sd"])
    out=[]
    for n in range(n_from,arm["group_n"]+1):
        for total in range(n*cap+1):
            if not ml <= F(total,n) <= mu:
                continue
            row={"n":n,"sum":total}
            for ddof in (1,0):
                # 最大平方和用端点法；此处先留全部满足该必要条件的整数 q。
                full, rest=divmod(total,cap)
                q_max=full*cap**2+rest**2
                candidates=[q for q in range(total,q_max+1,2)
                            if sl**2 <= (F(q)-F(total**2,n))/(n-ddof) <= su**2]
                row["sample" if ddof else "population"]={
                    "square_sum_candidates_by_bounds":candidates,
                    # 固定一个0；上端只要求不超过 cap，进一步放宽。
                    "square_sums_feasible_integers":[q for q in candidates if feasible(n-1,total,q,cap)]
                }
            out.append(row)
    return out

sham={cap:enumerate_arm(x["sham"],cap) for cap in (24,25,26)}
assert [(a["n"],a["sum"]) for a in sham[24]]==[(8,71),(15,133),(16,142),(23,204)]
assert sham[24][0]["sample"]["square_sum_candidates_by_bounds"]==[1673,1675]
assert all(not a[k]["square_sums_feasible_integers"] for cap in (24,25) for a in sham[cap] for k in ("sample","population"))
assert any(a[k]["square_sums_feasible_integers"] for a in sham[26] for k in ("sample","population"))

ac=x["active_control"]
control=enumerate_arm(ac,ac["maximum"],ac["group_n"])
assert control[0]["sum"]==96 and 1146 in control[0]["sample"]["square_sums_feasible_integers"]
assert feasible(21,96-26,1146-26**2,26)  # 固定最小、最大值均出现
print(json.dumps({"rounding":"closed envelope of nearest and truncation at two decimals",
                  "sham_mean_envelope":[str(v) for v in interval(x["sham"]["reported_mean"])],
                  "sham_sd_envelope":[str(v) for v in interval(x["sham"]["reported_sd"])],
                  "sham_bounds":sham,
                  "feasible_active_sample_control":{"n":23,"sum":96,"sum_of_squares":1146,"min":0,"max":26}},
                 ensure_ascii=False,indent=2))
