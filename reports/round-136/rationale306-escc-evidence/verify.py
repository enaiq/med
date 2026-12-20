#!/usr/bin/env python3
"""Recompute the published aggregate checks (standard library only, entirely offline)."""
from fractions import Fraction as F
import json
from math import erfc, floor, sqrt
from pathlib import Path

ev = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
D, R = ev["domestic"], ev["rationale"]
HALF = F(1, 200)  # half of one hundredth

def candidates(n, m, step=10):
    """Numerators measured in grid units; use a half-open rounding interval."""
    lo, hi = F(m) - HALF, F(m) + HALF
    return [k for k in range(100 // step * n + 1) if lo <= F(step * k, n) < hi]

def sd_floor(m, step=10):
    lo, hi = F(m) - HALF, F(m) + HALF
    a = floor(lo / step) * step
    b = a + step
    assert a <= lo <= hi <= b
    return sqrt(float(min((x-a)*(b-x) for x in (lo, hi))))

def pearson_two_rows(x1, n1, x2, n2):
    a, b, c, d = x1, n1-x1, x2, n2-x2
    chi = (a+b+c+d)*(a*d-b*c)**2 / ((a+b)*(c+d)*(a+c)*(b+d))
    return chi, erfc(sqrt(chi/2))  # chi-square one degree of freedom

assert D["kps_grid_values"] == list(range(0, 101, 10))
compatible_partial_sizes = []
for i, v in enumerate(D["kps"]):
    n, m, s = v["n"], v["mean"], v["sd"]
    lo, hi = F(m) - HALF, F(m) + HALF
    assert not candidates(n, m)
    possible = [j for j in range(1, n+1) if candidates(j, m)]
    compatible_partial_sizes.append(possible)
    grid = [F(10*j, n) for j in range(10*n+1)]
    neighbors = max(x for x in grid if x < lo), min(x for x in grid if x >= hi)
    bound = sd_floor(m)
    if i < 3:
        assert bound > float(F(s) + HALF)
    else:
        assert not possible
    print(f"KPS {v['arm']}/{v['time']}: n={n}, mean={m}, SD={s}, "
          f"lattice neighbors={float(neighbors[0]):.6f}/{float(neighbors[1]):.6f}, "
          f"SD floor={bound:.6f}, reduced sample-size mean supports={possible}")
assert compatible_partial_sizes == [[41,49],[38,47],[55,62],[]]

np = D["printed_recist"]
standard = D["standard_recist"]
assert standard["pr_decrease_percent"] <= 40 < np["pr_decrease_percent"]
assert standard["pd_increase_percent"] <= 22 <= np["pd_increase_percent_strictly_over"]
assert 61 - 50 >= standard["pd_abs_mm"]

n1, n2 = D["sample_sizes"]
orr = [z["cr"] + z["pr"] for z in D["ORR"]["rows"]]
assert [sum(z.values()) for z in D["ORR"]["rows"]] == [n1, n2]
assert orr == [39, 59]
for label, rows in [("ORR", orr), ("any adverse reaction", D["safety"]["any"]),
                    ("grade 3 adverse reaction",D["safety"]["grade3"])]:
    x1, x2 = rows
    chi, p = pearson_two_rows(x1,n1,x2,n2)
    print(f"{label}: {x1}/{n1} vs {x2}/{n2}, Pearson {chi:.8f}, P={p:.8f}")
    if label == "ORR":
        assert round(p,3) == D["ORR"]["printed_p"]
    if label == "any adverse reaction":
        assert round(p,3) == .657

def round_interval(x):
    return float(F(str(x)) - HALF), float(F(str(x)) + HALF)

def wald_centers(c):
    x, y = (round_interval(s) for s in c)
    return sqrt(x[0]*y[0]), sqrt(x[1]*y[1])

prim = R["primary_2022_02_28"]
end = R["followup_2023_11_24"]
a, b = (wald_centers(end[k]) for k in ("abstract_CI","results_CI"))
lo, hi = round_interval(end["os_hr"])
assert a[1] < lo
assert max(b[0],lo) < min(b[1],hi)
assert end["results_CI"] == end["esmomeeting_CI"]
assert end["abstract_CI"][1] == prim["os"]["CI"][1]
print(f"log-Wald rounding centers: abstract [{a[0]:.8f},{a[1]:.8f}], "
      f"body [{b[0]:.8f},{b[1]:.8f}], printed HR support [{lo:.3f},{hi:.3f})")

assert sum(R["randomized"]) == 649 and sum(R["treated"]) == 645
assert 100 * (1 - F(str(D["nhsa_blob"]["os"]["hr"]))) == 34
assert 100 * (1 - F(str(D["nhsa_blob"]["pfs"]["hr"]))) == 38
assert D["nhsa_blob"]["os"]["claimed_outcome"] == D["nhsa_blob"]["pfs"]["claimed_outcome"]
print("Public disclosure labels: OS HR .66 maps to 34%; PFS HR .62 maps to 38%; the two printed event labels are equal.")
