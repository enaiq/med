#!/usr/bin/env python3
"""Reproduce the TRIBE/TRIBE2 public aggregate checks. Standard library; offline."""
import json
from fractions import Fraction
from math import comb, erfc, isclose, log, sqrt
from pathlib import Path
from statistics import NormalDist

SRC = Path(__file__).resolve().with_name("evidence.json")
ev = json.loads(SRC.read_text(encoding="utf-8"))
t = ev["trial"]["NCT02339116"]
b = ev["trial"]["NCT00719797"]
cal = ev["calculation"]
ex = cal["expected"]
alpha = cal["Conventional_two_sided_threshold"]
z975 = NormalDist().inv_cdf(0.975)


def wald_from_hr_ci(hr, lower, upper):
    se = (log(upper) - log(lower)) / (2.0 * z975)
    return erfc(abs(log(hr)) / (se * sqrt(2)))


def matched_counts(n, nearest_whole_pct):
    return [
        k for k in range(n + 1)
        if abs(Fraction(100 * k, n) - nearest_whole_pct) < Fraction(1, 2)
    ]


def fisher_fixed_margins(k1, n1, k2, n2):
    # Exact, probability-order definition of the two-sided conditional test.
    K, N = k1 + k2, n1 + n2
    left, right = max(0, n1 - (N - K)), min(n1, K)

    def weight(k):
        return comb(K, k) * comb(N - K, n1 - k)

    obs = weight(k1)
    return Fraction(sum(weight(k) for k in range(left, right + 1)
                        if weight(k) <= obs), comb(N, n1))


def cmp(got, want):
    assert isclose(got, want, rel_tol=1e-12, abs_tol=1e-12), (got, want)


N = sum(t["randomised"])
assert N == ex["random_total"]
primary, large, pp = (t[k] for k in ("primary_itt", "author_second", "author_pp"))
cn, en, asco = (t[k] for k in ("cn2026", "en2021", "asco2019"))
assert primary["medians"] != large["median"] != pp["median"]
assert pp["median"] == asco["per_protocol_2nd_PFS_median"]
assert cn["reported_2nd_PFS_median"] == large["median"] == en["reported_2nd_PFS_median"]
assert cn["reported_2nd_PFS_p"] < alpha < large["p"]
assert primary["p"] < primary["planned_final_alpha"]
delta = large["p"] - cn["reported_2nd_PFS_p"]
ratio = large["p"] / cn["reported_2nd_PFS_p"]
cmp(delta, ex["p_gap"])
cmp(ratio, ex["p_ratio"])

lo, hi = large["CI95"]
p_wald = wald_from_hr_ci(large["HR"], lo, hi)
cmp(p_wald, ex["p_wald_direct_from_rounded_HR_CI"])
half = cal["HR_CI_steps"] / 2
lo_closed, hi_closed = lo - half, hi - half
# With symmetric log CI, center is sqrt(L*U). For log L < 0 < log U
# and centers below 1, the negative standardized center decreases
# in each end separately. Minimizing the lower and upper end jointly
# therefore gives a rigorous lower bound for the two-sided p.
center = sqrt(lo_closed * hi_closed)
assert large["HR"] - half <= center <= large["HR"] + half
assert 0 < lo_closed < 1 < hi_closed
p_floor = wald_from_hr_ci(center, lo_closed, hi_closed)
cmp(p_floor, ex["p_wald_low_over_rounding_closure"])
assert p_floor > alpha
assert list(reversed(large["subsequent_treatment_pct"])) == cn["unlabelled_pair_postprogression_treatment_pct"]

neuro = t["published_after_progression_safety"]
pct = 100 * neuro["neuro_grade_3_4_experimental_numerator"] / neuro["neuro_grade_3_4_experimental_denominator"]
cmp(pct, ex["conditional_neuro_pct"])
assert round(pct) == 5

totals = b["education_subgroup_N"]
assert sum(totals) == b["conference_subgroup"]["N"]
sub = b["clinical_subgroup_cited"]
assert all(sub[key][0] < cal["ratio_null"] < sub[key][1] for key in ("ORR_CI95", "OS_CI95"))
m = [matched_counts(n, pct) for n, pct in zip(totals, sub["ORR_pct"])]
assert m == ex["rounded_subgroup_ORR_numerators"]
fisher = float(fisher_fixed_margins(m[0][0], totals[0], m[1][0], totals[1]))
cmp(fisher, ex["fisher_subgroup_two_sided"])

print(f"TRIBE2 randomised: {t['randomised'][0]} + {t['randomised'][1]} = {N}")
print(f"same second-line medians: {large['median']}; printed P fields {cn['reported_2nd_PFS_p']:.3f} and {large['p']:.3f}; gap {delta:.3f}; ratio {ratio:.9f}")
print(f"conditional log-Wald P from displayed values {p_wald:.11f}; rounding lower bound {p_floor:.11f}")
print(f"TRIBE2 follow-up treatment rates experimental/control {large['subsequent_treatment_pct']}; paragraph order {cn['unlabelled_pair_postprogression_treatment_pct']}")
print(f"TRIBE2 second-line grade 3-4 neurotoxicity experimental {pct:.9f}%")
print(f"TRIBE subgroup ORR conditional integer counts {m[0][0]}/{totals[0]}, {m[1][0]}/{totals[1]}; fixed-margin Fisher {fisher:.11f}; both published 95% intervals cross 1")
print("PASS")
