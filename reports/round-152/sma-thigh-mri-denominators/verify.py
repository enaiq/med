#!/usr/bin/env python3
"""Replay of published aggregate claims and mathematical controls only."""
from fractions import Fraction as F
from itertools import permutations
from math import gamma, prod
import json


def prints_nonnegative(value, printed, places):
    """Usual nearest rounding, half up; inputs here are nonnegative."""
    value, displayed = F(value), F(printed)
    half = F(1, 2 * 10**places)
    return displayed - half <= value < displayed + half


def pairs_at_most(cap, printed_percent):
    return [(k, n) for n in range(1, cap + 1) for k in range(n + 1)
            if prints_nonnegative(F(100 * k, n), printed_percent, 2)]


def decimal(x):
    return float(x)


def rho(n, d):
    return 1 - F(6 * d, n * (n * n - 1))


def square_distance(values):
    return sum((i - y)**2 for i, y in enumerate(values, 1))


def synthetic_block(n, shift, swaps):
    """Synthetic ordinal ranks only, no clinical observations."""
    vals = [1 + (i + shift) % n for i in range(n)]
    for a, b in swaps:
        vals[a-1], vals[b-1] = vals[b-1], vals[a-1]
    return vals


def t_approx_tail(abs_rho, n):
    # t calibration: two-sided P = regularized incomplete beta, evaluated
    # by composite Simpson integration (upper limit well below one here).
    x = decimal(1 - F(abs_rho)**2)
    alpha = (n - 2) / 2
    def f(t):
        return t**(alpha - 1) / (1 - t)**0.5
    m = 16384
    dx = x / m
    integ = (f(0) + f(x) + sum((4 if i % 2 else 2) * f(i * dx)
            for i in range(1, m))) * dx / 3
    return integ * gamma(alpha + 0.5) / (gamma(alpha) * gamma(0.5))


# Sheng: §2.4/.5, nearest two-decimal printed percents, up to 37 per reader.
n = 37
hundred = pairs_at_most(n, "100.00")
sixty_two = pairs_at_most(n, "62.50")
assert hundred == [(i, i) for i in range(1, n + 1)]
assert sixty_two == [(5, 8), (10, 16), (15, 24), (20, 32)]
lower_zero = F("0.62495")
cut_mean = F("1.045")
upper_4 = 4 * (1 - lower_zero) / 2
upper_5 = 5 * (1 - lower_zero) / 2
assert upper_4 < upper_5 < cut_mean
possible_totals_1_05 = [i for i in range(2*n*5+1)
                        if prints_nonnegative(F(i, 2*n), "1.05", 2)]
possible_totals_2_43 = [i for i in range(2*n*5+1)
                        if prints_nonnegative(F(i, 2*n), "2.43", 2)]
assert possible_totals_1_05 == [78] and possible_totals_2_43 == [180]
zeros = [(2, 0), (5, 3)]  # (within longus, remaining muscles), synthetic
longus_grade_counts = [[2, 31, 4], [5, 25, 7]]  # grade 0,1,2
assert [sum(z) for z in longus_grade_counts] == [37, 37]
assert [z[0] for z in longus_grade_counts] == [2, 5]
same_score_totals = [sum(i*k for i,k in enumerate(z)) for z in longus_grade_counts]
horizontal = [F(a,a+b) for a,b in zeros]
assert same_score_totals == [39,39] and horizontal == [1, F(5,8)]

# Sheng §2.6/§3.3: blocks of synthetic ranks of the printed group sizes.
cfg = [(5,1,[(1,2)]), (21,5,[]), (11,2,[(1,4),(2,3),(5,6),(7,8)])]
bs = [synthetic_block(*c) for c in cfg]
ds = [square_distance(b) for b in bs]
assert ds == [22, 1680, 222]
pooled = []
for b in bs:
    off = len(pooled)
    pooled.extend(off+y for y in b)
assert sorted(pooled) == list(range(1,n+1))
within = [rho(len(b),d) for b,d in zip(bs,ds)]
combined = rho(n, square_distance(pooled))
assert all(r < 0 for r in within)
assert prints_nonnegative(combined, ".772", 3)

# Sheng §1.4/§2.6: type III has a maximum of 11; enumerate no-tie rank grid.
spearman = [(m,d) for m in range(2,12)
            for d in range(0, m*(m*m-1)//3+1, 2)
            if -rho(m,d) >= 0 and prints_nonnegative(-rho(m,d), ".917",3)]
assert spearman == [(9,230)]
m,d = spearman[0]
origin = list(range(1,m+1))
obs = abs(rho(m,d))
n_total = prod(origin)
n_extreme = 0
for y in permutations(origin):
    tick = square_distance(y)
    if tick >= d or tick <= m*(m*m-1)//3-d:
        n_extreme += 1
p_exact = F(n_extreme, n_total)
p_approx = t_approx_tail(obs, m)
assert n_extreme == 476 and p_approx < .001 < p_exact

# Chen publisher abstract: wording direction versus signed printed token.
chen = [("average_FF", "+.699"), ("gluteus_maximus", "+.789"),
        ("semitendinosus", "+.512")]
assert all(F(x) > 0 for _, x in chen)

data = {
    "longus_grade_zero": {
        "per_reader_maximum_n": n,
        "candidate_fractions_100_percent_rule": "k=n for all n<=37",
        "candidate_fractions_62_50_percent": sixty_two,
        "fixed_n37_counts_matching_62_50_percent": [k for k,mx in sixty_two if mx==37],
        "required_lower_endpoint_of_printed_mean": decimal(cut_mean),
        "upper_mean_score_cap_4": decimal(upper_4),
        "upper_mean_score_cap_5": decimal(upper_5),
        "required_score_cap_loose_lower_bound": decimal(2*cut_mean / (1-lower_zero)),
        "integer_total_candidates_fixed_2x37": {"longus_1_05": possible_totals_1_05, "sartorius_2_43": possible_totals_2_43},
        "horizontal_counterexample_synthetic": {
            "zero_score_shares_among_all_muscle_zeros": [decimal(x) for x in horizontal],
            "longus_grade_counts_0_1_2_by_reader": longus_grade_counts,
            "other_muscle_grade_zero_counts_by_reader": [b for _,b in zeros],
            "pooled_grade_mean_longus": decimal(F(sum(same_score_totals), 2*n))
        }
    },
    "duration_counterexample_synthetic": {
        "type_sizes": [len(b) for b in bs],
        "squared_rank_differences_by_type": ds,
        "spearman_by_type": [decimal(r) for r in within],
        "squared_rank_difference_pooled": square_distance(pooled),
        "spearman_pooled": decimal(combined),
        "rounds_to_0_772": True
    },
    "type_III_HFMSE_method_control_no_ties": {
        "max_n": 11, "compatible_n_and_squared_distance": spearman,
        "compatible_spearman": decimal(rho(m,d)),
        "exact_two_sided_extreme_over_total": [n_extreme,n_total],
        "exact_two_sided_p": decimal(p_exact),
        "t_approximation_two_sided_p": round(p_approx, 12)
    },
    "chen_2023_results_abstract_orientation": {
        "stated_direction": "negative", "signed_printed_entries": dict(chen),
        "positive_printed_entries": sum(F(s)>0 for _,s in chen)
    }
}
print(json.dumps(data, indent=2, sort_keys=True, ensure_ascii=False))
