#!/usr/bin/env python3
"""Offline reconstruction of CABINET clinical aggregate counts."""
import json
from fractions import Fraction
from math import comb, erfc, isclose, sqrt
from pathlib import Path
from statistics import NormalDist

e = json.loads(Path(__file__).resolve().with_name("evidence.json").read_text(encoding="utf-8"))
n = e["numbers"]
p, x = n["pNET"], n["epNET"]
ex = n["aggregate_expected"]
mix = n["fda_review_p14_mixed_head"]


def add(a, b):
    return [u + v for u, v in zip(a, b)]


def close(a, b):
    assert isclose(a, b, rel_tol=1e-12, abs_tol=1e-12), (a, b)


p1 = add(p["verified_pNET_within_randomized_pNET"], x["verified_pNET_within_randomized_epNET"])
x1 = add(p["verified_epNET_within_randomized_pNET"], x["verified_epNET_within_randomized_epNET"])
assert add(p["verified_pNET_within_randomized_pNET"],
           p["verified_epNET_within_randomized_pNET"]) == p["randomized"]
assert add(x["verified_epNET_within_randomized_epNET"],
           x["verified_pNET_within_randomized_epNET"]) == x["randomized"]
assert p1 == p["source_verified"]
assert x1 == x["source_verified"]
r = add(p["randomized"], x["randomized"])
c = add(p1, x1)
s = add(p["safety_as_randomized"], x["safety_as_randomized"])
assert r == ex["trial_arms_randomized"]
assert c == ex["trial_arms_efficacy_corrected"]
assert s == ex["trial_arms_safety_as_randomized"]
assert sum(r) == sum(c) == ex["randomized_total"] == ex["corrected_total"]
assert sum(s) == ex["as_randomized_treated_safety_total"] == 293
assert ex["fda_p18_reported_randomized_and_treated"] - sum(s) == 5

out_p = sum(p["verified_epNET_within_randomized_pNET"])
into_p = sum(x["verified_pNET_within_randomized_epNET"])
assert out_p == 3 and into_p == 7
assert out_p + into_p == ex["category_relocations"]
assert into_p - out_p == sum(p1) - sum(p["randomized"]) == ex["net_gain_pNET"]
assert out_p - into_p == sum(x1) - sum(x["randomized"])

web = n["fda_approval_public_text"]
assert web["body_pNET"] == sum(p1) and web["body_epNET"] == sum(x1)
assert web["total_attached_to_pNET"] - web["body_pNET"] == ex["fda_announcement_nominal_pNET_overcount_if_read_literally"]
mixed_placebo = {k: mix[f"{k}_total"] - mix[f"{k}_treatment"] for k in ("pNET", "epNET")}
assert mixed_placebo == ex["mixed_implied_placebo"]
assert mixed_placebo["pNET"] not in (p["randomized"][1], p1[1])
assert mixed_placebo["epNET"] not in (x["randomized"][1], x1[1])

orr = n["ORR_epNET_original_BIRC"]
a, N = orr["count_treatment"], orr["denominator_treatment"]
b, M = orr["count_placebo"], orr["denominator_placebo"]
assert [N, M] == x["randomized"]
f, g = a/N, b/M
rd = f - g
wald_se = sqrt(f*(1-f)/N + g*(1-g)/M)
z = NormalDist().inv_cdf(.975)
ci = [rd - z*wald_se, rd + z*wald_se]
pooled = (a+b)/(N+M)
score_se = sqrt(pooled*(1-pooled)*(1/N + 1/M))
p_score = erfc(abs(rd/score_se)/sqrt(2))
K, T = a+b, N+M
w = lambda k: comb(K,k)*comb(T-K,N-k)
weight = sum(w(k) for k in range(max(0,N-(T-K)),min(N,K)+1) if w(k) <= w(a))
p_fisher = float(Fraction(weight, comb(T,N)))
exp_orr = orr["expected_unstratified"]
close(rd, exp_orr["rd"])
for got, expect in zip(ci, exp_orr["ci"]):
    close(got, expect)
assert round(rd*100, 1) == orr["reported_RD_pct"]
assert [round(v*100, 1) for v in ci] == orr["reported_CI95_pct"]
close(p_score, exp_orr["p_pooled_score"])
close(p_fisher, exp_orr["p_fisher"])
assert not isclose(p_score, orr["reported_p"], abs_tol=.00005)
print("CABINET by arm: randomised", r, "correctly classified", c, "treated safety", s)
print("randomised as pNET/epNET:", p["randomized"], x["randomized"])
print("as verified pNET/epNET:", p1, x1, "; pNET in/out", into_p, out_p)
print("mixed FDA p14 implied placebo counts:", mixed_placebo)
print(f"epNET ORR unadjusted difference {100*rd:.7f} pp; 95% Wald CI {100*ci[0]:.7f}, {100*ci[1]:.7f}; unstratified score p {p_score:.9f}, Fisher p {p_fisher:.9f}")
print("PASS")
