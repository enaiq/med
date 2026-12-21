#!/usr/bin/env python3
"""Offline exact count windows and binomial-interval checks on published aggregates."""
from decimal import Decimal
from fractions import Fraction
from json import loads
from math import comb, fsum
from pathlib import Path

e = loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
v = e["verified_fields"]

def compatible(n, pct):
    p = Fraction(Decimal(pct))
    d = max(0, -Decimal(pct).as_tuple().exponent)
    h = Fraction(1, 2 * 10 ** d)
    return [k for k in range(n + 1) if p - h <= Fraction(100*k, n) < p + h]

def tail(n, p, a, b):
    return fsum(comb(n, j) * p**j * (1-p)**(n-j) for j in range(a, b+1))

def root(pred):
    a, b = 0.0, 1.0
    for _ in range(64):
        mid = (a+b)/2
        if pred(mid):
            b = mid
        else:
            a = mid
    return (a+b)/2

def cp(k, n, alpha=0.05):
    lo = 0.0 if k == 0 else root(lambda p: tail(n, p, k, n) >= alpha/2)
    hi = 1.0 if k == n else root(lambda p: tail(n, p, 0, k) <= alpha/2)
    return 100*lo, 100*hi

groups = [v["enrolled"], v["treated_safety"], v["efficacy_local_positive_treated"]]
assert list(map(sum, groups)) == [117, 116, 114]
assert [sum(row[:2]) for row in groups] == [86, 86, 84]
assert [s-f for s, f in zip(groups[1], groups[2])] == [0, 2, 0]
print("A/B/C totals:", list(map(sum, groups)), "| A+B:", [sum(g[:2]) for g in groups])

crossover = v["source_c_crossover"]
ast_n = [crossover, groups[1][2], groups[0][2]]
ast_matches = [compatible(n, v["cn_cohort_c_grade3_percent"]) for n in ast_n]
assert ast_matches == [[3], [], []]
print("AST, conditional one-decimal numerator candidates:", dict(zip(ast_n, ast_matches)))
assert v["early_c_monotherapy_AST_grade3_count"] in compatible(v["early_c_monotherapy_AST_grade3_denominator"], "7")
print("Initial C count:", v["early_c_monotherapy_AST_grade3_count"], "/", v["early_c_monotherapy_AST_grade3_denominator"])

ors = []
for cohort in v["version_rows"]:
    n, pct = cohort["AB_efficacy_n"], cohort["AB_ORR_percent"]
    exact = compatible(n, pct)
    assert len(exact) == 1
    k = exact[0]
    ors.append(k)
    lo, hi = cp(k, n)
    assert [f"{x:.1f}" for x in (lo, hi)] == cohort["AB_ORR_CI_percent"]
    assert not compatible(groups[1][0]+groups[1][1], pct)
    print(f"{cohort['lock']} cORR: {k}/{n} = {100*k/n:.8f}%, CP [ {lo:.8f}, {hi:.8f} ]")
assert ors == [sum(v["initial_orr_responses"].values()), 33]
event = compatible(crossover, v["same_lock_c_post_crossover_all_grade_diarrhoea_percent"])
assert event == [11] and Fraction(event[0], crossover) == Fraction(ors[1], 84)
assert v["cn_other_trial_bibliography_spelling"] == v["original_other_trial_spelling"]
assert v["cn_other_trial_body_spelling"] != v["original_other_trial_spelling"]
assert e["trial_id"] != e["references"]["D"]["id"]
print("Closed role comparison: 33/84 cORR and 11/28 post-crossover all-grade diarrhoea.")
print("PASS")
