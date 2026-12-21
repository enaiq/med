#!/usr/bin/env python3
"""Independent GRIFFIN public aggregate checks; Python standard library."""
import json
from fractions import Fraction
from math import comb, erfc, isclose, sqrt
from pathlib import Path
from statistics import NormalDist

e = json.loads(Path(__file__).resolve().with_name("evidence.json").read_text(encoding="utf-8"))
d = e["data"]
x = e["expected"]


def close(got, want):
    assert isclose(got, want, rel_tol=1e-12, abs_tol=1e-12), (got, want)


def p_fisher(a, n, b, m):
    K, N = a+b, n+m
    def weight(i):
        return comb(K, i) * comb(N-K, n-i)
    w_obs = weight(a)
    return float(Fraction(sum(
        weight(i) for i in range(max(0, n-(N-K)), min(n,K)+1)
        if weight(i) <= w_obs), comb(N,n)))


def table_effect(a,n,b,m):
    p,q = a/n,b/m
    rd = p-q
    se_unpooled = sqrt(p*(1-p)/n + q*(1-q)/m)
    crit = NormalDist().inv_cdf(.975)
    pooled = (a+b)/(n+m)
    se_pooled = sqrt(pooled*(1-pooled)*(1/n+1/m))
    return rd, [rd-crit*se_unpooled, rd+crit*se_unpooled], erfc(abs(rd/se_pooled)/sqrt(2))


def window(n, pct, decimals):
    v = Fraction(str(pct))
    half = Fraction(1,2*10**decimals)
    return (v-half)*n/100, (v+half)*n/100


def integers(n, pct, decimals):
    lo, hi = window(n,pct,decimals)
    return [k for k in range(n+1) if lo <= k < hi]


a = d["arms"]
rand = a["randomized"]
assert sum(rand) == x["randomized_tot"] == 207
assert a["chinese_2023_same_order"] == rand
assert a["haematologica_print_in_same_order"] == rand[::-1]
assert a["safety"] != a["response_evaluable_final"] != a["cytogenetic_risk_evaluable"]
median = e["trial"]["final_median_followup_months"]
assert median < e["trial"]["final_median_followup_iqr"][1]

ser = d["serious_TEAE"]
k,l = ser["counts"]
n,m = ser["n"]
assert [n,m] == a["safety"]
rd,ci,p = table_effect(k,n,l,m)
f = p_fisher(k,n,l,m)
close(rd, x["severe_TEAE_RD"])
close(ci[0], x["severe_unpooled_wald_95"][0])
close(ci[1], x["severe_unpooled_wald_95"][1])
close(p,x["severe_Pearson_p"])
close(f,x["severe_Fisher_two_sided"])
assert f > ser["chinese_2025_print_p_less_than"]
neu = d["neutropenia_grade_3_4_TEAE"]
f_neu = p_fisher(neu["counts"][0],neu["n"][0],neu["counts"][1],neu["n"][1])
close(f_neu,x["neutropenia_Fisher_two_sided"])

h = d["traditional_hr"]
assert h["n"] == a["cytogenetic_risk_evaluable"]
orig_cn = [integers(n,p,1) for n,p in zip(h["n"],h["CN24_display"])]
b20 = [integers(n,p,1) for n,p in zip(h["n"],h["B20_display"])]
l23 = [integers(n,p,0) for n,p in zip(h["n"],h["L23_display"])]
assert orig_cn == x["traditional_CN_1_decimal_candidates"]
assert b20 == x["true_1_decimal_counts"] and l23 == x["true_integer_counts"]
assert b20 == [[i] for i in h["counts"]]
h_windows = [[float(b) for b in window(n,p,1)] for n,p in zip(h["n"],h["CN24_display"])]
mrd = [integers(n,p,1) for n,p in zip(h["counts"],h["MRD_printed_pct"])]
assert mrd == x["traditional_MRD_counts"]
f_mrd = p_fisher(mrd[0][0],h["counts"][0],mrd[1][0],h["counts"][1])
close(f_mrd,x["traditional_MRD_Fisher_two_sided"])
assert d["primary_sCR"]["p_one_sided"] < d["primary_sCR"]["alpha_one_sided"]
print("Randomized, response-evaluable, cytogenetics-evaluable, and treated are distinct:", rand, a["response_evaluable_final"], h["n"], a["safety"])
print(f"Serious TEAE: RD {100*rd:.10f} pp, 95% Wald [{100*ci[0]:.9f},{100*ci[1]:.9f}] pp; Pearson {p:.10f}; Fisher {f:.10f}")
print(f"Grade 3-4 neutropenia unstratified Fisher: {f_neu:.11f}")
print("High-risk rates at one decimal:", [round(k/n*100,1) for k,n in zip(h["counts"],h["n"])])
print("Printed Chinese percentage implied count windows:", h_windows, "; integer candidates:", orig_cn)
print(f"Traditional-subgroup MRD conditional counts {mrd}, Fisher {f_mrd:.11f}")
print("PASS")
