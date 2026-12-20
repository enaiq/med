#!/usr/bin/env python3
"""Recalculate public aggregate evidence; Python 3 standard library only."""
import json
from fractions import Fraction
from math import comb
from pathlib import Path

d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def pct(k, n):
    return 100.0 * k / n


def interval_exact(k, n, level):
    """Clopper–Pearson equal-tailed interval by binomial-tail bisection."""
    a = (1.0 - level) / 2

    def f(p, low, high):
        return sum(comb(n, i) * p**i * (1 - p)**(n - i)
                   for i in range(low, high + 1))

    def root(fn, increasing):
        lo, hi = 0.0, 1.0
        for _ in range(64):
            m = (lo + hi) / 2
            if (fn(m) < a) == increasing:
                lo = m
            else:
                hi = m
        return (lo + hi) / 2

    return (0.0 if k == 0 else root(lambda p: f(p, k, n), True),
            1.0 if k == n else root(lambda p: f(p, 0, k), False))


a = d["javelin_a"]
cn, early, up, af = (a[k] for k in
    ("china_2018", "original_2016", "update_2016_09_03", "fda_2017_03_23"))
n = a["n"]
ratio = Fraction(*cn["reported_frequency_per_week"]) / Fraction(*early["frequency_per_week"])
assert ratio == 4 and cn["section4_frequency_per_week"] == early["frequency_per_week"]
assert early["complete"] + early["partial"] == early["responders"]
assert up["complete"] + up["partial"] == up["responders"] == af["orr_numerator"]
for label, v in [("JAVELIN Part A initial", early), ("JAVELIN Part A update", up)]:
    ci = interval_exact(v["responders"], n, v["ci_level_percent"]/100)
    assert [round(100*p, 1) for p in ci] == v["ci_percent"]
    print(f"{label}: {v['responders']}/{n} = {pct(v['responders'], n):.3f}%; exact {v['ci_level_percent']}% CI "
          f"[{100*ci[0]:.3f}, {100*ci[1]:.3f}]; ongoing {v['ongoing_responses']}/{v['responders']}")
print(f"Schedule as printed, frequency ratio: {ratio}")
for months, field in [(6, "observed_dor_ge_6"), (12, "observed_dor_ge_12")]:
    k = af[field]
    print(f"FDA observed DOR >= {months} months: {k}/29 = {pct(k, 29):.3f}%; counterfactual {k}/28 = {pct(k, 28):.3f}%")
assert cn["grade3_reported_people"] == early["serious_patients"]
assert cn["serious_reported_people"] == early["grade3_patients"]
assert round(pct(early["grade3_patients"], n)) == cn["grade3_reported_percent"]
assert round(pct(early["serious_patients"], n)) == cn["serious_reported_percent"]
print(f"Exact grade 3: {early['grade3_events']} events / {early['grade3_patients']} people {pct(early['grade3_patients'], n):.3f}%; "
      f"serious: {early['serious_patients']} people {pct(early['serious_patients'], n):.3f}%")
for label in ("pneumonitis", "hepatitis"):
    print(f"FDA original {label}: {af[label+'_people']}/{af['pooled_n']} = {pct(af[label+'_people'], af['pooled_n']):.4f}%")

p = d["pod1um201"]
apr, old, asco, pub, fig = (p[k] for k in
    ("initial_fda", "interim_2023_03_10", "asco_2025", "final_2024_07_01", "final_fig2a_pixel"))
assert p["registered_enrollment"] == pub["n"] + p["refractory_early"]
assert old["responders"] == old["complete"] + old["partial"]
assert pub["responders"] == pub["complete"] + pub["partial"]
assert pub["n"] == pub["pfs_events"] + pub["pfs_censored"]
for label, v in [("FDA initial", apr), ("2023 cutoff", old), ("2024 cutoff", pub)]:
    print(f"POD1UM-201 {label}: ORR {v['responders']}/{v['n']} = {pct(v['responders'], v['n']):.4f}%; "
          f"observed DOR >=12m {v['observed_dor_ge_12'] if label == 'FDA initial' else v['dor_observed_n_ge_12']}/{v['responders']} = "
          f"{pct(v['observed_dor_ge_12'] if label == 'FDA initial' else v['dor_observed_n_ge_12'], v['responders']):.3f}%")
assert asco["background_12_value_percent"] == old["dor_km_at12_percent"]
gap = asco["background_12_value_percent"] - old["pfs_km_at12_percent"]
assert gap == 20
assert 36 > asco["pfs_median_months_display"] + .5
lower_gap = asco["results_36_value_percent"] - .5 - 50
assert lower_gap == 6.5
print(f"2023 same-cutoff 12m KM DOR-minus-PFS: {gap} pp; 2025 same-curve 36m minimum over KM bound: {lower_gap:.1f} pp")

x0, x60 = fig["time_x_0_and_60"]
y0, y1 = fig["prob_y_0_and_100"]
def coord(month, y):
    return x0 + month / 60 * (x60 - x0), 100 * (y0 - y) / (y0 - y1)

x12, p12 = coord(12, fig["line_y12"])
x36, p36 = coord(36, fig["line_y36"])
tol = fig["read_tolerance_pp"]
assert abs(p12 - pub["pfs_km_at12_percent"]) < 0.1
assert p36 + tol < 50
print(f"Fig2A 12m x={x12:.2f}, y={fig['line_y12']:.1f}: {p12:.3f}%; control {pub['pfs_km_at12_percent']}%")
print(f"Fig2A 36m x={x36:.2f}, y={fig['line_y36']:.1f}: {p36:.3f}% (read tolerance +/-{tol} pp); "
      f"conference-minus-chart {asco['results_36_value_percent']-p36:.3f} pp")

for label, v in d["controls"].items():
    print(f"{label}: {v['responders']}/{v['n']} = {pct(v['responders'], v['n']):.3f}%")
