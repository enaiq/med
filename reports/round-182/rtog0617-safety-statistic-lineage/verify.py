#!/usr/bin/env python3
"""Public aggregate replications for RTOG 0617; standard library, no network."""
from fractions import Fraction as F
from math import erfc, sqrt
from pathlib import Path
import json

p = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
d = p["first_release"]
a, b = d["arm_n_clinical"]

def round_half_up(x):
    return (x + F(1, 2)).__floor__()

def exact_percent(k, n):
    return F(100 * k, n)

def pci(n_events):
    x, y = n_events
    n, m = a, b
    N = n + m
    s = x + y
    det = x * (m-y) - y * (n-x)
    stat = F(N * det * det, n * m * s * (N-s))
    pval = erfc(sqrt(float(stat)/2))
    return dict(percent=list(map(float, [exact_percent(x, n), exact_percent(y, m)])),
                B_minus_A_pp=float(exact_percent(y, m) - exact_percent(x, n)),
                rounded_percent=[round_half_up(exact_percent(x,n)), round_half_up(exact_percent(y,m))],
                pearson_X2=float(stat),two_sided_pearson_P=pval)

safety = {k:pci(v["n_events"]) for k,v in d["safety"].items()}
for name, v in d["safety"].items():
    assert safety[name]["rounded_percent"] == v["display_whole_percent"]

raw_pairs = list(zip(d["two_year_alive_print_counts"],d["arm_n_clinical"]))
possible_bases = []
for (k, n), pct in zip(raw_pairs,d["two_year_alive_print_whole_percent"]):
    finite_max = (F(100*k, 1) / (pct - F(1,2))).__floor__()
    possible_bases.append([z for z in range(k,finite_max+1) if round_half_up(exact_percent(k,z))==pct])

iqr = {}
for label, (median,q1,q3) in d["followup_median_and_iqr_months_tenths"].items():
    med, lo, hi = [F(v,10) for v in (median,q1,q3)]
    iqr[label] = {
        "median_plus_half_last_digit": str(med + F(1,20)),
        "Q1_minus_half_last_digit": str(lo - F(1,20)),
        "Q1_minus_median_as_printed": str(lo-med),
        "least_possible_Q1_minus_median": str(lo-med-F(1,10)),
        "printed_median_within_printed_IQR": lo <= med <= hi,
    }

hr = F(p["rounding_witness"]["candidate_HR"])
lo = F(p["rounding_witness"]["candidate_lower_limit"])
hi = hr * hr / lo
forward = [hr, lo, hi]
inverse = [1/hr, 1/hi, 1/lo]

def hundredths(seq):
    return [round_half_up(x * 100) for x in seq]

out = {
    "Printed sample levels": {
        "four original groups sum": sum(d["four_printed_initial_groups"]),
        "two arm counts for question one sum": a+b,
        "two arm counts for question two sum": sum(d["n_adjudicating_factor2"]),
        "overlap if union is all enrolled":sum(d["enrollment_question_counts"])-d["total_enrolled"],
        "overlap if union is all analyzed":a+b+sum(d["n_adjudicating_factor2"])-d["analysis_total"],
    },
    "Safety side-by-side tallies using Results denominators": safety,
    "IQR label test allowing nearest decimal rounding":iqr,
    "Alive counts and two-year estimated survival kept separate":{
        "arithmetic percentages": [float(exact_percent(k,n)) for k,n in raw_pairs],
        "rounded crude percent":[round_half_up(exact_percent(k,n)) for k,n in raw_pairs],
        "KM values rounded to printed whole numbers":[round_half_up(F(x,10)) for x in d["table_2_two_year_KM_pct_tenths"]],
        "other compatible crude denominators for the printed count and whole percent":possible_bases,
    },
    "Reciprocal HR witness, not an estimate":{
        "witness_forward":list(map(float,forward)),
        "witness_inverse":list(map(float,inverse)),
        "forward rounded as integer hundredths":hundredths(forward),
        "inverse rounded as integer hundredths":hundredths(inverse)
    }
}
assert out["Printed sample levels"]["four original groups sum"]==d["total_enrolled"]
assert out["Alive counts and two-year estimated survival kept separate"]["KM values rounded to printed whole numbers"]==d["two_year_alive_print_whole_percent"]
assert hundredths(forward)==d["factor_two_HR_table_pct_hundredths"]
assert hundredths(inverse)==d["factor_two_HR_prose_pct_hundredths"]
print(json.dumps(out,indent=2))
