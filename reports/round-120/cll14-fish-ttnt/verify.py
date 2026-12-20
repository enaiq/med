#!/usr/bin/env python3
"""CLL14 aggregate audit. Python standard library; no network or participant rows."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from itertools import product
from math import comb, erfc, exp, log, prod, sqrt
from pathlib import Path
import json


def percentages(counts, n):
    return [str((Decimal(100) * k / n).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)) for k in counts]


def subtract(left, right):
    return [x - y for x, y in zip(left, right)]


def ffh_2sided(a, b):
    """Fisher–Freeman–Halton, probability-ordering two-sided; integer weights."""
    cols = [x + y for x, y in zip(a, b)]
    n = sum(a)
    total = comb(sum(cols), n)
    coefficients = [[comb(c, x) for x in range(min(n, c)+1)] for c in cols]
    observed = prod(table[x] for table, x in zip(coefficients, a))
    mass = extreme = tables = 0
    for leading in product(*(range(len(table)) for table in coefficients[:-1])):
        last = n - sum(leading)
        if 0 <= last < len(coefficients[-1]):
            weight = prod(table[x] for table, x in zip(coefficients, (*leading, last)))
            mass += weight
            tables += 1
            if weight <= observed:
                extreme += weight
    assert mass == total
    return float(Fraction(extreme, total)), tables


def pearson_2x5(a, b):
    total = sum(a) + sum(b)
    columns = [x + y for x, y in zip(a, b)]
    stat = 0.0
    for row in (a, b):
        row_total = sum(row)
        for k, c in zip(row, columns):
            expected = row_total * c / total
            stat += (k - expected) ** 2 / expected
    # Survival function of a chi-square distribution with 4 degrees of freedom.
    return stat, exp(-stat/2) * (1+stat/2)


def approximate_wald(estimate, lo, hi):
    se = log(hi/lo)/(2*1.959963984540054)
    return erfc(abs(log(estimate)/se)/sqrt(2))


def main(d):
    trial = d["trials"]["CLL14"]
    n_itt = sum(trial["randomized"])
    f = d["fish"]
    older, newer = f["n23"], f["b24"]
    original = [sum(pair) for pair in zip(*older["counts_by_arm"])]
    assert original == older["total_counts"] == newer["others_counts"]
    assert list(map(sum, older["counts_by_arm"])) == older["evaluable"]
    assert sum(original) == older["total_n"] == newer["others_n_cells"]
    assert percentages(original, sum(original)) == older["total_rates_printed"] == newer["others_rates_printed"]
    assert [sum(a) for a in newer["uMRD_counts_by_arm"]] == newer["uMRD_headers"]
    positive = [sum(pair) for pair in zip(*newer["uMRD_counts_by_arm"])]
    assert sum(positive) + newer["others_n_header"] == n_itt
    recovered = subtract(original, positive)
    assert recovered == [31, 72, 75, 88, 131] and sum(recovered) == 397
    assert sum(positive) + newer["others_n_cells"] == 439
    print("N23 full FISH counts:", original, "total", sum(original))
    print("B24 printed partition implied total:", sum(positive) + newer["others_n_cells"])
    print("B24 conditional complementary FISH:", recovered, sum(recovered), percentages(recovered, sum(recovered)))
    for c in f["positive_controls"]:
        assert subtract(c["n23_counts"], c["b24_uMRD_counts"]) == c["b24_others_counts"]
        assert sum(c["b24_others_counts"]) == c["b24_others_n"]
        print("Control:", c["field"], c["b24_others_counts"], c["b24_others_n"])
    for label, comparator in (("numbers printed as remainder", original), ("conditional disjoint remainder", recovered)):
        p, tables = ffh_2sided(positive, comparator)
        pd = ffh_2sided([positive[-1], sum(positive)-positive[-1]], [comparator[-1], sum(comparator)-comparator[-1]])[0]
        chi, pc = pearson_2x5(positive, comparator)
        print(f"{label}: 2x5 exact={p:.9f} ({tables} tables); Pearson x2={chi:.9f}, p={pc:.9f}; sole del13q Fisher={pd:.9f}")
    m = d["mrds"]
    a = m["eha23_and_b24"]
    for counts, n, eva in zip(a["counts_by_arm"], a["itt"], a["evaluable"]):
        assert sum(counts) == eva
        print("FU60 MRD categories, n / ITT / evaluable:", counts, n, eva, percentages(counts, n), percentages(counts, eva))
    bad_count = m["cn_report1_venobi_low_count"]
    assert bad_count > a["itt"][0] and bad_count > sum(a["evaluable"])
    assert percentages([a["counts_by_arm"][0][1]], a["itt"][0]) == [str(m["cn_report1_venobi_low_rate_pct"])]
    print("Chinese MRD count 227 / 216:", percentages([bad_count], a["itt"][0])[0] + "%")
    endpoint = d["endpoints"]["b24"]
    r0 = endpoint["ttnt_next_or_death"]["rate6_pct"]
    r1 = endpoint["ttnt_death_censored"]["rate6_pct"]
    print("TTNT definition changes (percentage points):", [round(b-a, 10) for a,b in zip(r0,r1)],
          "between-arm gaps:", round(r0[0]-r0[1],10), round(r1[0]-r1[1],10))
    print("High-risk cross-arm PFS approximate Wald p, rounded HR/CI:", f'{approximate_wald(*endpoint["pfs_high_risk_hr"]):.8f}')


if __name__ == "__main__":
    main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
