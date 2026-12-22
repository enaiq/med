#!/usr/bin/env python3
"""Reproduce the adult parotid lymphoma print audit from group totals only."""
from fractions import Fraction
from pathlib import Path
from math import comb, erfc, sqrt
import json

def places(x, digits):
    return f"{float(x):.{digits}f}"

def main():
    data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    pub = data["publication"]
    section = data["reported_progression"]
    cells = section["cells"]
    rows = [sum(row) for row in cells]
    cols = [sum(col) for col in zip(*cells)]
    n = sum(rows)
    low, high = max(0, cols[0] - rows[1]), min(rows[0], cols[0])
    alloc = range(low, high + 1)
    denominator = comb(n, cols[0])
    numerators = [comb(rows[0], x) * comb(rows[1], cols[0] - x) for x in alloc]
    observed = cells[0][0]
    observed_numerator = numerators[observed - low]
    fisher_two = Fraction(sum(w for w in numerators if w <= observed_numerator), denominator)
    fisher_one = Fraction(sum(w for x, w in zip(alloc, numerators) if x >= observed), denominator)
    expected = [[Fraction(row * col, n) for col in cols] for row in rows]
    pearson = sum((Fraction(cells[i][k]) - expected[i][k])**2 / expected[i][k]
                  for i in range(2) for k in range(2))
    df1_p = erfc(sqrt(float(pearson) / 2))
    at_printed_precision = section["summary_p_decimal_places"]
    stage = pub["clinical_stage_histology_counts"]
    ctrl = Fraction(100 * pub["cohort_size"], pub["institution_same_period_nhl"])
    assert sum(numerators) == denominator and n == pub["cohort_size"]
    assert [sum(col) for col in zip(*stage)] == pub["histology"]
    assert sum(pub["parotid_laterality_counts"]) == n
    assert places(ctrl, 1) == places(pub["reported_hospital_percent"], 1)
    assert places(df1_p, at_printed_precision) == places(section["reported_p"], at_printed_precision)
    assert fisher_two > Fraction(str(section["method_alpha"])) > df1_p
    result = {
        "progression_comparison": {
            "cells": cells, "row_totals": rows, "column_totals": cols,
            "printed_p": places(section["reported_p"], at_printed_precision),
            "fisher_fixed_margin": {
                "first_row_progression_support": list(alloc),
                "probability_numerators": numerators,
                "common_probability_denominator": denominator,
                "two_sided_probability_ordering_exact": str(fisher_two),
                "two_sided_probability_ordering_p": places(fisher_two, 9),
                "one_sided_greater_exact": str(fisher_one),
                "one_sided_greater_p": places(fisher_one, 9),
            },
            "pearson_uncorrected": {
                "df": 1, "chi_square_exact": str(pearson), "chi_square": places(pearson, 9),
                "p": places(df1_p, 9), "p_at_printed_precision": places(df1_p, at_printed_precision)
            }
        },
        "printed_controls": {"histology_counts": pub["histology"], "stage_counts": [sum(row) for row in stage],
            "laterality_counts": pub["parotid_laterality_counts"], "hospital_ratio_pct": places(ctrl, 9),
            "hospital_ratio_pct_at_printed_precision": places(ctrl, 1)}
    }
    print(json.dumps(result, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
