#!/usr/bin/env python3
"""Offline reproduction from public aggregate odds ratios and exact counts."""

import json
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from itertools import product
from math import erfc, exp, log, sqrt
from pathlib import Path
from statistics import NormalDist

Z95 = NormalDist().inv_cdf(.975)
HALF = .0005


def at3(x):
    return str(Decimal(str(x)).quantize(Decimal(".001"), rounding=ROUND_HALF_UP))


def compatible_grade_cells(positive0, negative0, rem_pos, rem_neg, printed_or):
    # (2*m-1)*a0*b <= 2000*a*b0 < (2*m+1)*a0*b, using exact integers.
    m = int(Decimal(printed_or) * 1000)
    for a in range(1, rem_pos - 1):
        target = 2000 * a * negative0
        b_min = max(1, target // ((2*m+1)*positive0) + 1)
        b_max = min(rem_neg - 2, target // ((2*m-1)*positive0))
        for b in range(b_min, b_max + 1):
            yield (a, b)


def cohort_candidates(positive, negative, grades):
    out = []
    for a0 in range(1, positive - 2):
        for b0 in range(1, negative - 2):
            ap, bn = positive-a0, negative-b0
            options = [tuple(compatible_grade_cells(a0, b0, ap, bn, g["odds_ratio"])) for g in grades]
            if not all(options):
                continue
            for combo in product(*options):
                if sum(i[0] for i in combo) == ap and sum(i[1] for i in combo) == bn:
                    out.append(((a0,b0),) + combo)
    return out


def pvalue(z):
    return erfc(abs(z) / sqrt(2.0))


def checked_unadjusted(candidate, grades):
    a0,b0 = candidate[0]
    restored = []
    for (a,b), g in zip(candidate[1:], grades):
        odds = Fraction(a*b0, b*a0)
        u = float(odds)
        se = sqrt(1/a + 1/b + 1/a0 + 1/b0)
        ci = [u * exp(-Z95*se), u * exp(Z95*se)]
        p = pvalue(log(u) / se)
        assert at3(u) == g["odds_ratio"] and [at3(x) for x in ci] == g["interval"]
        if g["P"].startswith("<"):
            assert p < float(g["P"][1:])
        else:
            assert at3(p) == g["P"]
        restored.append({"grade":g["grade"],"OR_fraction":str(odds),"OR":u,"CI":ci,"double_sided_Wald_P":p})
    return restored


def rank_auc(cells):
    lower_neg = 0
    totals = []
    for a,b in cells:
        totals.append(Fraction(a * (2*lower_neg+b), 2))
        lower_neg += b
    npairs = sum(a for a,_ in cells) * sum(b for _,b in cells)
    s = sum(totals)
    assert s.denominator == 1
    return {"contributions":[str(x) for x in totals],"pair_score":int(s),"cross_pairs":npairs,"auc":float(s/npairs)}


def check_adjusted(row):
    o = float(row["odds_ratio"])
    lo, hi = [float(x) for x in row["interval"]]
    center = sqrt(lo*hi)
    center_range = [sqrt((lo-HALF)*(hi-HALF)), sqrt((lo+HALF)*(hi+HALF))]
    centered = max(center_range[0],o-HALF) <= min(center_range[1],o+HALF)
    d = {"model":row["model"],"term":row["term"],"CI_geometric_center":center,
         "point_display_interval":[o-HALF,o+HALF],"center_display_range":center_range,
         "center_compatible_after_rounding":centered}
    if centered:
        se = log(hi/lo)/(2*Z95)
        se_min = log((hi-HALF)/(lo+HALF))/(2*Z95)
        se_max = log((hi+HALF)/(lo-HALF))/(2*Z95)
        d["P_from_OR_and_CI_width"] = pvalue(log(o)/se)
        d["P_range_allowing_print_precision"] = [
            pvalue(log(o+HALF)/se_min), pvalue(log(o-HALF)/se_max)]
    return d


def main():
    base = Path(__file__).resolve().parent
    w = json.loads((base/"aggregate-inputs.json").read_text(encoding="utf-8"))["wang"]
    a=w["counts"]["pathology_EPE"]
    b=w["counts"]["pathology_without_EPE"]
    assert a+b==w["counts"]["patients"]
    g=w["model1"]["grade_rows"]
    candidate = cohort_candidates(a,b,g)
    assert candidate == [((4,74),(8,27),(13,12),(8,5))]
    ci = checked_unadjusted(candidate[0],g)
    auc = rank_auc(candidate[0])
    assert auc["pair_score"]==3163 and auc["cross_pairs"]==3894 and at3(auc["auc"])==w["model1"]["auc"]
    d = [check_adjusted(row) for row in w["adjusted_rows"]]
    assert d[0]["P_range_allowing_print_precision"][0]>.001
    assert d[1]["P_range_allowing_print_precision"][0]>.05
    assert not d[2]["center_compatible_after_rounding"]
    print(json.dumps({
        "single_predictor":[{"candidate_count":len(candidate),"positive_negative_by_grade_0_3":candidate[0],
                             "held_out_CI_P_checks":ci,"held_out_empirical_auc_check":auc}],
        "adjusted_conditional_wald_checks":d
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
