#!/usr/bin/env python3
"""Verify published aggregate labels; no participant or image data."""
from decimal import Decimal, ROUND_HALF_UP
from itertools import product
import json
from pathlib import Path

INPUT = Path(__file__).with_name("aggregate-inputs.json")
AG = json.loads(INPUT.read_text(encoding="utf-8"))


def shown(n, d, unit, digits):
    return format((Decimal(n) * unit / d).quantize(
        Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP
    ), "f")


def fraction(n, d):
    return {"numerator": n, "denominator": d,
            "percent": shown(n, d, 100, 6)}


def summarize(quad):
    tp, fn, tn, fp = quad
    p, n = tp + fn, tn + fp
    return {
        "tp_fn_tn_fp": list(quad), "actual_positive_negative": [p, n],
        "sensitivity": fraction(tp, p), "specificity": fraction(tn, n),
        "accuracy": fraction(tp + tn, p + n),
        "false_negative_rate": fraction(fn, p),
        "false_positive_rate": fraction(fp, n),
    }


def fits(p_n, fields, unit=100, digits=1):
    p, n = p_n
    return [
        [tp, p - tp, tn, n - tn]
        for tp, tn in product(range(p + 1), range(n + 1))
        if [shown(tp, p, unit, digits), shown(tn, n, unit, digits),
            shown(tp + tn, p + n, unit, digits)] == fields
    ]


z = AG["zhang"]
ze, zi = z["external"], z["internal"]
ep, en = ze["image_pathology"]
a, b, c, d = ze["prose_quad"]
unique_by_margins = [a, ep - a, c, en - c]
unique_by_rates = fits([ep, en], ze["table_rates"])
baseline_by_rates = fits([ep, en], ze["baseline_table_rates"])
internal = fits(zi["image_pathology"], zi["table_rates"])
people_external = fits(ze["person_pathology"], ze["person_prose_rates"], 1, 3)
assert sum(ze["person_pathology"]) == z["external_people"]
assert z["internal_people"] + z["external_people"] == z["total_people"]
assert internal == [zi["prose_quad"]]
assert unique_by_rates == [unique_by_margins] == [[a, d, c, b]]
assert shown(ep - a, ep, 100, 2) == ze["prose_FNR"]
assert shown(b, a + b, 100, 2) != ze["prose_FNR"]
assert len(baseline_by_rates) == len(people_external) == 1
assert shown(baseline_by_rates[0][1], ep, 100, 2) == ze["baseline_prose_FNR"]
assert shown(zi["prose_quad"][3], zi["image_pathology"][1], 100, 2) == zi["prose_FPR"]

y = AG["yang"]
assert [sum(col) for col in zip(*y["margin_pathology"])] == y["nodules"]
n = sum(y["nodules"])
plain = [fraction(ftc, fta + ftc) for fta, ftc in y["margin_pathology"]]
permutation = []
for flip_fta, flip_ftc in product((False, True), repeat=2):
    rows = [[y["margin_pathology"][i ^ flip_fta][0],
             y["margin_pathology"][i ^ flip_ftc][1]] for i in range(2)]
    totals = list(map(sum, rows))
    totals_pp = [shown(t, n, 100, 2) for t in totals]
    rates_pp = [shown(row[1], t, 100, 2) for row, t in zip(rows, totals)]
    matches = (totals == y["published_margin_totals"]
               and totals_pp == y["published_margin_total_percent"]
               and rates_pp == y["published_margin_rate_percent"])
    permutation.append({
        "exchange_adenoma_column": flip_fta, "exchange_carcinoma_column": flip_ftc,
        "totals": totals, "total_shares_percent": totals_pp, "malignancy_percent": rates_pp,
        "matches_all_published_marginal_fields": matches,
    })
matching = [x for x in permutation if x["matches_all_published_marginal_fields"]]
assert [(x["exchange_adenoma_column"], x["exchange_carcinoma_column"])
        for x in matching] == [(True, False)]
assert y["published_margin_rate_percent"] == y["published_margin_prose_rate_percent"][::-1]
assert sum(y["solid"]["counts"]) == y["solid"]["published_total"]
assert shown(y["solid"]["counts"][1], y["solid"]["published_total"], 100, 2) == y["solid"]["published_malignancy_percent"]

c = AG["castellana"]
ns = sum(c["subtype_denominators"])
assert ns == y["reference_prose_total"]
assert all(s[-1] == y["reference_prose_each_n"] for s in c["subtype_missed"][:-1])
assert c["subtype_missed"][-1] == [0, 0, 0]
ref_rows = {
    key: {
        "original_subtype_missed_counts": rr,
        "all_subtypes_combined": fraction(sum(rr), ns),
        "widely_invasive_subtype_rate": fraction(rr[-1], c["subtype_denominators"][-1]),
        "widely_invasive_share_among_system_missed": fraction(rr[-1], sum(rr)) if sum(rr) else None,
    }
    for key, rr in zip(c["systems"], c["subtype_missed"])
}
result = {
    "zhang_external_image_grid_from_printed_prose": summarize(ze["prose_quad"]),
    "zhang_external_image_grid_from_fixed_pathology_margins": summarize(unique_by_margins),
    "zhang_external_image_rate_matches": unique_by_rates,
    "zhang_external_image_baseline": summarize(baseline_by_rates[0]),
    "zhang_internal_image_positive_control": summarize(internal[0]),
    "zhang_external_person_positive_control": summarize(people_external[0]),
    "yang_direct_same_row_rates": dict(zip(y["margin_labels"], plain)),
    "yang_four_column_permutations": permutation,
    "yang_solid_row_positive_control": fraction(y["solid"]["counts"][1], y["solid"]["published_total"]),
    "yang_reference_context": {
        "total_carcinomas": ns, "reference_subtype_counts": c["subtype_denominators"],
        "literal_one_over_total": fraction(y["reference_prose_each_n"], ns),
        "one_over_widely_invasive": fraction(y["reference_prose_each_n"], c["subtype_denominators"][-1]),
        "by_system": ref_rows,
    },
}
print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))
