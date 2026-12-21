#!/usr/bin/env python3
"""Offline verification of R221 adult clinical literature aggregate fields."""
import json
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
d = json.loads((HERE / "aggregate-inputs.json").read_text(encoding="utf-8"))
orig, rev, cn = (d[k] for k in ("original_author_abstract", "systematic_review", "binzhou_review"))


def within(x, target, unit):
    # Closed rounding cells are conservative and admit either tie convention.
    return abs(x - Fraction(target)) <= Fraction(unit) / 2


def out(x):
    return round(float(x), 10)


def lookup(n, value, unit, scale=1):
    return [v for v in range(n + 1) if within(Fraction(scale*v, n), value, unit)]


def confusion_cap(nmax, se, sp):
    fits = []
    for positive in range(1, nmax):
        possible_tp = lookup(positive, se, ".001")
        if not possible_tp:
            continue
        for negative in range(1, nmax+1-positive):
            possible_tn = lookup(negative, sp, ".001")
            for tp in possible_tp:
                for tn in possible_tn:
                    fits.append((tp, positive-tp, tn, negative-tn))
    return fits


def positives(x):
    return x[0]+x[1]


def negatives(x):
    return x[2]+x[3]


def widths(x):
    return Decimal(x["ci"][1])-Decimal(x["ci"][0])


def pointrow(x):
    return {k:x[k] for k in ("point", "ci")}


n = orig["n_total"]
trn = orig["n_training"]
van = orig["n_external_validation"]
p = rev["table4_all_pT2"]
q = rev["table4_all_pT1"]
tl = rev["table6_training"]
vl = rev["table6_validation"]
tt = rev["training_text"]
vt = rev["validation_text"]
ta = orig["training"]
va = orig["external_validation"]

assert p+q == n == trn+van == cn["table1_n"]
assert pointrow(tl) == ta == cn["training"]
assert pointrow(vl) == va == pointrow(vt)
assert va["point"] == cn["external_validation"]["point"]
assert tt["point"] == ta["point"] and tt["ci"] == va["ci"] and tt["ci"] != ta["ci"]
assert (tt["sensitivity"],tt["specificity"]) == (tl["sensitivity"],tl["specificity"])
assert (vt["sensitivity"],vt["specificity"]) == (vl["sensitivity"],vl["specificity"])

full_pct_candidates = lookup(n, orig["pT2_pct_one_place"], ".1", 100)
asterisk_count = p
by_distance = sorted(range(n+1), key=lambda a:abs(Fraction(100*a,n)-Fraction(orig["pT2_pct_one_place"])))[:2]
denom_candidates = [(x, lookup(x, orig["pT2_pct_one_place"], ".1", 100)) for x in range(n,0,-1)]
max_used = next(x for x, y in denom_candidates if y)
assert full_pct_candidates == [] and by_distance == [100,101] and max_used == 161

training_possible = confusion_cap(trn, tl["sensitivity"], tl["specificity"])
validation_possible = confusion_cap(van, vl["sensitivity"], vl["specificity"])
tr_full = [x for x in training_possible if sum(x)==trn]
va_full = [x for x in validation_possible if sum(x)==van]
assert tr_full == [(57,14,35,10)] and va_full == [(24,11,11,1)]
t, v = tr_full[0],va_full[0]
joint = [
    (a,b) for a in training_possible for b in validation_possible
    if positives(a)+positives(b) <= p and negatives(a)+negatives(b) <= q
]
retained = max(sum(a)+sum(b) for a,b in joint)
best = [(a,b) for a,b in joint if sum(a)+sum(b)==retained]
assert retained == 153 and best==[((49,12,35,10),(24,11,11,1))]
sub_t, sub_v = best[0]
prevalence_printed = Fraction(orig["pT2_pct_one_place"])
count_cell = [(prevalence_printed - Fraction(".05"))*n/100, (prevalence_printed + Fraction(".05"))*n/100]

result = {
    "population": {
        "original_N": n, "training_N": trn, "validation_N": van,
        "stage_table_N": p+q, "published_table_pT2": p, "published_table_pT1": q
    },
    "auc_lineage": {
        "author_training": ta, "author_validation": va,
        "review_prose_training": pointrow(tt), "review_prose_validation": pointrow(vt),
        "review_table6_training": pointrow(tl), "review_table6_validation": pointrow(vl),
        "binzhou_training": cn["training"], "binzhou_validation": cn["external_validation"],
        "width_training": str(widths(tl)),
        "width_review_prose_training": str(widths(tt)),
        "width_increase": str(widths(tt)-widths(tl)),
        "width_ratio": round(float(widths(tt)/widths(tl)),10),
        "lower_endpoint_difference": str(Decimal(tt["ci"][0])-Decimal(tl["ci"][0])),
        "upper_endpoint_difference": str(Decimal(tt["ci"][1])-Decimal(tl["ci"][1]))
    },
    "published_pT2_share_check": {
        "claimed_percent": orig["pT2_pct_one_place"],
        "required_real_count_closed_cell": [out(x) for x in count_cell],
        "counts_at_N163": full_pct_candidates,
        "closest_counts_and_percents": [[k,out(Fraction(100*k,n))] for k in by_distance],
        "table4_count_percent": out(Fraction(100*asterisk_count,n)),
        "largest_at_most_N163_that_can_display_61_5": max_used,
        "counts_at_that_denominator": lookup(max_used, orig["pT2_pct_one_place"],".1",100)
    },
    "conditional_rate_grid": {
        "count_order": ["TP","FN","TN","FP"],
        "positive_definition": "pT2 within the original pT1-pT2 study",
        "fixed_train_fits": tr_full, "fixed_validation_fits": va_full,
        "fixed_total_pT2": positives(t)+positives(v),
        "fixed_total_pT1": negatives(t)+negatives(v),
        "relaxed_training_fit_count": len(training_possible),
        "relaxed_validation_fit_count": len(validation_possible),
        "relaxed_using_table4_max_retained": retained,
        "relaxed_maximizers": best,
        "relaxed_min_total_outside_ordinary_rate_calculation": n-retained,
        "positive_outside_at_maximizer": p-positives(sub_t)-positives(sub_v),
        "negative_outside_at_maximizer": q-negatives(sub_t)-negatives(sub_v),
    }
}
print(json.dumps(result, ensure_ascii=False, sort_keys=True, indent=2))
