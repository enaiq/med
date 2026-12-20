#!/usr/bin/env python3
"""Reconstruct only published aggregates. Python standard library; offline."""
import json
import sys
from fractions import Fraction as F
from math import comb, exp, log, sqrt
from pathlib import Path


def nearest(x, digits=0):
    """Round non-negative fractions to the nearest, with ties upward."""
    q = x * 10 ** digits + F(1, 2)
    return F(q.numerator // q.denominator, 10 ** digits)


def dor(tp, tn, pos, neg):
    return F(tp * tn, (pos - tp) * (neg - tn))


def matches(pos, neg, printed):
    se, sp, odds = printed["sensitivity_pct"], printed["specificity_pct"], F(printed["DOR"])
    return [
        (tp, tn)
        for tp in range(1, pos)
        for tn in range(1, neg)
        if nearest(F(100 * tp, pos)) == se and nearest(F(100 * tn, neg)) == sp
        and nearest(dor(tp, tn, pos, neg), 1) == odds
    ]


def quantify(row, pos, neg, remove):
    sol = matches(pos, neg, row)
    assert len(sol) == 1
    tp, tn = sol[0]
    fn, fp = pos - tp, neg - tn
    d = dor(tp, tn, pos, neg)
    scale = 1.959963984540054 * sqrt(sum(1 / x for x in [tp, fn, fp, tn]))
    return dict(
        table3_display=row,
        full_table_TP_FN_FP_TN=[tp, fn, fp, tn],
        full_specificity_pct=round(100 * tn / neg, 8),
        full_DOR=round(float(d), 8),
        ordinary_log_Wald_95_CI=[round(exp(log(d) + s * scale), 8) for s in (-1, 1)],
        pathology_only_if_removed_as_TN=dict(
            table_TP_FN_FP_TN=[tp, fn, fp, tn - remove],
            specificity_pct=round(100 * (tn - remove) / (neg - remove), 8),
            DOR=round(float(dor(tp, tn - remove, pos, neg - remove)), 8),
        ),
    )


def three_groups(table):
    pos, totals = [r[0] for r in table], [r[1] for r in table]
    neg = [n - k for k, n in table]
    n, k = sum(totals), sum(neg)
    expected = [(F(t * (n - k), n), F(t * k, n)) for t in totals]
    chi = sum((v - e) ** 2 / e for pp, nn, (ep, en) in zip(pos, neg, expected)
              for v, e in [(pp, ep), (nn, en)])
    denominator = comb(n, k)
    mass_observed = comb(totals[0], neg[0]) * comb(totals[1], neg[1]) * comb(totals[2], neg[2])
    weight_observed = neg[1] + 2 * neg[2]
    mass_omnibus = mass_trend = 0
    for a in range(k + 1):
        for b in range(k - a + 1):
            c = k - a - b
            if any(v > t for v, t in zip([a, b, c], totals)):
                continue
            mass = comb(totals[0], a) * comb(totals[1], b) * comb(totals[2], c)
            if mass <= mass_observed:
                mass_omnibus += mass
            if b + 2 * c <= weight_observed:
                mass_trend += mass
    return dict(
        rates_pct=[round(100 * pp / t, 8) for pp, t in zip(pos, totals)],
        total_positive_and_total=[sum(pos), n],
        pearson_chi_square_df2=round(float(chi), 8),
        pearson_p=round(exp(-float(chi) / 2), 8),
        fisher_freeman_halton_probability_ordering_p=round(mass_omnibus / denominator, 8),
        exact_one_sided_score_trend_p=round(mass_trend / denominator, 8),
    )


a = json.load(sys.stdin if "--stdin" in sys.argv else
              Path(__file__).with_name("aggregate-inputs.json").open(encoding="utf-8"))
db, guo = a["de_bloeme"], a["guo"]
f = db["flow"]
hist_neg = sum(f["negative_histology_breakdown"])
neg = hist_neg + f["disc_clear_and_not_enucleated"]
all_controls = f["healthy_contralateral"] + neg
pos = f["histology_PLONI"]
assert [sum(row) for row in zip(*guo["age_groups_patient_eye"])] == [108, 127]
assert pos + all_controls == (f["patients_quality_retained"] * 2
                              - f["eye_artefact_only"] - f["disc_touch_and_not_enucleated"])
result = dict(
    guo=dict(age_group_totals=[sum(row) for row in zip(*guo["age_groups_patient_eye"])],
             table4_age_p_values_under_0_05={
                 k: v for k, v in guo["table4_age_p_values"].items()
                 if v.startswith("<") or float(v) < 0.05
             },
             rate_reconstruction=three_groups(guo["calcified_and_total_by_stage"])),
    de_bloeme=dict(
        primary_diagnostic_positive_negative_denominators=[pos, neg],
        tissue_confirmed_positive_negative_denominators=[pos, hist_neg],
        candidates_if_healthy_contralateral_were_included=[
            len(matches(pos, all_controls, row)) for row in db["table3"]
        ],
        source_and_pathology_restricted=[
            quantify(row, pos, neg, f["disc_clear_and_not_enucleated"]) for row in db["table3"]
        ],
    ),
)
print(json.dumps(result, indent=2, ensure_ascii=False, sort_keys=True, allow_nan=False))
