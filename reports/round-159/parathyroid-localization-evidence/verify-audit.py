#!/usr/bin/env python3
"""Offline rechecks of public diagnostic aggregates; no clinical rows."""
import json
import sys
from decimal import Decimal, ROUND_HALF_EVEN, ROUND_HALF_UP
from fractions import Fraction as F
from math import comb, erfc, sqrt
from pathlib import Path


def ceil(x):
    return -(-x.numerator // x.denominator)


def accepts(num, den, pct):
    scale = 10 ** len(pct.partition(".")[2])
    q = F(100 * num * scale, den) + F(1, 2)
    return F(q.numerator // q.denominator, scale) == F(pct)


def bounds(pct):
    h = F(1, 2 * 10 ** len(pct.partition(".")[2]))
    x = F(pct)
    return x - h, x + h


def count_candidates(pct, den):
    lo, hi = bounds(pct)
    return range(max(0, ceil(lo * den / 100)), min(den + 1, ceil(hi * den / 100)))


def denominator_given_misses(pct, misses):
    lo, hi = bounds(pct)
    assert 0 < lo < hi < 100 and misses > 0
    return range(ceil(100 * misses / (100 - lo)), ceil(100 * misses / (100 - hi)))


def r(n, d):
    return round(100 * n / d, 8)


def stats(q):
    tp, fn, fp, tn = q
    return [r(tp, tp + fn), r(tn, tn + fp), r(tp + tn, sum(q)),
            r(tp, tp + fp), r(tn, tn + fn)]


def sens_ppv_npv_acc_matching(pos, marks):
    se, _sp, ac, ppv, npv = marks
    out = []
    lo, hi = bounds(ppv)
    for tp in count_candidates(se, pos):
        fn = pos - tp
        first_fp = int(100 * tp / hi - tp) + 1
        end_fp = int(100 * tp / lo - tp) + 1
        for fp in range(first_fp, end_fp):
            for n_predicted_negative in denominator_given_misses(npv, fn):
                tn = n_predicted_negative - fn
                if accepts(tp + tn, pos + tn + fp, ac):
                    out.append([tp, fn, fp, tn])
    return out


def count_discordants(n, a, b):
    return [(a - both, b - both) for both in range(max(0, a + b - n), min(a, b) + 1)]


def exactm(x, y):
    return min(F(1), F(2 * sum(comb(x + y, i) for i in range(min(x, y) + 1)), 2 ** (x + y)))


def mc_cc(x, y):
    return F(max(0, abs(x - y) - 1) ** 2, x + y)


def three_decimals(x, mode):
    return (Decimal(x.numerator) / Decimal(x.denominator)).quantize(Decimal("0.001"), rounding=mode)


def pearson2(a, b, c, d):
    return F((a+b+c+d)*(a*d-b*c)**2, (a+b)*(c+d)*(a+c)*(b+d))


def print_fraction(x):
    return round(float(x), 8)


a = json.load(sys.stdin if "--stdin" in sys.argv else
              Path(__file__).with_name("aggregate-inputs.json").open(encoding="utf-8"))
wang, li, ct = (a[k] for k in ["wang_2022", "li_2019", "pumch_4dct_control"])
p = wang["ref_positive"]
w = {k: sens_ppv_npv_acc_matching(p, d)
     for k, d in wang["display_order_Se_Sp_Acc_PPV_NPV"].items()}
assert all(len(s) == 1 for s in w.values())
w = {k: s[0] for k, s in w.items()}
spec = {k: stats(q)[1] for k, q in w.items()}
s, g = w["SPECT_CT"], w["planar"]
d_se = count_discordants(p, s[0], g[0])
d_ac = count_discordants(sum(s), s[0] + s[3], g[0] + g[3])
mt = wang["SPECT_CT_vs_planar_chi2_in_abstract"]
md = [[(x, y) for x, y in abc
       if three_decimals(mc_cc(x, y), ROUND_HALF_EVEN) == Decimal(show)]
      for abc, show in zip([d_se, d_ac], mt[:2])]
assert md == [[(16, 0)], [(17, 0)]]
npv_chi = pearson2(s[3], s[1], g[3], g[1])
c_se, c_ac = md[0][0], md[1][0]
both_predicted_negative = s[1] + g[3]   # nested in the two classes under these two fingerprints

li_full = {}
for k, row in li["printed_table_reference_TP_FN_FP"].items():
    tp, fn, fp = row
    target = li["printed_accuracy_pct"][k]
    sols = [n - tp - fn - fp for n in denominator_given_misses(target, fp + fn)]
    assert len(sols) == 1
    li_full[k] = row + sols
nall = sum(li["printed_table_reference_TP_FN_FP"]["SPECT_CT"][:2])
nct = sum(li["printed_table_reference_TP_FN_FP"]["CT"][:2])
total_spect_positive = li_full["SPECT_CT"][0]
ct_positive = li_full["CT"][0]
s_bounds = [max(0, total_spect_positive - (nall - nct)), min(nct, total_spect_positive)]
tmp = [exactm(x, y) for s_tp in range(s_bounds[0], s_bounds[1]+1)
       for x, y in count_discordants(nct, s_tp, ct_positive)]
q = li_full["SPECT_CT"]
table2_possible = list(denominator_given_misses(li["SPECT_CT_Sp_as_printed_table2_and_discussion"], q[2]))
assert not table2_possible
ct_fits = []
for positive in range(1, ct["patients"]*ct["regions_per_patient"]):
    negative = ct["patients"]*ct["regions_per_patient"]-positive
    d = ct["display_order_Se_Sp_Acc_PPV_NPV"]
    for x in count_candidates(d[0], positive):
        for y in count_candidates(d[1], negative):
            if (accepts(x+y, positive+negative, d[2])
                and accepts(x, x+negative-y, d[3])
                and accepts(y, y+positive-x, d[4])):
                ct_fits.append([x, positive-x, negative-y, y])
assert ct_fits == [[55, 12, 8, 303]]
expected_derivatives = {"TP_FN_FP_TN":ct_fits[0]}
error = sum(expected_derivatives["TP_FN_FP_TN"][1:3])
expected_derivatives.update({"diagnostic_region_units":ct["patients"]*ct["regions_per_patient"],
              "if_one_unit_per_region_complete_patient_count_possible_bounds":
                  [ct["patients"]-error, ct["patients"]-((error+ct["regions_per_patient"]-1)//ct["regions_per_patient"])]})

print(json.dumps({
 "Wang_2022": {
    "TN_FP_reference_closure_TP_FN_FP_TN": w,
    "recomputed_Sp_pct": spec,
    "independent_Pearson_sensitivity_accuracy": [
      print_fraction(pearson2(s[0], s[1], g[0], g[1])),
      print_fraction(pearson2(s[0]+s[3],s[1]+s[2],g[0]+g[3],g[1]+g[2]))],
    "matched_discordant_counts_consistent_with_cc_McNemar": md,
    "cc_McNemar_sensitivity_accuracy": [print_fraction(mc_cc(*m[0])) for m in md],
    "sensitivity_chi2_half_even_vs_half_up": [
      str(three_decimals(mc_cc(*c_se), mode)) for mode in [ROUND_HALF_EVEN, ROUND_HALF_UP]],
    "exact_p_if_those_discordants": [print_fraction(exactm(*c_se)), print_fraction(exactm(*c_ac))],
    "NPV_compare_as_independent_Pearson_chi2": print_fraction(npv_chi),
    "NPV_compare_as_independent_Pearson_p_df1": round(erfc(sqrt(float(npv_chi)/2)),8),
    "intersection_size_if_both_paired_fingerprints_govern_same_units": both_predicted_negative
 },
 "Li_2019": {
    "percent_accuracy_reconstructed_TP_FN_FP_TN_at_published_TP_FN_FP": li_full,
    "percent_metrics_sensitivity_specificity_accuracy_PPV_NPV": {k:stats(q) for k,q in li_full.items()},
    "SPECT_CT_possible_negatives_with_four_FP_and_printed_93_57_pct": table2_possible,
    "CT_subset_SPECT_CT_positive_bounds_if_same_pathology_units": s_bounds,
    "two_sided_exact_McNemar_p_bounds_if_same_pathology_units": [float(f'{float(min(tmp)):.12g}'),print_fraction(max(tmp))]
 },
 "PUMCH_4DCT_region_control": expected_derivatives,
}, indent=2, sort_keys=True))
