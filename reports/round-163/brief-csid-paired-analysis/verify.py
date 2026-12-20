#!/usr/bin/env python3
"""Recompute only aggregate values printed in the cited publications."""
import json
from decimal import Decimal, ROUND_DOWN, ROUND_HALF_UP
from math import comb, erfc, sqrt
from pathlib import Path

I = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
w, p = I["wei2022"], I["prince2011"]


def pct(x, n, mode=ROUND_HALF_UP):
    return str((Decimal(x) * 100 / Decimal(n)).quantize(Decimal(".01"), rounding=mode))


def pearson_independence(a, b, c, d):
    n = a + b + c + d
    return n * (a*d - b*c)**2 / ((a+b)*(c+d)*(a+c)*(b+d))


C = w["table2"]
a, b, c, d = (C[key] for key in (
    "brief_positive_mmse_positive", "brief_positive_mmse_negative",
    "brief_negative_mmse_positive", "brief_negative_mmse_negative"))
n, q, m, both, either = a+b+c+d, a+b, a+c, a, a+b+c
assert [q, m, n] == [C["brief_positive_total"], C["mmse_positive_total"], C["total"]]
f = w["flow"]
assert f["wave_total"] - f["excluded_incomplete_screen_items"] - f["excluded_missing_key_variables"] == f["included"] == n
chi = pearson_independence(a, b, c, d)
mc = (b-c)**2 / (b+c)
mc_c = max(0, abs(b-c)-1)**2 / (b+c)
mc_exact = min(1.0, 2*sum(comb(b+c, k) for k in range(min(b, c)+1)) / (2**(b+c)))
p_obs = (a+d) / n
p_exp = ((a+b)*(a+c) + (c+d)*(b+d)) / n**2
kappa = (p_obs-p_exp) / (1-p_exp)
rd = (b-c) / n
rd_se = sqrt(((b+c)-(b-c)**2/n)/(n*(n-1)))
pr = {"chi_square":f"{chi:.3f}", "kappa":f"{kappa:.3f}",
      "brief_positive_pct":pct(q, n), "mmse_positive_pct":pct(m, n),
      "positive_jaccard_pct":pct(both, either)}
assert all(w["reported"][k] == v for k, v in pr.items())

columns = ("n", "brief_positive", "mmse_positive", "both_positive", "either_positive")
partitions = {}
nearest, truncate, comparisons, errors = 0, 0, 0, []
overlap_values = []
for key, rows in w["table3"].items():
    totals = [sum(row[v] for row in rows) for v in columns]
    partitions[key] = dict(zip(columns, totals))
    assert totals == [n, q, m, both, either]
    for row in rows:
        ni, qi, mi, ji, ui = [row[v] for v in columns]
        assert ui == qi+mi-ji and max(qi, mi) <= ui <= ni and ji >= 0
        printed = row["printed_percentages"]
        for name, x, den, shown in zip(
                ("brief_over_n","mmse_over_n","both_over_either"),
                (qi, mi, ji), (ni, ni, ui), printed):
            predictions = pct(x, den), pct(x, den, ROUND_DOWN)
            nearest += int(predictions[0] == shown)
            truncate += int(predictions[1] == shown)
            comparisons += 1
            if shown != predictions[0]:
                errors.append({"partition":key,"row":row["label"],"field":name,"printed":shown,
                               "numerator":x,"denominator":den,"computed_rounded":predictions[0],
                               "exact_pct_decimal_12dp":f"{Decimal(x)*100/Decimal(den):.12f}"})
        overlap_values.append(Decimal(printed[2]))
assert [str(min(overlap_values)), str(max(overlap_values))] == w["reported"]["table3_positive_jaccard_range_pct"]

ya = []
for z in p["reported_cognitive_region_rows"]:
    se, sp, j_print = (Decimal(z[k]) for k in ("sensitivity_pct", "specificity_pct", "youden"))
    j_standard = (se+sp)/100 - 1
    # 0.05 percentage points for each input printed to 0.1%; clip at 100%.
    se_lo, se_hi = max(Decimal(0), se-Decimal(".05")), min(Decimal(100), se+Decimal(".05"))
    sp_lo, sp_hi = max(Decimal(0), sp-Decimal(".05")), min(Decimal(100), sp+Decimal(".05"))
    j_low, j_high = (se_lo+sp_lo)/100 - 1, (se_hi+sp_hi)/100 - 1
    jp_low, jp_high = j_print-Decimal(".005"), j_print+Decimal(".005")
    compatible = max(jp_low, j_low) <= min(jp_high, j_high)
    ya.append({
        "region":z["region"], "threshold_lt":z["threshold_lt"], "printed":z["youden"],
        "method_as_printed_recalculation":str(-j_standard),
        "standard_recalculation":str(j_standard),
        "standard_rounding_at_2dp":str(j_standard.quantize(Decimal(".01"), rounding=ROUND_HALF_UP)),
        "standard_bound_from_printed_rates":[str(j_low),str(j_high)],
        "print_rounding_interval":[str(jp_low),str(jp_high)],
        "compatible_after_input_rounding":compatible
    })
assert w["brief_scoring"]["positive_inclusive_max"] + 1 == p["combined_positive_strict_lt"]
assert [w["brief_scoring"][k] for k in ("combined_min", "combined_max")] == p["combined_theoretical_range"]

R = {
  "wei2022": {
    "count_and_positive_rebuild": {
      "n":n, "brief":q, "mmse":m, "both":both, "either":either, "both_negative":d,
      "paired_disagreements":b+c, "included_pct_of_wave_total":pct(n, f["wave_total"])
    },
    "tests_by_null_hypothesis":{
      "pearson_independence_chi_square":chi, "pearson_independence_p":erfc(sqrt(chi/2)),
      "mcnemar_marginal_equality_chi_square":mc, "mcnemar_marginal_equality_p":erfc(sqrt(mc/2)),
      "mcnemar_continuity_corrected_chi_square":mc_c, "mcnemar_continuity_corrected_p":erfc(sqrt(mc_c/2)),
      "mcnemar_exact_conditional_two_sided_p":mc_exact,
      "ordinary_unpaired_rates_pearson_chi_square_for_comparison_only":pearson_independence(q,n-q,m,n-m)
    },
    "agreement_and_marginal_difference":{
      "reproduction_rounded":pr,
      "observed_whole_sample_agreement_pct":pct(a+d,n),
      "chance_expected_agreement":p_exp,"cohen_kappa":kappa,
      "brief_minus_mmse_positive_risk_difference_pp":100*rd,
      "wald_paired_unweighted_95_ci_pp":[100*(rd-1.959963984540054*rd_se),100*(rd+1.959963984540054*rd_se)]
    },
    "clinical_reference_boundary":{
      "OR_rule_positive_count_pct":[either,pct(either,n)],
      "AND_rule_positive_count_pct":[both,pct(both,n)],
      "by_margins_only_accuracy_difference_sharp_bounds_pp":[-100*(b+c)/n,100*(b+c)/n]
    },
    "table3_checks":{
      "partitions":partitions, "published_percentage_cells":comparisons,
      "rounded_half_up_matches":nearest,"uniform_truncate_matches":truncate,"rounding_differences":errors
    }
  },
  "prince2011_youden_cognitive_controls":ya,
  "score_versions_check":{
     "combined_wei_inclusive_upper":w["brief_scoring"]["positive_inclusive_max"],
     "combined_prince_integer_strict_upper":p["combined_positive_strict_lt"],
     "chan_hong_kong_full_version_total":sum(I["edition_controls"]["chan2003"]["n"]),
     "liu_taiwan_full_version_total":sum(I["edition_controls"]["liu2005"]["n"])
  }
}
print(json.dumps(R,ensure_ascii=False,indent=2))
