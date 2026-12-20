#!/usr/bin/env python3
"""Recalculate public clinical aggregates. Python 3 standard library; offline."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from math import erfc, sqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
D = json.loads((HERE / "inputs.json").read_text(encoding="utf-8"))

def quantize(v, target):
    return Decimal(str(v)).quantize(Decimal(1).scaleb(Decimal(target).as_tuple().exponent),
                                   rounding=ROUND_HALF_UP)

def count_candidates(n, printed, scale=100):
    return [k for k in range(n + 1)
            if quantize(Decimal(scale * k) / n, printed) == Decimal(printed)]

def statistic(n1, c1, n2, c2):
    a, b, c, d = c1, n1 - c1, c2, n2 - c2
    chi = Fraction((n1 + n2) * (a*d - b*c)**2, n1*n2*(a+c)*(b+d))
    return float(chi), erfc(sqrt(float(chi) / 2))

def pct(a, n):
    return float(Fraction(a * 100, n))

h = D["hu2003"]
table1 = []
for label, n1, c1, rp1, n2, c2, rp2, chi_pub, p_pub in h["table1"]:
    assert n1 + n2 == h["n"] and c1 + c2 == h["global_cases"]
    chi, p = statistic(n1, c1, n2, c2)
    op, cut = p_pub[0], float(p_pub[1:])
    table1.append({
        "label": label, "counts_first_second": [[c1,n1],[c2,n2]],
        "rates_percent_first_second": [pct(c1,n1), pct(c2,n2)],
        "published_percentages_match": all(
            c in count_candidates(n, r) for (c,n,r) in [(c1,n1,rp1),(c2,n2,rp2)]
        ),
        "pearson_chi_square_df_1": chi, "printed_chi_square": chi_pub,
        "chi_square_matches_printed_digits": quantize(chi, chi_pub) == Decimal(chi_pub),
        "pearson_P": p, "printed_P_statement": p_pub,
        "P_statement_matches": p < cut if op == "<" else p > cut,
        "risk_difference_first_minus_second_pp": pct(c1,n1)-pct(c2,n2)
    })
assert all(r["published_percentages_match"] and r["chi_square_matches_printed_digits"]
           and r["P_statement_matches"] for r in table1)

domain_results = [{"domain": name, "counts_match_printed": c in count_candidates(h["n"],printed)}
                  for name, c, printed in h["domain_results"]]
assert all(row["counts_match_printed"] for row in domain_results)
max_domain_name, max_domain_count, max_domain_printed = max(h["domain_results"], key=lambda r:r[1])

sw = D["schwamm1987"]
swm = dict(sw["false_negative_pct_by_explicit_test"])
hu_keys, hu_vals = h["p221_nominal_test_name_order_for_comparison"], h["p221_printed_false_negative_number_sequence"]
compare = {key: {"Hu_literal_sequence_percent": printed, "Schwamm_named_percent": swm[key],
                 "difference_pp": int(printed)-int(swm[key]),
                 "compatible_original_counts": count_candidates(sw["n"],swm[key])}
           for key, printed in zip(hu_keys,hu_vals)}
assert [k for k,d in compare.items() if d["difference_pp"]] == ["MMSE","CCSE"]

t92, t94, t22 = D["tatemichi1992"], D["tatemichi1994"], D["tang2022"]
n0, y0 = t92["stroke_total"], t92["dementia_total"]
sub = t92["dementia_subtypes"]
ad, other, vas = sub["AD_CVA"], sub["other"], sub["SRD"] + sub["focal"]
assert sum(sub.values()) == y0 and ad == t94["excluded_AD_CVA_n"]
assert vas == t92["vascular_related_n"] == t94["introduced_dementia_n"]
assert n0-ad == t94["stroke_n"] == t92["printed_recalculated_denominator"]
assert ad+other == t92["text_exclusion_count"]

control_counts = count_candidates(t94["control_n"],t94["control_cognitive_impairment_pct"])
stroke_counts = count_candidates(t94["stroke_n"],t94["stroke_cognitive_impairment_pct"])
assert control_counts == [9] and stroke_counts == [t94["stroke_cognitive_impairment"]]
observed_controls = pct(control_counts[0],t94["control_n"])
observed_stroke = pct(stroke_counts[0],t94["stroke_n"])
subtract_rounded = float(Decimal(t94["stroke_cognitive_impairment_pct"])-
                         Decimal(t94["control_cognitive_impairment_pct"]))
use_nominal = float(Decimal(t94["stroke_cognitive_impairment_pct"])-
                    Decimal(t94["printed_control_subtraction_pct"]))
assert quantize(use_nominal,t94["printed_corrected_pct"]) == Decimal(t94["printed_corrected_pct"])
assert quantize(subtract_rounded,t94["printed_corrected_pct"]) != Decimal(t94["printed_corrected_pct"])
assert len(t22["table2_case_counts"]) == t22["study_n"] == len(t22["table2_reference_labels"])
assert sum(t22["table2_case_counts"]) == t22["printed_PSCI_cases"]

cc=D["chan2002"]

out = {
    "hu2003": {
        "global": {"cases":h["global_cases"],"n":h["n"],"percent":pct(h["global_cases"],h["n"])},
        "table1_matches":len(table1), "table1":table1,
        "domain_counts_match":len(domain_results),"domain_checks":domain_results,
        "maximum_single_domain_and_conditional_union_bound": {
            "domain":max_domain_name,"count":max_domain_count,"printed_percent":max_domain_printed,
            "minimum_gap_if_global_equals_union": max_domain_count-h["global_cases"],
            "minimum_gap_pp_if_global_equals_union":pct(max_domain_count-h["global_cases"],h["n"])
        },
        "named_false_negative_comparison_if_read_in_printed_test_order":compare
    },
    "tatemichi_cohort": {
        "all_dementia_original_n": y0, "all_dementia_original_denominator": n0,
        "all_dementia_original_pct":pct(y0,n0), "clinical_dementia_if_only_AD_CVA_removed": {
            "n":y0-ad,"denominator":n0-ad,"percent":pct(y0-ad,n0-ad)
        },
        "vascular_dementia_in_population_excluding_only_AD_CVA": {
            "n":vas,"denominator":n0-ad,"percent":pct(vas,n0-ad)
        },
        "vascular_dementia_if_both_groups_excluded_from_sample": {
            "n":vas,"denominator":n0-ad-other,"percent":pct(vas,n0-ad-other)
        },
        "1994_cognitive_impairment": {
            "stroke_aggregate":[stroke_counts[0],t94["stroke_n"]],
            "ordinary_rounding_control_candidate":[control_counts[0],t94["control_n"]],
            "observed_rounded_pct_difference_pp":subtract_rounded,
            "count_based_pct_difference_pp":observed_stroke-observed_controls,
            "subtract_nominal_5_from_rounded_pct_pp":use_nominal
        }
    },
    "chan2002_conditional_full_groups": {
        "sensitivity_numerator_options":count_candidates(cc["stroke"],cc["clinical_discrimination_sensitivity"],1),
        "specificity_numerator_options":count_candidates(cc["control"],cc["clinical_discrimination_specificity"],1)
    },
    "tang2022_table2": {"lines":len(t22["table2_reference_labels"]),
                         "case_count_sum":sum(t22["table2_case_counts"]),
                         "hu_reference_number_occurrences":t22["table2_reference_labels"].count(t22["hu_discussion_reference"])}
}
print(json.dumps(out, ensure_ascii=False, indent=2))
