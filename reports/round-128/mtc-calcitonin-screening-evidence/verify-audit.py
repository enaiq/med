#!/usr/bin/env python3
"""Offline reproduction from transcribed published aggregates; Python 3 stdlib."""
import json
from fractions import Fraction as F
from pathlib import Path

D = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))


def f(value):
    return round(float(value), 12)


def interval(value, percent=False):
    v = str(value)
    precision = len(v.split(".")[-1]) if "." in v else 0
    half = F(1, 2 * 10**precision)
    scale = 100 if percent else 1
    return (F(v) - half) / scale, (F(v) + half) / scale


def compatible_hits(n, published):
    lo, hi = interval(published, percent=True)
    return [k for k in range(n + 1) if lo <= F(k, n) < hi]


def compatible_denominators(k, published, largest):
    lo, hi = interval(published, percent=True)
    return [n for n in range(k, largest + 1) if lo <= F(k, n) < hi]


def performance(tp, fn, tn, fp):
    se, sp = F(tp, tp + fn), F(tn, tn + fp)
    return dict(tp=tp, fn=fn, tn=tn, fp=fp, sensitivity=f(se), specificity=f(sp),
                youden=f(se + sp - 1), binary_score_auc=f((se + sp) / 2),
                ppv=f(F(tp, tp + fp)))


def key(row):
    result = row.get("bibliography_key") or row["doi"]
    assert result
    return result


def bibliographic_crosswalk(pdf, html):
    return {str(p["ref"]): [r["ref"] for r in html if key(r) == key(p)] for p in pdf}


u = D["guideline_unit"]
factors = {"pg/mL": 1, "ng/mL": 1000, "ng/L": 1}
pg = {version: [v["amount"] * factors[v["unit"]] for v in rows] for version, rows in u.items()}
ratio = F(pg["issue_2012"][1], pg["issue_2012"][0])
assert ratio == 1000 and pg["reprint_2013"] == [100, 100]

y = D["yin_2018"]
p_total = y["operated_histologic_mtc"]
n_total = y["operated_total"] - p_total
p_hi = sum(r["mtc"] for r in y["table_1_positive_ordered_bins"])
n_hi = sum(r["total"] for r in y["table_1_positive_ordered_bins"]) - p_hi
p_lo, n_lo = p_total - p_hi, n_total - n_hi
tps = compatible_hits(p_hi, y["fig_1_sensitivity_percent"])
tns = compatible_hits(n_hi, y["fig_1_specificity_percent"])
assert (p_hi, n_hi, p_lo, n_lo, tps, tns) == (11, 166, 1, 1744, [10], [161])
assert not compatible_hits(p_total, y["fig_1_sensitivity_percent"])
assert not compatible_hits(n_total, y["fig_1_specificity_percent"])
tp, tn = tps[0], tns[0]
selected = performance(tp, p_hi - tp, tn, n_hi - tn)
whole = performance(tp, p_total - tp, tn + n_lo, n_hi - tn)
assert round(selected["youden"], 3) == float(y["sec_2_2_youden"])
max_fp = sum(r["total"] - r["mtc"] for r in y["table_1_positive_ordered_bins"][1:])

# Pairwise ranking AUC. Each win counts 2, tie 1, and loss 0.
hi_pair_n = p_hi * n_hi
lo, hi = interval(y["fig_1_auc"])
possible_twice = [v for v in range(2 * hi_pair_n + 1) if lo <= F(v, 2 * hi_pair_n) < hi]
assert possible_twice == [3512, 3513, 3514, 3515]
wins_cross = p_hi * n_lo
losses_cross = p_lo * n_hi
unknown_low = p_lo * n_lo
whole_pair_n = p_total * n_total
assert hi_pair_n + wins_cross + losses_cross + unknown_low == whole_pair_n
auc_lo = F(possible_twice[0] + 2 * wins_cross, 2 * whole_pair_n)
auc_hi = F(possible_twice[-1] + 2 * wins_cross + 2 * unknown_low, 2 * whole_pair_n)

c = D["caca_2025"]
pdf, html = c["pdf_p875_878"], c["hep_html_references"]
assert [r["ref"] for r in pdf] == list(range(1, 55))
assert [r["ref"] for r in html] == list(range(1, 72))
cross = bibliographic_crosswalk(pdf, html)
assert sorted(j for cs in cross.values() for j in cs) == list(range(1, 72))
stable = [i for i in range(1, 55) if i in cross[str(i)]]
doubled = [i for i in range(1, 55) if len(cross[str(i)]) == 2]
assert len(doubled) == 17 and stable == [1, 2, 3] and cross["11"] == [16] and cross["54"] == [71]
for printed, listed in ((11, 16), (54, 71)):
    assert pdf[printed - 1]["doi"] == html[listed - 1]["doi"]
book = c["html_unrelated_doi_landing_identity"]
assert pdf[5]["doi"] is None and all(html[i - 1]["doi"] == book["doi"] for i in cross["6"])
ctrl = c["same_platform_control"]
ctrl_map = bibliographic_crosswalk(ctrl["pdf_sample"], ctrl["html_sample"])
assert ctrl_map == {"6": [6, 7], "7": [8, 9]}

h = D["hou_2024"]
group_n = [h["screened_during_preop"], h["comparison_group"]]
assert sum(group_n) == h["already_confirmed_mtc_total"]
h_counts = {k: [compatible_hits(n, percent) for n, percent in zip(group_n, pct)]
            for k, pct in h["published_percent"].items()}
assert h_counts == {"mortality": [[1], [4]], "recurrence": [[], [8]],
                    "total_thyroidectomy": [[107], [15]], "lymph_node_dissection": [[116], [16]]}

co = D["costante_2007"]
overall_mtc = co["diagnosed_mtc"]
n_all = co["consecutive_nodular_thyroid_disease"]
co_100, co_50, co_20, co_total = co["abstract_thresholds"]
n100 = overall_mtc - co_50["histologically_verified_mtc"] - co_20["histologically_verified_mtc"]
parts = [compatible_denominators(r["histologically_verified_mtc"], r["printed_ppv_percent"], n_all)
         for r in [co_50, co_20, co_total]]
assert n100 == 9 and parts == [[8], [48], [65]] and n100 + parts[0][0] + parts[1][0] == parts[2][0]
known_pos = [n100, co_50["histologically_verified_mtc"], co_20["histologically_verified_mtc"]]
known_operated = [n100, co_50["histologically_verified"], co_20["histologically_verified"]]

R = {
    "guideline_units":{"normalized_pg_per_ml":pg,"second_to_first_2012_ratio":f(ratio)},
    "yin_2018":{
        "same_1922_surgical_scope":{"mtc":p_total,"other":n_total,"exact_mtc_percentage":f(F(100*p_total, y["operated_total"]))},
        "cutpoint_fig1_only":{"known_high_ct_stratum":{"mtc":p_hi, "other":n_hi}, "matrix":selected},
        "same_cutpoint_all_1922":{"added_low_ct_mtc":p_lo,"added_low_ct_other":n_lo,"matrix":whole,
            "high_bin_only_max_false_positives":max_fp,
            "high_bin_only_specificity_floor":f(F(n_total-max_fp,n_total))},
        "possible_integer_numerators_to_reproduce_fig1_on_full_denominators":{
            "sensitivity":compatible_hits(p_total,y["fig_1_sensitivity_percent"]),
            "specificity":compatible_hits(n_total,y["fig_1_specificity_percent"])},
        "unweighted_full_continuous_auc_outer_interval_conditional":{
            "selected_pairs":hi_pair_n,"full_pairs":whole_pair_n,
            "selected_doubled_concordance_counts":possible_twice,
            "known_cross_strata_wins":wins_cross,"known_cross_strata_losses":losses_cross,
            "unknown_below_selection_pairs":unknown_low,
            "lower":f(auc_lo),"upper":f(auc_hi)}
    },
    "caca_publishing_crosswalk":{
        "printed_count":len(pdf),"html_count":len(html),"expanded_bilingual_print_ids":doubled,
        "same_number_print_ids":stable,"different_source_at_same_number_count":len(pdf)-len(stable),
        "printed_to_html":cross,
        "focus_same_number_versions":{str(i):{"actual_print_doi":pdf[i-1]["doi"],"web_doi_at_same_number":html[i-1]["doi"]} 
            for i in [7, 8, 11, 12, 13, 54]},
        "printed_book_ref_6_to_html_9_10_added_doi":book["doi"],
        "separate_issue_sample_crosswalk":ctrl_map
    },
    "hou_print_percent_integer_check_on_all_127_and_22":h_counts,
    "costante_2007":{
        "observed_mtc_fraction":f(F(overall_mtc,n_all)),"observed_mtc_per_200":f(F(200*overall_mtc,n_all)),
        "nominal_number_per_one_observed_mtc":f(F(n_all,overall_mtc)),
        "implied_threshold_denominators_gt100_50to100_20to50":[n100,parts[0][0],parts[1][0]],
        "histologically_observed_mtc_numbers":known_pos,"within_operated_stratum_counts":known_operated,
        "published_20_and_over_ppv_integer_denominator":parts[2][0],
        "within_operated_pooled_fraction":f(F(sum(known_pos),sum(known_operated)))}
}
print(json.dumps(R, ensure_ascii=False, indent=2, sort_keys=True))
