#!/usr/bin/env python3
"""Recompute aggregate proportions and dimensional labels."""
import json
from pathlib import Path

def round_integer_percent(a,b):
    return (200*a+b)//(2*b)

def solve(x):
    xu,w,o=(x[k] for k in ("xu_2021","wang_2018","oberc_2025"))
    neg=xu["maximum_diameter_comparisons"]
    assert all(r["printed_stat"]=="chi_square" and r["stat"]<0 for r in neg)
    assert all(v>=0 for v in xu["adjacent_relevant_history_chi_square"])
    assert w["diagnostic_ccprcc"]["unit"]==w["comparison_table_age_units"]["V"]==w["comparison_table_age_units"]["VI"]=="year"
    assert w["followup"]["printed_age_unit"]=="month"
    assert w["followup"]["n"][0]==25 and w["diagnostic_ccprcc"]["n"]==26
    assert sum(o["initial_categories"])==o["tumours"]
    assert sum(o["final_pathology_counts"])==o["subsequently_rechecked_n"]
    n,q=o["subsequently_rechecked_n"],o["subsequently_rechecked_printed_pct"]
    implied=[d for d in range(n,o["tumours"]+1) if round_integer_percent(n,d)==q]
    assert implied==[]
    a=o["initial_categories"][-1]
    assert round_integer_percent(a,o["tumours"])==o["initial_last_group_printed_pct"]
    return {
        "xu_2021_publication_label":{
            "printed_signed_chi_square_comparisons":neg,"adjacent_nonnegative_history_label":xu["adjacent_relevant_history_chi_square"],
            "cohort_proportion_percent":100*xu["ccprcc_n"]/xu["alternate_denominator_all_rcc"]},
        "wang_2018_aggregate_units":{
            "printed_diagnostic_group_mean":w["diagnostic_ccprcc"],"followup_table_IV":w["followup"],
            "comparison_table_age_units":w["comparison_table_age_units"],
            "table_IV_means_converted_to_years_given_literal_header":[a/12 for a in w["followup"]["mean"]],
            "whole_diagnostic_fraction_percent":100*w["diagnostic_ccprcc"]["n"]/w["all_rcc"]},
        "oberc_2025_published_review":{
            "initial_last_group_exact_percent":100*a/o["tumours"],"public_review_pool_printed_percent":q,
            "public_review_percent_by_supplied_pool":{"people":100*n/o["people"],"tumours":100*n/o["tumours"]},
            "matching_denominators_not_exceeding_tumour_total":implied,
            "favourable_label_concordance_fraction":[o["favoured_agreed_n"],o["favored_labelled_n"]],
            "confirmed_all_reviewed_fraction":[o["final_pathology_counts"][0],n],
            "final_pathology_total":sum(o["final_pathology_counts"])}
    }

if __name__=="__main__":
    p=Path(__file__).with_name("aggregate-inputs.json")
    print(json.dumps(solve(json.loads(p.read_text(encoding="utf-8"))),ensure_ascii=False,indent=2))
