#!/usr/bin/env python3
"""Offline checks of journal aggregate counts and citation labels."""

import json
from fractions import Fraction as F
from pathlib import Path


def fixed_decimal(x, places):
    n = (x * 10**places + F(1,2)) // 1
    return f"{n // (10**places)}.{n % (10**places):0{places}d}"


def check_cai(c, meta):
    children = c["patient_groups_by_number_of_NIFTP_lesions"]
    pts = sum(g["patients"] for g in children)
    lesions = sum(g["patients"] * g["lesions_per_patient"] for g in children)
    rows = [c[k] for k in ("Chinese_abstract","English_abstract","section_2_2")]
    totals = [sum(r) for r in rows]
    assert pts==c["patients"]==33 and lesions==35
    assert rows[0]==rows[1] and totals==[25,25,35]
    diffs = [i-j for i,j in zip(rows[2], rows[0])]
    unique_mid_if_35 = lesions-rows[0][0]-rows[0][2]
    assert diffs==[0,10,0] and unique_mid_if_35==19
    checks = {k:sum(v) for k,v in c["other_ultrasound_feature_counts_in_section_2_2"].items()}
    assert sorted(checks.values())==[35,35]
    b = c["discussion_citation"]
    assert b["citation_marker"]==22 and b["next_bibliography"]["marker"]==23
    assert b["bibliography_at_marker"]["doi"]!=meta["doi"]==b["next_bibliography"]["doi"]
    assert b["percent_intermediate_classes"]==meta["percent_intermediate_classes"]
    cx = c["cytology_bethesda_rows"]
    ci = sum(cx["three_intermediate_groups"])
    ct = cx["categorized_lesions_reference_count"]
    assert ci==25 and ci+cx["remaining_reported_group"]==ct==29
    return {"patients":pts,"lesions":lesions,
            "TI_RADS_caption_totals_Chinese_English_full":totals,
            "full_text_minus_abstract_counts":diffs,
            "remaining_4a_if_total_35_with_other_two_unchanged":unique_mid_if_35,
            "other_ultrasound_totals":checks,
            "own_cytology_intermediate_fraction":f"{ci}/{ct}",
            "own_cytology_intermediate_percentage":float(F(100*ci,ct)),
            "printed_marker":b["citation_marker"],
            "matching_source_bibliography_marker":b["next_bibliography"]["marker"],
            "matching_meta_percentage_order":meta["percent_intermediate_classes"],
            "matching_meta_three_display_sum":sum(meta["percent_intermediate_classes"])}


def check_liu(w):
    n = w["same_printed_screen_pool_n"]
    ks = [w["identified_cases"],w["eligible_cases"]]
    stats = [F(100*k,n) for k in ks]
    assert w["abstract_pool_label"]!=w["methods_pool_label"]
    observed = [fixed_decimal(x,2) for x in stats]
    assert observed==[w["reported_pct_identified"],w["reported_pct_eligible"]]
    return {"screening_differences":[ks[0]-ks[1]],"same_printed_pool_n":n,
            "abstract_pool_label":w["abstract_pool_label"],"methods_pool_label":w["methods_pool_label"],
            "percentage_identified_and_eligible":[float(v) for v in stats],
            "same_decimal_precision":[observed[0],observed[1]]}


def check_lee(p):
    no, yes = p["NIFTP"],p["invasive_encapsulated_FVPTC"]
    assert (sum(no),sum(yes))==(20,41)
    rank_parts, neg_lower = [],0
    for a,b in zip(yes,no):
        rank_parts.append(a*F(2*neg_lower+b,2))
        neg_lower+=b
    rank = sum(rank_parts)
    comparisons = sum(no)*sum(yes)
    assert rank==467 and comparisons==820
    return {"pathology_counts":[sum(no),sum(yes)],"rank_components":[str(x) for x in rank_parts],
            "empirical_AUC_fraction":f"{rank}/{comparisons}","empirical_AUC":float(rank/comparisons),
            "TIRADS_5_within_NIFTP_and_invasive_encapsulated_groups":[f"{no[-1]}/{sum(no)}",f"{yes[-1]}/{sum(yes)}"]}


def main():
    p = Path(__file__).resolve().parent / "aggregate-inputs.json"
    s = json.loads(p.read_text(encoding="utf-8"))
    assert s["cai_2024"]["reference_for_comparison_article"]==30 and s["liu_2021"]["reference_for_comparison_article"]==17
    out = {
        "cai_2024":check_cai(s["cai_2024"],s["bongo_2019"]),
        "liu_2021":check_liu(s["liu_2021"]),
        "lee_2019_ordinal_comparison":check_lee(s["lee_2019"])
    }
    print(json.dumps(out,indent=2,ensure_ascii=False))


if __name__ == "__main__":
    main()
