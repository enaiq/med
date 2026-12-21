#!/usr/bin/env python3
"""Reproduce arithmetic and labels from public aggregate inputs."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

a = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
r = a["reid"]
t = r["table1"]
p = r["results"]
d = r["discussion"]
z = a["zhao"]
den = r["printed_totals"]["nec"]

def display(k, n, precision="0.1", factor=1):
    return str((factor * Decimal(k) / Decimal(n)).quantize(
        Decimal(precision), rounding=ROUND_HALF_UP))

o = {
    "round": a["round"],
    "reid": {
        "table1_sex_count_sum": t["female"] + t["male"],
        "results_sex_count_sum": p["female"] + p["male"],
        "table1_count_ratio_female_to_male": display(t["female"], t["male"]),
        "results_count_ratio_female_to_male": display(p["female"], p["male"]),
        "table1_printed_ratio": t["printed_female_to_male"],
        "table1_count_percent_female": display(t["female"], den, "1", 100),
        "table1_count_percent_male": display(t["male"], den, "1", 100),
        "printed_results_nec_ordinary": [p["nec_female_to_male"], p["ordinary_female_to_male"]],
        "printed_discussion_nec_ordinary": [d["nec_female_to_male"], d["ordinary_female_to_male"]],
        "two_ratios_swap_between_printed_roles": (
            [p["nec_female_to_male"], p["ordinary_female_to_male"]]
            == [d["ordinary_female_to_male"], d["nec_female_to_male"]]),
        "median_age_keeps_printed_role": (
            [p["age_median_nec"], p["age_median_ordinary"]]
            == [d["age_median_nec"], d["age_median_ordinary"]]),
        "subtype_total": sum(r["subtypes"].values()),
        "full_comparison_total": den + r["printed_totals"]["ordinary"],
    },
    "zhao": {
        "displayed_category_total": z["small_label"] + z["mixed_label"],
        "printed_intro_citation": z["intro"]["citation"],
        "printed_intro_denominator_role": z["intro"]["denominator_label"],
        "cited_study_abstract_count": a["actual_refs"]["yao"]["author_abstract_neuroendocrine_tumors_all_sites"],
        "printed_discussion_citation": z["discussion"]["citation"],
        "printed_discussion_site": z["discussion"]["organ"],
        "cited_article_title_site": a["actual_refs"]["sonoda"]["bibliographic_organ"],
    },
}
print(json.dumps(o, ensure_ascii=False, indent=2, sort_keys=True))
