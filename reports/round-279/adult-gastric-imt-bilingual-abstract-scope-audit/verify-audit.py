#!/usr/bin/env python3
"""Check the published aggregate and literal labels transcribed from two author abstracts."""
import json
from pathlib import Path

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
j = data["sun2012"]
p = data["shi2010"]
shared = set(j["authors"]) & set(p["authors"])
panel = set(j["panel_labels"]) & set(p["panel_labels"])
result = {
  "round": data["round"],
  "author_count_shared": len(shared),
  "author_count_2012": len(j["authors"]),
  "author_count_2010": len(p["authors"]),
  "order_agrees": j["authors"] == p["authors"],
  "adult_age_ranges_print_identically": j["cohort"]["age_range"] == p["cohort"]["age_range"],
  "same_printed_institution": j["institution"] == p["institution"],
  "matching_count_or_range_fields": sorted(k for k, v in j["cohort"].items() if p["cohort"].get(k) == v),
  "stated_sex_counts_sum_to_group_2012": sum(j["cohort"]["sex"]) == j["cohort"]["n"],
  "stated_sex_counts_sum_to_group_2010": sum(p["cohort"]["sex"]) == p["cohort"]["n"],
  "shared_six_label_count": len(panel),
  "written_scope": {
    "2012_chinese_one_precedes": j["chinese"]["one_count_before"],
    "2012_chinese_marker_cluster": j["chinese"]["six_label_scope"],
    "2012_english_clause": j["english"]["six_label_clause"],
    "2012_english_postposed_words": j["english"]["postposed_count_words"],
    "2012_english_exclusive_word_present": j["english"]["exclusive_word_present"],
    "2010_english_group_words": p["english"]["six_label_scope"],
  },
}
print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))
