#!/usr/bin/env python3
"""Recompute publication count differences and keep sample roles separate."""
import json
from pathlib import Path
d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
di=d["di"]; t=d["tabuchi"]; li=d["li"]; h=d["hou"]
cap=di["reported_count_exclusive_upper_bound"]-1
r={
  "literal_worldwide_integer_upper_bound_in_di":cap,
  "older_review_published_people_and_publications":[li["people_in_published_reports"],li["publications"]],
  "older_review_separately_labelled_unpublished_count":li["separate_unpublished_people"],
  "literal_minimum_count_gap_only_if_same_reporting_unit":li["people_in_published_reports"]-cap,
  "di_actual_reference_number":di["citation_number"],
  "di_actual_reference_doi":di["cited_tabuchi_doi"],
  "tabuchi_reported_pubmed_cases_within_stated_window":t["published_people_found"],
  "tabuchi_published_year_window":t["search_years"],
  "tabuchi_published_age_bounds":t["published_age_range_years"],
  "hou_dysplasia_selected_adult_n":h["n"],
  "hou_adult_age_bounds":h["age_range_years"],
  "hou_coexisting_carcinoma_subgroup_n":h["coexisting_local_verrucous_carcinoma_subgroup_n"],
}
print(json.dumps(r,ensure_ascii=False,indent=2))
